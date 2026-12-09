"""Cumulative Phase II pilot aggregator, global empirical-null FDR, and handover updater.

Combines all completed batches (batch-001 .. batch-010) into:
- pilot-5k/manifests/pilot-manifest.json
- pilot-5k/calibration/noise-model.json
- pilot-5k/calibration/diagnostics-summary.md
- pilot-5k/candidates/candidates.csv (scores only; blinded until Phase VI)
- docs/handover-state.json
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from .calibration import compute_calibration_summary, write_diagnostics_markdown
from .config import PilotConfig
from .models import benjamini_hochberg_fdr


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def aggregate_pilot(work_root: Path, repo_root: Path, cfg: PilotConfig) -> Dict:
    sample_path = work_root / "00-sample" / "sample-5k.csv"
    df_sample = pd.read_csv(sample_path)

    batches_root = work_root / "batches"
    done_manifests: List[Dict] = []
    res_frames: List[pd.DataFrame] = []
    tr_frames: List[pd.DataFrame] = []

    for i in range(1, 11):
        bid = f"batch-{i:03d}"
        mpath = batches_root / bid / "manifest.json"
        if not mpath.exists():
            continue
        man = json.loads(mpath.read_text(encoding="utf-8"))
        if man.get("status") != "done":
            continue
        done_manifests.append(man)
        rpath = batches_root / bid / "analysis" / "results.csv"
        if rpath.exists():
            df_r = pd.read_csv(rpath)
            df_r["batch_id"] = bid
            res_frames.append(df_r)
        tpath = batches_root / bid / "processed" / "transits_clean.parquet"
        if tpath.exists():
            # Keep only columns needed for calibration aggregation to save RAM
            cols = ["source_id", "gate_mode", "sigma_al_formal_mas", "af_al_scatter_mas", "is_early_127d"]
            tr_frames.append(pd.read_parquet(tpath, columns=cols))

    done_ids = [m["batch_id"] for m in done_manifests]
    next_batch = next((f"batch-{i:03d}" for i in range(1, 11) if f"batch-{i:03d}" not in done_ids), "COMPLETE")

    total_bytes = sum(sum(f["bytes"] for f in m.get("raw_files", [])) for m in done_manifests)
    # Include smoke-100 size if present for total Drive accounting
    smoke_man_path = batches_root / "smoke-100" / "manifest.json"
    smoke_bytes = 0
    smoke_done = False
    if smoke_man_path.exists():
        sm = json.loads(smoke_man_path.read_text(encoding="utf-8"))
        smoke_done = sm.get("status") == "done"
        smoke_bytes = sum(f["bytes"] for f in sm.get("raw_files", []))

    total_dl_sec = sum(m["throughput"]["download_sec"] for m in done_manifests)
    total_fit_sec = sum(m["throughput"]["fit_cpu_sec"] for m in done_manifests)
    total_stars_ok = sum(m["n_stars_analyzed_ok"] for m in done_manifests)

    gh_cal_dir = repo_root / "pilot-5k" / "calibration"
    gh_cand_dir = repo_root / "pilot-5k" / "candidates"
    gh_man_dir = repo_root / "pilot-5k" / "manifests"
    for d in (gh_cal_dir, gh_cand_dir, gh_man_dir):
        d.mkdir(parents=True, exist_ok=True)

    n_cands_global = 0
    n_cands_non_ctrl = 0
    if res_frames:
        df_all = pd.concat(res_frames, ignore_index=True).drop_duplicates(subset=["source_id"])
        df_tr_all = pd.concat(tr_frames, ignore_index=True) if tr_frames else pd.DataFrame()
        ok_mask = df_all["status"] == "ok"
        if ok_mask.any():
            passed_a, adj_q_a = benjamini_hochberg_fdr(df_all.loc[ok_mask, "track_a_emp_p"].to_numpy(), q=cfg.fdr_q)
            df_all.loc[ok_mask, "global_bh_q"] = adj_q_a
            df_all.loc[ok_mask, "global_fdr_pass"] = passed_a
            if "track_b_emp_p" in df_all.columns:
                passed_b, adj_q_b = benjamini_hochberg_fdr(df_all.loc[ok_mask, "track_b_emp_p"].to_numpy(), q=cfg.fdr_q)
                df_all.loc[ok_mask, "global_tb_bh_q"] = adj_q_b
                df_all.loc[ok_mask, "global_tb_fdr_pass"] = passed_b
            else:
                df_all["global_tb_bh_q"] = np.nan
                df_all["global_tb_fdr_pass"] = False
            ta_mir_ok = df_all["mirror_dim_astrom_snr"] < 5.0
            tb_mir_col = df_all["mirror_track_b_snr"] if "mirror_track_b_snr" in df_all.columns else 0.0
            tb_mir_ok = (tb_mir_col < 5.0) & ta_mir_ok
            df_all["global_candidate_flag"] = (
                ok_mask
                & (
                    ((df_all["track_a_astrom_snr"] >= 5.0) & df_all["global_fdr_pass"].fillna(False) & ta_mir_ok)
                    | ((df_all["track_b_snr"] >= 5.0) & df_all["global_tb_fdr_pass"].fillna(False) & tb_mir_ok)
                )
                & (df_all["r_al_over_rsun"] > 10.0)
            )
        else:
            df_all["global_candidate_flag"] = False

        cand_cols = [
            "source_id", "batch_id", "role", "track_a_astrom_snr", "track_a_phot_snr",
            "track_a_f_ev", "track_a_delta_al_mas", "track_a_emp_p", "global_bh_q",
            "r_al_au", "min_cross_section_au2", "m2_fixed_chi2_gain", "m2_lens_chi2_gain",
            "track_b_snr", "track_b_emp_p", "global_tb_bh_q", "polarity_flip_score",
            "mirror_dim_astrom_snr", "mirror_track_b_snr", "track_b_mirror_veto_pass",
        ]
        cands = df_all[df_all["global_candidate_flag"]][[c for c in cand_cols if c in df_all.columns]].copy()
        cands = cands.sort_values("track_a_astrom_snr", ascending=False)
        cands.to_csv(gh_cand_dir / "candidates.csv", index=False)
        n_cands_global = int(len(cands))
        n_cands_non_ctrl = int((~cands["role"].astype(str).str.startswith("pos_")).sum()) if len(cands) else 0

        hyg_agg = {
            "n_batches_combined": len(done_manifests),
            "n_row4_af8_transits_total": int(sum(m["global_calibration"]["n_row4_af8_transits"] for m in done_manifests)),
            "mean_frac_gate_switched": round(float(np.mean([m["global_calibration"]["frac_gate_switched"] for m in done_manifests])), 4),
            "mean_frac_gclass_switched": round(float(np.mean([m["global_calibration"]["frac_gclass_switched"] for m in done_manifests])), 4),
        }
        thru_agg = {
            "batches_done": len(done_manifests),
            "batches_total": 10,
            "total_download_gb": round(total_bytes / 1e9, 4),
            "kb_per_star_mean": round((total_bytes / 1024.0) / max(len(df_all), 1), 2),
            "mean_throughput_gb_per_hr": round((total_bytes / 1e9) / max(total_dl_sec / 3600.0, 1e-6), 4) if total_dl_sec > 0 else 0.0,
            "total_fit_cpu_sec": round(total_fit_sec, 2),
            "ms_per_star_cpu_mean": round(1000.0 * total_fit_sec / max(len(df_all), 1), 2),
        }
        noise_model = compute_calibration_summary(df_all, df_tr_all, df_sample, hyg_agg, thru_agg)
        (gh_cal_dir / "noise-model.json").write_text(json.dumps(noise_model, indent=2), encoding="utf-8")
        write_diagnostics_markdown(
            noise_model,
            gh_cal_dir / "diagnostics-summary.md",
            title=f"Gaia DR4 Phase II Cumulative Calibration ({len(done_manifests)}/10 Batches, {total_stars_ok} Stars)",
        )

    pilot_manifest = {
        "updated_utc": utc_now(),
        "pilot_scope": "pilot-5k (10 x 500 stars)",
        "smoke_100_done": smoke_done,
        "batches_done": len(done_manifests),
        "batches_total": 10,
        "completed_batch_ids": done_ids,
        "next_batch": next_batch,
        "total_stars_analyzed_ok": int(total_stars_ok),
        "raw_fits_gb_batches": round(total_bytes / 1e9, 4),
        "raw_fits_gb_including_smoke": round((total_bytes + smoke_bytes) / 1e9, 4),
        "candidates_flagged_global_fdr": n_cands_global,
        "candidates_flagged_non_control": n_cands_non_ctrl,
        "mean_ms_per_star_cpu": round(1000.0 * total_fit_sec / max(total_stars_ok, 1), 2) if total_stars_ok else None,
        "colab_compute_units_used": 0.0,
    }
    (gh_man_dir / "pilot-manifest.json").write_text(json.dumps(pilot_manifest, indent=2), encoding="utf-8")

    # Update handover-state.json
    head_sha = subprocess.check_output(["git", "-C", str(repo_root), "rev-parse", "--short", "HEAD"], text=True).strip()
    handover = {
        "schema_version": "1.0",
        "updated_utc": utc_now(),
        "active_agent": "antigravity",
        "pipeline_version": "0.1.2-aip-parquet",
        "mirror": "gaia.aip.de",
        "mirror_exception": "FITS-only rule waived by Siam (9 Dec 2026 ACDT) for batches 002-010: Gaia@AIP lossless Parquet stored as-downloaded in Drive (ESAC DataLink down/maintenance; bit-exact parity verified across 5 stars).",
        "repository": cfg.repo_name,
        "branch": "main",
        "last_known_commit": head_sha,
        "pilot_folder_name": "pilot-5k",
        "pilot_target_stars": 5000,
        "drive_root_folder_id": cfg.drive_root_folder_id,
        "drive_root_folder_name": "Gaia DR4 Scatterer Search",
        "status": "complete" if len(done_manifests) == 10 else "running_pilot_batches",
        "milestones": {
            "step1_read_manuscript": "done",
            "step2_review_refine_instructions": "done",
            "step3_create_github_repo": "done",
            "step4_tap_selection_and_vim_shortlist": "done",
            "step5_one_star_datalink_test": "done",
            "step6_smoke_test_100": "done" if smoke_done else "pending",
            "step7_scale_test_1000": "done" if len(done_manifests) >= 2 else "pending",
            "step8_pilot_batches_003_to_010": "done" if len(done_manifests) == 10 else f"in_progress ({len(done_manifests)}/10)",
        },
        "batches_completed": len(done_manifests),
        "batches_total_planned": 10,
        "next_batch": next_batch,
        "drive_gb_used_pilot": pilot_manifest["raw_fits_gb_including_smoke"],
        "colab_compute_units_used": 0.0,
        "candidates_flagged": n_cands_global,
        "open_blockers": [],
    }
    (repo_root / "docs" / "handover-state.json").write_text(json.dumps(handover, indent=2), encoding="utf-8")
    print(json.dumps(pilot_manifest, indent=2))
    return pilot_manifest


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--work-root", default="/home/antigravity/pilot-5k-work")
    p.add_argument("--repo-root", default="/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
    args = p.parse_args()
    aggregate_pilot(Path(args.work_root), Path(args.repo_root), PilotConfig())


if __name__ == "__main__":
    main()
