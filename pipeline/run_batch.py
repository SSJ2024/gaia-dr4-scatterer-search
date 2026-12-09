"""End-to-end Phase II 5,000-star pilot runner (sample, smoke-100, and batches 001-010).

Usage:
  python -m pipeline.run_batch --mode sample --target-total 5000
  python -m pipeline.run_batch --mode smoke
  python -m pipeline.run_batch --mode batch --batch-id batch-001
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from .aip_fetch import fetch_batch_aip_parquet
from .calibration import compute_calibration_summary, write_diagnostics_markdown
from .config import AIP_CHUNK_SIZE, AIP_MAX_WORKERS, ANON_DATALINK_CHUNK_SIZE, DEFAULT_MIRROR, PilotConfig
from .datalink_fetch import fetch_batch_fits
from .drive_sync import ensure_batch_drive_tree, ensure_folder, sync_dir_to_drive, upload_or_update_file
from .models import analyze_single_star, benjamini_hochberg_fdr
from .tap_selection import (
    build_fgk_pool_adql,
    crossmatch_allwise_via_dr3,
    enrich_flags_and_spurious,
    query_positive_and_instrumental_controls,
    query_vim_shortlist,
    run_tap_async,
    stratify_pilot_sample,
)
from .unpack_hygiene import join_and_apply_hygiene


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def run_sample_selection(work_root: Path, repo_root: Path, cfg: PilotConfig, target_total: int = 5000) -> Dict:
    """Step 4: Server-side TAP selection, 3 control families, VIM shortlist, AllWISE cross-match."""
    sample_dir = work_root / "00-sample"
    sample_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    print("=== [Step 4.1] Querying DR4 NSS VIM shortlist (server-side) ===")
    vim_csv = sample_dir / "vim-shortlist.csv"
    if vim_csv.exists() and vim_csv.stat().st_size > 200:
        df_vim = pd.read_csv(vim_csv)
        print(f"[TAP:vim-shortlist] loaded {len(df_vim)} cached rows")
    else:
        df_vim = query_vim_shortlist()
        df_vim.to_csv(vim_csv, index=False)

    print("=== [Step 4.2] Querying Positive & Instrumental Controls ===")
    ctrl_cache = sample_dir / ".cache_controls_raw.parquet"
    if ctrl_cache.exists():
        df_ctrl = pd.read_parquet(ctrl_cache)
        print(f"[TAP:controls] loaded {len(df_ctrl)} cached rows")
    else:
        df_ctrl = query_positive_and_instrumental_controls(n_flaring=100, n_microlens=25, n_spurious=150)
        df_ctrl.to_parquet(ctrl_cache, index=False)

    print("=== [Step 4.3] Querying Stratified FGK Pool (no hard RUWE exclusion, retaining +0.75 mag ridge) ===")
    adql = build_fgk_pool_adql(cfg, max_pool=40000)
    (sample_dir / "sample-selection.adql").write_text(adql + "\n", encoding="utf-8")
    pool_cache = sample_dir / ".cache_fgk_pool.parquet"
    if pool_cache.exists():
        df_pool = pd.read_parquet(pool_cache)
        print(f"[TAP:fgk_pool] loaded {len(df_pool):,} cached rows")
    else:
        df_pool = run_tap_async(adql, "fgk_pool_40k")
        df_pool.to_parquet(pool_cache, index=False)

    print("=== [Step 4.4] Building Stratified 5,000-Star Pilot Sample + Controls ===")
    df_sample, summary = stratify_pilot_sample(df_pool, df_vim, df_ctrl, target_total=target_total, cfg=cfg)

    print("=== [Step 4.4b] Enriching with all_source_flags & spurious_signal (PK lookup) ===")
    df_flags = enrich_flags_and_spurious(df_sample["source_id"].astype(int).tolist(), chunk_size=1000)
    if len(df_flags) > 0:
        df_sample = df_sample.merge(df_flags, on="source_id", how="left")
    df_sample.to_csv(sample_dir / "sample-5k.csv", index=False)

    # Save dedicated controls table
    df_controls_out = df_sample[df_sample["role"] != "pilot_fgk_ms"].copy()
    df_controls_out.to_csv(sample_dir / "controls.csv", index=False)

    print("=== [Step 4.5] Cross-matching AllWISE (W1-W4) via DR3 neighbourhood ===")
    df_wise = crossmatch_allwise_via_dr3(df_sample["source_id"].astype(int).tolist(), chunk_size=1000)
    df_wise.to_csv(sample_dir / "wise-crossmatch.csv", index=False)

    summary["n_vim_shortlist_rows"] = int(len(df_vim))
    summary["n_allwise_matched"] = int(len(df_wise))
    summary["allwise_match_frac"] = round(len(df_wise) / max(len(df_sample), 1), 4)
    summary["elapsed_sec"] = round(time.time() - t0, 1)
    summary["created_utc"] = utc_now()
    summary["target_total"] = target_total

    (sample_dir / "sample-manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Mirror small metadata & ADQL & VIM shortlist to GitHub repo
    gh_sample_dir = repo_root / "pilot-5k" / "manifests"
    gh_sample_dir.mkdir(parents=True, exist_ok=True)
    (gh_sample_dir / "sample-selection.adql").write_text(adql + "\n", encoding="utf-8")
    (gh_sample_dir / "sample-manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    df_vim.to_csv(gh_sample_dir / "vim-shortlist.csv", index=False)

    # Sync full 00-sample/ to Google Drive pilot-5k/00-sample/
    cache: Dict[str, str] = {}
    pilot_fid = ensure_folder("pilot-5k", cfg.drive_root_folder_id, cache=cache)
    sample_fid = ensure_folder("00-sample", pilot_fid, cache=cache)
    sync_dir_to_drive(sample_dir, sample_fid)
    print(f"=== [Step 4 DONE] {summary['n_total']} stars selected, {summary['n_allwise_matched']} AllWISE matched, synced to Drive ===")
    return summary


def run_single_batch(
    batch_name: str,
    df_batch_sample: pd.DataFrame,
    work_root: Path,
    repo_root: Path,
    cfg: PilotConfig,
    n_time_slides: int = 200,
    upload_drive: bool = True,
    mirror: str = DEFAULT_MIRROR,
    max_workers: int = AIP_MAX_WORKERS,
    chunk_size: int | None = None,
) -> Dict:
    """Run download -> unpack/hygiene -> fit (M0..M3a/3b + nulls) -> calibration -> Drive & repo mirror."""
    batch_dir = work_root / "batches" / batch_name
    for sub in ("raw", "processed", "analysis", "diagnostics", "logs"):
        (batch_dir / sub).mkdir(parents=True, exist_ok=True)

    t_start = time.time()
    sids = df_batch_sample["source_id"].astype(int).tolist()
    dist_map = dict(zip(df_batch_sample["source_id"].astype(int), df_batch_sample["distance_pc"].astype(float)))
    role_map = dict(zip(df_batch_sample["source_id"].astype(int), df_batch_sample["role"].astype(str)))

    print(f"\n================ [{batch_name}] Starting ({len(sids)} stars, mirror={mirror}) ================")
    # 1. Fetch epoch data (Gaia@AIP lossless Parquet default for batches 002-010, preserving cached ESAC FITS)
    if mirror == "aip":
        cs = chunk_size if chunk_size is not None else AIP_CHUNK_SIZE
        dl_stats = fetch_batch_aip_parquet(sids, batch_dir / "raw", chunk_size=cs, max_workers=max_workers)
    else:
        cs = chunk_size if chunk_size is not None else ANON_DATALINK_CHUNK_SIZE
        dl_stats = fetch_batch_fits(sids, batch_dir / "raw", chunk_size=cs, max_workers=max_workers)

    # 2. Unpack & apply hygiene (seamlessly combines cached ESAC .fits.zip and Gaia@AIP .parquet)
    t_unp = time.time()
    raw_dir = batch_dir / "raw"
    astro_files = sorted(list(raw_dir.glob("EPOCH_ASTROMETRY_*.zip")) + list(raw_dir.glob("EPOCH_ASTROMETRY_*.parquet")))
    phot_files = sorted(list(raw_dir.glob("EPOCH_PHOTOMETRY_c*.zip")) + list(raw_dir.glob("EPOCH_PHOTOMETRY_aip_*.parquet")))
    ccd_files = sorted(list(raw_dir.glob("EPOCH_PHOTOMETRY_CCD_*.zip")) + list(raw_dir.glob("EPOCH_PHOTOMETRY_CCD_*.parquet")))
    df_transits, hyg_stats = join_and_apply_hygiene(
        astro_files, phot_files, ccd_files, trim_early_127d=cfg.trim_early_127d
    )
    unpack_sec = round(time.time() - t_unp, 2)
    df_transits.to_parquet(batch_dir / "processed" / "transits_clean.parquet", index=False)
    print(
        f"  [Unpack] {hyg_stats['n_joined_transits']:,} joined transits across "
        f"{hyg_stats['n_sources_joined']} stars in {unpack_sec:.1f}s "
        f"(hygiene_ok={hyg_stats['n_hygiene_ok']:,}, gate_sw={hyg_stats['frac_gate_switched']:.3f}, "
        f"row4_af8={hyg_stats['n_row4_af8_transits']})"
    )

    # 3. Fit M0..M3a/3b + time-slides + dimming mirror (first pass rho_wf=0, then measure global rho_wf)
    t_fit = time.time()
    rng = np.random.default_rng(cfg.seed + abs(hash(batch_name)) % 100000)
    results: List[Dict] = []
    for sid, grp in df_transits.groupby("source_id", sort=False):
        r = analyze_single_star(
            grp,
            distance_pc=float(dist_map.get(int(sid), 100.0)),
            rho_wf=0.0,
            n_time_slides=n_time_slides,
            rng=rng,
        )
        r["role"] = role_map.get(int(sid), "unknown")
        results.append(r)
    fit_sec = round(time.time() - t_fit, 2)
    df_res = pd.DataFrame(results)

    # Empirical-null BH FDR (q < 0.01) + dimming-mirror veto across ok stars (v0.2.0-trackb-veto)
    if len(df_res) > 0:
        ok_mask = df_res["status"] == "ok"
        df_res["track_a_bh_q"] = np.nan
        df_res["track_a_fdr_pass"] = False
        df_res["track_b_bh_q"] = np.nan
        df_res["track_b_fdr_pass"] = False
        if ok_mask.any():
            passed_a, adj_q_a = benjamini_hochberg_fdr(df_res.loc[ok_mask, "track_a_emp_p"].to_numpy(), q=cfg.fdr_q)
            df_res.loc[ok_mask, "track_a_bh_q"] = adj_q_a
            df_res.loc[ok_mask, "track_a_fdr_pass"] = passed_a
            if "track_b_emp_p" in df_res.columns:
                passed_b, adj_q_b = benjamini_hochberg_fdr(df_res.loc[ok_mask, "track_b_emp_p"].to_numpy(), q=cfg.fdr_q)
                df_res.loc[ok_mask, "track_b_bh_q"] = adj_q_b
                df_res.loc[ok_mask, "track_b_fdr_pass"] = passed_b
        ta_mir_ok = df_res["mirror_dim_astrom_snr"] < 5.0
        tb_mir_ok = (df_res["mirror_track_b_snr"] < 5.0) & ta_mir_ok
        # Blinded candidate flag (v0.2.0): Track A or Track B >= 5 sigma + BH FDR q < 0.01 + dimming-mirror veto + r_AL > 10 R_sun
        df_res["candidate_flag"] = (
            (df_res["status"] == "ok")
            & (
                ((df_res["track_a_astrom_snr"] >= 5.0) & df_res["track_a_fdr_pass"] & ta_mir_ok)
                | ((df_res["track_b_snr"] >= 5.0) & df_res["track_b_fdr_pass"] & tb_mir_ok)
            )
            & (df_res["r_al_over_rsun"] > 10.0)
        )
    else:
        df_res["candidate_flag"] = False

    df_res.to_csv(batch_dir / "analysis" / "results.csv", index=False)

    # 4. Calibration diagnostics
    ms_per_star_cpu = round(1000.0 * fit_sec / max(len(df_res), 1), 2)
    throughput = {
        "batch_name": batch_name,
        "download_mb": dl_stats["total_mb"],
        "kb_per_star": dl_stats["kb_per_star"],
        "download_sec": dl_stats["download_sec"],
        "throughput_gb_per_hr": dl_stats["throughput_gb_per_hr"],
        "unpack_sec": unpack_sec,
        "fit_cpu_sec": fit_sec,
        "ms_per_star_cpu": ms_per_star_cpu,
        "n_time_slides_per_star": n_time_slides,
        "wall_sec_total": round(time.time() - t_start, 2),
    }
    noise_model = compute_calibration_summary(df_res, df_transits, df_batch_sample, hyg_stats, throughput)
    (batch_dir / "diagnostics" / "noise-model.json").write_text(json.dumps(noise_model, indent=2), encoding="utf-8")
    write_diagnostics_markdown(
        noise_model,
        batch_dir / "diagnostics" / "diagnostics-summary.md",
        title=f"Gaia DR4 Phase II Diagnostics — {batch_name}",
    )

    # Blinded candidate scores (scores only, per Section 10)
    cand_cols = [
        "source_id", "role", "track_a_astrom_snr", "track_a_phot_snr", "track_a_f_ev",
        "track_a_delta_al_mas", "track_a_emp_p", "track_a_bh_q", "r_al_au",
        "min_cross_section_au2", "m2_fixed_chi2_gain", "m2_lens_chi2_gain",
        "track_b_snr", "track_b_emp_p", "track_b_bh_q", "polarity_flip_score",
        "mirror_dim_astrom_snr", "mirror_track_b_snr", "track_b_mirror_veto_pass",
    ]
    cands = df_res[df_res["candidate_flag"]][[c for c in cand_cols if c in df_res.columns]].copy()
    cands["batch_id"] = batch_name
    cands.to_csv(batch_dir / "analysis" / "candidates.csv", index=False)

    # 5. Write authoritative batch manifest.json
    manifest = {
        "batch_id": batch_name,
        "status": "done",
        "pipeline_version": "0.2.0-trackb-veto",
        "completed_utc": utc_now(),
        "mirror": dl_stats.get("mirror", mirror),
        "raw_format": dl_stats.get("raw_format", "fits.zip"),
        "n_stars_requested": len(sids),
        "n_stars_joined": hyg_stats["n_sources_joined"],
        "n_stars_analyzed_ok": int((df_res["status"] == "ok").sum()) if len(df_res) else 0,
        "n_candidates_flagged": int(len(cands)),
        "n_candidates_non_control": int((~cands["role"].str.startswith("pos_")).sum()) if len(cands) else 0,
        "throughput": throughput,
        "global_calibration": {
            "median_al_rms_m1_mas": noise_model["global_median_al_rms_m1_mas"],
            "median_g_mmag_rms": noise_model["global_median_g_mmag_rms"],
            "median_rho_wf": noise_model["global_median_rho_wf"],
            "median_intra_pair_corr": noise_model["global_median_intra_pair_corr"],
            "frac_gate_switched": hyg_stats["frac_gate_switched"],
            "frac_gclass_switched": hyg_stats["frac_gclass_switched"],
            "n_row4_af8_transits": hyg_stats["n_row4_af8_transits"],
        },
        "raw_files": dl_stats["files"],
    }
    (batch_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (batch_dir / "logs" / "run.log").write_text(
        f"[{utc_now()}] {batch_name} DONE (mirror={manifest['mirror']}, fmt={manifest['raw_format']}): "
        f"{manifest['n_stars_analyzed_ok']}/{len(sids)} ok, "
        f"{dl_stats['total_mb']:.2f} MB, fit={fit_sec:.1f}s ({ms_per_star_cpu:.1f} ms/star), "
        f"cands={len(cands)}\n",
        encoding="utf-8",
    )

    # 6. Mirror manifest, diagnostics, and blinded candidate scores to GitHub repo
    gh_man_dir = repo_root / "pilot-5k" / "manifests"
    gh_cal_dir = repo_root / "pilot-5k" / "calibration"
    gh_cand_dir = repo_root / "pilot-5k" / "candidates"
    for d in (gh_man_dir, gh_cal_dir, gh_cand_dir):
        d.mkdir(parents=True, exist_ok=True)
    (gh_man_dir / f"{batch_name}-manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (gh_cal_dir / f"{batch_name}-noise-model.json").write_text(json.dumps(noise_model, indent=2), encoding="utf-8")
    write_diagnostics_markdown(
        noise_model,
        gh_cal_dir / f"{batch_name}-diagnostics.md",
        title=f"Gaia DR4 Phase II Diagnostics — {batch_name}",
    )

    # 7. Upload all 6 entries to Google Drive pilot-5k/batches/<batch_name>/
    if upload_drive:
        t_up = time.time()
        cache: Dict[str, str] = {}
        pilot_fid = ensure_folder("pilot-5k", cfg.drive_root_folder_id, cache=cache)
        b_ids = ensure_batch_drive_tree(pilot_fid, batch_name, cache=cache)
        for sub in ("raw", "processed", "analysis", "diagnostics", "logs"):
            sync_dir_to_drive(batch_dir / sub, b_ids[sub], skip_existing=(sub == "raw"))
        upload_or_update_file(batch_dir / "manifest.json", b_ids["batch_root"])
        print(f"  [Drive] Synced {batch_name} to Google Drive in {time.time() - t_up:.1f}s")

    print(
        f"================ [{batch_name}] DONE | {dl_stats['total_mb']:.2f} MB ({dl_stats['kb_per_star']:.1f} KB/star) | "
        f"fit {ms_per_star_cpu:.1f} ms/star | cands={len(cands)} ================"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Gaia DR4 Scatterer Search Phase II Pilot Runner")
    parser.add_argument("--mode", choices=["sample", "smoke", "batch", "download-slice"], required=True)
    parser.add_argument("--batch-id", default="batch-001")
    parser.add_argument("--mirror", choices=["aip", "esac"], default=DEFAULT_MIRROR)
    parser.add_argument("--chunk-size", type=int, default=None)
    parser.add_argument("--target-total", type=int, default=5000)
    parser.add_argument("--n-slides", type=int, default=200)
    parser.add_argument("--max-dl-sec", type=float, default=360.0)
    parser.add_argument("--workers", type=int, default=AIP_MAX_WORKERS)
    parser.add_argument("--work-root", default="/home/antigravity/pilot-5k-work")
    parser.add_argument("--repo-root", default="/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
    parser.add_argument("--no-drive", action="store_true")
    args = parser.parse_args()

    cfg = PilotConfig()
    work_root = Path(args.work_root)
    repo_root = Path(args.repo_root)

    if args.mode == "sample":
        run_sample_selection(work_root, repo_root, cfg, target_total=args.target_total)
    elif args.mode == "smoke":
        df_sample = pd.read_csv(work_root / "00-sample" / "sample-5k.csv")
        df_smoke = df_sample[df_sample["in_smoke_100"]].copy()
        run_single_batch(
            "smoke-100", df_smoke, work_root, repo_root, cfg,
            n_time_slides=args.n_slides, upload_drive=not args.no_drive,
            mirror=args.mirror, max_workers=args.workers, chunk_size=args.chunk_size,
        )
    elif args.mode == "download-slice":
        df_sample = pd.read_csv(work_root / "00-sample" / "sample-5k.csv")
        df_b = df_sample[df_sample["batch_id"] == args.batch_id].copy()
        sids = df_b["source_id"].astype(int).tolist()
        raw_dir = work_root / "batches" / args.batch_id / "raw"
        if args.mirror == "aip":
            cs = args.chunk_size if args.chunk_size is not None else AIP_CHUNK_SIZE
            dl = fetch_batch_aip_parquet(
                sids, raw_dir, chunk_size=cs, max_workers=args.workers, max_wall_sec=args.max_dl_sec
            )
        else:
            cs = args.chunk_size if args.chunk_size is not None else ANON_DATALINK_CHUNK_SIZE
            dl = fetch_batch_fits(
                sids, raw_dir, chunk_size=cs, max_workers=args.workers, max_wall_sec=args.max_dl_sec
            )
        print(json.dumps({k: v for k, v in dl.items() if k != "files"}, indent=2))
    elif args.mode == "batch":
        df_sample = pd.read_csv(work_root / "00-sample" / "sample-5k.csv")
        df_b = df_sample[df_sample["batch_id"] == args.batch_id].copy()
        run_single_batch(
            args.batch_id, df_b, work_root, repo_root, cfg,
            n_time_slides=args.n_slides, upload_drive=not args.no_drive,
            mirror=args.mirror, max_workers=args.workers, chunk_size=args.chunk_size,
        )


if __name__ == "__main__":
    main()
