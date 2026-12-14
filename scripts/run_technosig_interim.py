"""Batch-checkpointed runner for transit_dimming, astrometric_orbit, dyson_ir_excess,
cross-method matching, and literature vetting on multi-batch Gaia DR4 chunks.

Uses the exact unmodified per-star functions from technosig_pipelines:
- transit_dimming.detector.analyze_star_transit_dimming
- astrometric_orbit.fitter.analyze_star_astrometric_orbit
- dyson_ir_excess.analyzer.run_dyson_ir_excess_pipeline
- common.finalize_candidate_table (global BH FDR across all stars)
- cross_match.run_cross_method_matching
- vetting.run_vetting
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from technosig_pipelines.astrometric_orbit.fitter import _worker_astrometric_star
from technosig_pipelines.common import finalize_candidate_table, load_sample_table
from technosig_pipelines.cross_match import run_cross_method_matching
from technosig_pipelines.dyson_ir_excess import run_dyson_ir_excess_pipeline
from technosig_pipelines.transit_dimming.detector import _worker_transit_star
from technosig_pipelines.vetting import run_vetting


def _run_transit_batch(
    bid: str,
    work_root: Path,
    role_map: Dict[int, str],
    workers: int,
) -> Tuple[pd.DataFrame, bool, float]:
    cache_pq = work_root / "batches" / bid / "analysis" / "transit_dimming_raw.parquet"
    if cache_pq.exists() and cache_pq.stat().st_size > 100:
        return pd.read_parquet(cache_pq), True, 0.0

    t0 = time.time()
    df_tr = pd.read_parquet(work_root / "batches" / bid / "processed" / "transits_clean.parquet")
    use = df_tr[df_tr["hygiene_ok"].astype(bool)].copy()
    flux_col = "af_flux_clean" if "af_flux_clean" in use.columns else "g_flux"
    err_col = "af_flux_err_clean" if "af_flux_err_clean" in use.columns else "g_flux_error"

    tasks = []
    for sid, grp in use.groupby("source_id", sort=False):
        sid_i = int(sid)
        tasks.append((
            sid_i,
            bid,
            role_map.get(sid_i, "unknown"),
            grp["t_days"].to_numpy(dtype=float),
            grp[flux_col].to_numpy(dtype=float),
            grp[err_col].to_numpy(dtype=float),
            grp["psi_deg"].to_numpy(dtype=float),
        ))

    if workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_worker_transit_star, tasks, chunksize=16))
    else:
        rows = [_worker_transit_star(t) for t in tasks]

    df_b = pd.DataFrame(rows)
    cache_pq.parent.mkdir(parents=True, exist_ok=True)
    df_b.to_parquet(cache_pq, index=False)
    return df_b, False, round(time.time() - t0, 2)


def _run_orbit_batch(
    bid: str,
    work_root: Path,
    role_map: Dict[int, str],
    dist_map: Dict[int, float],
    sig35_map: Dict[int, float],
    workers: int,
) -> Tuple[pd.DataFrame, bool, float]:
    cache_pq = work_root / "batches" / bid / "analysis" / "astrometric_orbit_raw.parquet"
    if cache_pq.exists() and cache_pq.stat().st_size > 100:
        return pd.read_parquet(cache_pq), True, 0.0

    t0 = time.time()
    df_tr = pd.read_parquet(work_root / "batches" / bid / "processed" / "transits_clean.parquet")
    use = df_tr[df_tr["hygiene_ok"].astype(bool)].copy()

    tasks = []
    for sid, grp in use.groupby("source_id", sort=False):
        sid_i = int(sid)
        tasks.append((
            sid_i,
            bid,
            role_map.get(sid_i, "unknown"),
            grp["t_days"].to_numpy(dtype=float),
            grp["dt_yr"].to_numpy(dtype=float),
            grp["w_al_mas"].to_numpy(dtype=float),
            grp["sigma_al_formal_mas"].to_numpy(dtype=float),
            grp["psi_deg"].to_numpy(dtype=float),
            grp["parallax_factor_al"].to_numpy(dtype=float),
            float(dist_map.get(sid_i, np.nan)),
            float(sig35_map.get(sid_i, np.nan)),
        ))

    if workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_worker_astrometric_star, tasks, chunksize=16))
    else:
        rows = [_worker_astrometric_star(t) for t in tasks]

    df_b = pd.DataFrame(rows)
    cache_pq.parent.mkdir(parents=True, exist_ok=True)
    df_b.to_parquet(cache_pq, index=False)
    return df_b, False, round(time.time() - t0, 2)


def _control_breakdown(df_all: pd.DataFrame, df_cands: pd.DataFrame) -> Dict[str, Dict[str, int]]:
    out: Dict[str, Dict[str, int]] = {}
    if "role" not in df_all.columns:
        return out
    cand_counts = df_cands["role"].value_counts().to_dict() if len(df_cands) else {}
    for role, n_tot in df_all["role"].value_counts().items():
        n_ok = int((df_all[df_all["role"] == role]["status"] == "ok").sum())
        out[str(role)] = {
            "n_total": int(n_tot),
            "n_ok": n_ok,
            "n_candidates": int(cand_counts.get(role, 0)),
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-33500-work"))
    ap.add_argument("--sample-csv", type=Path, default=None)
    ap.add_argument("--wise-csv", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--scatterer-candidates", type=Path, default=None)
    ap.add_argument(
        "--step",
        choices=["transit_dimming", "astrometric_orbit", "dyson_ir_excess", "cross_match", "vetting"],
        required=True,
    )
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--max-new-batches", type=int, default=999)
    ap.add_argument("--fdr-q", type=float, default=0.01)
    ap.add_argument("--min-significance", type=float, default=5.0)
    args = ap.parse_args()

    work_root = args.work_root
    sample_csv = args.sample_csv or (work_root / "00-sample" / "sample-33500.csv")
    wise_csv = args.wise_csv or (work_root / "00-sample" / "wise-crossmatch.csv")
    out_dir = args.out_dir or (work_root / "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    summary_path = out_dir / "benchmark_summary.json"
    if summary_path.exists():
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        summary.setdefault("methods", {})
    else:
        summary = {"data_root": str(work_root), "fdr_q": args.fdr_q, "min_significance": args.min_significance, "methods": {}}

    sample_df = load_sample_table(sample_csv)
    role_map = dict(zip(sample_df["source_id"].astype(int), sample_df["role"].astype(str)))
    dist_map = dict(zip(sample_df["source_id"].astype(int), sample_df["distance_pc"].astype(float)))
    sig35_map = (
        dict(zip(sample_df["source_id"].astype(int), sample_df["astro_scanangle_sig35"].astype(float)))
        if "astro_scanangle_sig35" in sample_df.columns
        else {}
    )

    batch_ids = sorted(
        p.parent.parent.name for p in (work_root / "batches").glob("batch-*/processed/transits_clean.parquet")
    )

    if args.step in ("transit_dimming", "astrometric_orbit"):
        t0 = time.time()
        frames: List[pd.DataFrame] = []
        n_new = 0
        n_cached = 0
        for idx, bid in enumerate(batch_ids, 1):
            if args.step == "transit_dimming":
                cache_pq = work_root / "batches" / bid / "analysis" / "transit_dimming_raw.parquet"
            else:
                cache_pq = work_root / "batches" / bid / "analysis" / "astrometric_orbit_raw.parquet"

            is_cached = cache_pq.exists() and cache_pq.stat().st_size > 100
            if not is_cached and n_new >= args.max_new_batches:
                print(
                    f"[{args.step}] Reached --max-new-batches={args.max_new_batches} "
                    f"(done {n_cached + n_new}/{len(batch_ids)} batches). Stopping cleanly to resume.",
                    flush=True,
                )
                return

            if args.step == "transit_dimming":
                df_b, was_cached, sec = _run_transit_batch(bid, work_root, role_map, args.workers)
            else:
                df_b, was_cached, sec = _run_orbit_batch(bid, work_root, role_map, dist_map, sig35_map, args.workers)
            frames.append(df_b)
            if was_cached:
                n_cached += 1
            else:
                n_new += 1
                print(f"  [{args.step}] {idx}/{len(batch_ids)} {bid}: {len(df_b)} stars in {sec:.1f}s (new={n_new})", flush=True)

        df_raw = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        df_all, df_cands = finalize_candidate_table(
            df_raw, method=args.step, fdr_q=args.fdr_q, min_significance=args.min_significance
        )
        df_cands.to_csv(out_dir / f"{args.step}_candidates.csv", index=False)
        df_all.to_parquet(out_dir / f"{args.step}_all.parquet", index=False)
        st: Dict[str, object] = {
            "method": args.step,
            "n_stars_total": int(len(df_all)),
            "n_stars_ok": int((df_all["status"] == "ok").sum()),
            "n_candidates_fdr": int(len(df_cands)),
            "workers": args.workers,
            "elapsed_sec_this_run": round(time.time() - t0, 2),
            "by_role": _control_breakdown(df_all, df_cands),
        }
        if args.step == "transit_dimming":
            st["n_periodic_bls_cands"] = int((df_cands["dimming_mode"] == "periodic_bls").sum()) if len(df_cands) else 0
            st["n_aperiodic_cands"] = int((df_cands["dimming_mode"] == "aperiodic_dim").sum()) if len(df_cands) else 0
            st["n_scan_period_vetoed"] = int(df_all["scan_period_veto"].sum()) if "scan_period_veto" in df_all.columns else 0
        else:
            st["n_scan_period_vetoed"] = int(df_all["scan_period_veto"].sum()) if "scan_period_veto" in df_all.columns else 0
            st["n_scanangle_arc_vetoed"] = int(df_all["scanangle_arc_veto"].sum()) if "scanangle_arc_veto" in df_all.columns else 0
        summary["methods"][args.step] = st
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"[{args.step} COMPLETE] ok={st['n_stars_ok']}/{st['n_stars_total']} cands={st['n_candidates_fdr']}", flush=True)

    elif args.step == "dyson_ir_excess":
        wise_df = pd.read_csv(wise_csv)
        df_all, df_cands, st = run_dyson_ir_excess_pipeline(
            sample_df, wise_df, fdr_q=args.fdr_q, min_significance=args.min_significance
        )
        df_cands.to_csv(out_dir / "dyson_ir_excess_candidates.csv", index=False)
        df_all.to_parquet(out_dir / "dyson_ir_excess_all.parquet", index=False)
        st["by_role"] = _control_breakdown(df_all, df_cands)
        summary["methods"]["dyson_ir_excess"] = st
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"[dyson_ir_excess COMPLETE] ok={st['n_stars_ok_wise']}/{st['n_stars_total']} cands={st['n_candidates_fdr']} ({st['elapsed_sec']}s)", flush=True)

    elif args.step == "cross_match":
        scat_csv = args.scatterer_candidates or (out_dir / "scatterer_candidates.csv")
        _, cross_summary = run_cross_method_matching(out_dir, scatterer_candidates_csv=scat_csv)
        summary["cross_method"] = cross_summary
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(cross_summary, indent=2), flush=True)

    elif args.step == "vetting":
        _, vet_summary = run_vetting(out_dir / "cross_method_candidates.csv", sample_csv, out_dir)
        summary["vetting"] = vet_summary
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(vet_summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
