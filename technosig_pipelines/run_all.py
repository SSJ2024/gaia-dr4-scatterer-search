"""Unified CLI runner for the three established technosignature pipelines.

Runs on any Gaia DR4 chunk/pilot directory containing:
- ``00-sample/sample-5k.csv`` (or ``--sample-csv``)
- ``00-sample/wise-crossmatch.csv`` (or ``--wise-csv``)
- ``batches/batch-*/processed/transits_clean.parquet``

Emits standardized candidate CSVs, per-method hit rates, control-family
false-positive rates, and cross-method comparison summaries.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List

import pandas as pd

from .astrometric_orbit import run_astrometric_orbit_pipeline
from .common import load_sample_table, load_transits_for_batches
from .dyson_ir_excess import run_dyson_ir_excess_pipeline
from .transit_dimming import run_transit_dimming_pipeline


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
    ap = argparse.ArgumentParser(description="Run Gaia DR4 + AllWISE technosignature pipelines.")
    ap.add_argument("--data-root", type=Path, required=True, help="Root directory with 00-sample/ and batches/")
    ap.add_argument("--sample-csv", type=Path, default=None, help="Path to sample CSV (default: <data-root>/00-sample/sample-5k.csv)")
    ap.add_argument("--wise-csv", type=Path, default=None, help="Path to AllWISE crossmatch CSV (default: <data-root>/00-sample/wise-crossmatch.csv)")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for candidate lists and summary")
    ap.add_argument("--batches", nargs="*", default=None, help="Optional subset of batch IDs (e.g. batch-001 batch-002)")
    ap.add_argument("--max-stars", type=int, default=None, help="Optional cap on number of stars for quick tests")
    ap.add_argument("--fdr-q", type=float, default=0.01, help="Benjamini-Hochberg FDR threshold (default: 0.01)")
    ap.add_argument("--min-significance", type=float, default=5.0, help="Minimum significance in sigma (default: 5.0)")
    ap.add_argument(
        "--methods",
        nargs="+",
        default=["transit_dimming", "astrometric_orbit", "dyson_ir_excess"],
        choices=["transit_dimming", "astrometric_orbit", "dyson_ir_excess"],
    )
    ap.add_argument("--save-full", action="store_true", help="Also save full per-star results CSVs (untracked/scratch)")
    args = ap.parse_args()

    sample_csv = args.sample_csv or (args.data_root / "00-sample" / "sample-5k.csv")
    wise_csv = args.wise_csv or (args.data_root / "00-sample" / "wise-crossmatch.csv")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    sample_df = load_sample_table(sample_csv)
    dist_map = dict(zip(sample_df["source_id"], sample_df["distance_pc"].astype(float)))

    need_transits = any(m in args.methods for m in ("transit_dimming", "astrometric_orbit"))
    df_transits = (
        load_transits_for_batches(
            args.data_root,
            sample_df=sample_df,
            batches=args.batches,
            max_stars=args.max_stars,
        )
        if need_transits
        else None
    )

    summary: Dict[str, object] = {
        "data_root": str(args.data_root),
        "fdr_q": args.fdr_q,
        "min_significance": args.min_significance,
        "methods": {},
    }

    if "transit_dimming" in args.methods and df_transits is not None:
        df_all, df_cands, st = run_transit_dimming_pipeline(
            df_transits, fdr_q=args.fdr_q, min_significance=args.min_significance
        )
        df_cands.to_csv(args.out_dir / "transit_dimming_candidates.csv", index=False)
        if args.save_full:
            df_all.to_csv(args.out_dir / "transit_dimming_all.csv", index=False)
        st["by_role"] = _control_breakdown(df_all, df_cands)
        summary["methods"]["transit_dimming"] = st
        print(f"[transit_dimming] ok={st['n_stars_ok']}/{st['n_stars_total']} cands={st['n_candidates_fdr']} ({st['elapsed_sec']}s)")

    if "astrometric_orbit" in args.methods and df_transits is not None:
        df_all, df_cands, st = run_astrometric_orbit_pipeline(
            df_transits, dist_map=dist_map, fdr_q=args.fdr_q, min_significance=args.min_significance
        )
        df_cands.to_csv(args.out_dir / "astrometric_orbit_candidates.csv", index=False)
        if args.save_full:
            df_all.to_csv(args.out_dir / "astrometric_orbit_all.csv", index=False)
        st["by_role"] = _control_breakdown(df_all, df_cands)
        summary["methods"]["astrometric_orbit"] = st
        print(f"[astrometric_orbit] ok={st['n_stars_ok']}/{st['n_stars_total']} cands={st['n_candidates_fdr']} ({st['elapsed_sec']}s)")

    if "dyson_ir_excess" in args.methods:
        wise_df = pd.read_csv(wise_csv)
        sub_sample = sample_df
        if args.batches:
            sub_sample = sub_sample[sub_sample["batch_id"].isin(set(args.batches))].copy()
        if args.max_stars is not None:
            sub_sample = sub_sample.iloc[: int(args.max_stars)].copy()
        df_all, df_cands, st = run_dyson_ir_excess_pipeline(
            sub_sample, wise_df, fdr_q=args.fdr_q, min_significance=args.min_significance
        )
        df_cands.to_csv(args.out_dir / "dyson_ir_excess_candidates.csv", index=False)
        if args.save_full:
            df_all.to_csv(args.out_dir / "dyson_ir_excess_all.csv", index=False)
        st["by_role"] = _control_breakdown(df_all, df_cands)
        summary["methods"]["dyson_ir_excess"] = st
        print(f"[dyson_ir_excess] ok={st['n_stars_ok_wise']}/{st['n_stars_total']} cands={st['n_candidates_fdr']} ({st['elapsed_sec']}s)")

    (args.out_dir / "benchmark_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
