"""Shared data-loading, standardized candidate schema, and BH FDR utilities.

Every pipeline in ``technosig_pipelines`` accepts the exact data products
produced by the Gaia DR4 Phase II/III fetch:
- Sample table CSV (e.g. ``00-sample/sample-5k.csv``)
- Per-batch cleaned transits parquet (``batches/batch-XXX/processed/transits_clean.parquet``)
- AllWISE cross-match CSV (e.g. ``00-sample/wise-crossmatch.csv``)

And emits both:
- Full per-star results table
- Standardized candidate table with columns comparable to
  ``pilot-5k/candidates/candidates.csv`` (``source_id``, ``batch_id``, ``role``,
  ``method``, ``significance``, ``p_value``, ``bh_q``, ``fdr_pass``, plus
  method-specific physical/diagnostic columns).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd


STANDARD_CANDIDATE_PREFIX = [
    "source_id",
    "batch_id",
    "role",
    "method",
    "significance",
    "p_value",
    "bh_q",
    "fdr_pass",
]


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR adjusted q-values for finite p-values."""
    p = np.asarray(p_values, dtype=float)
    q = np.ones_like(p)
    finite = np.isfinite(p)
    m = int(np.sum(finite))
    if m == 0:
        return q
    pf = np.clip(p[finite], 0.0, 1.0)
    order = np.argsort(pf)
    ranked = pf[order]
    raw_q = ranked * m / np.arange(1, m + 1, dtype=float)
    # Enforce monotonicity from largest to smallest p-value
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    monotone_q = np.clip(monotone_q, 0.0, 1.0)
    qf = np.empty_like(pf)
    qf[order] = monotone_q
    q[finite] = qf
    return q


def discover_batch_transits(data_root: Path, batches: Optional[Iterable[str]] = None) -> List[Tuple[str, Path]]:
    """Find ``(batch_id, transits_clean.parquet)`` pairs under ``data_root/batches``."""
    batches_dir = data_root / "batches"
    if batches is not None:
        wanted = list(batches)
        out = []
        for bid in wanted:
            p = batches_dir / bid / "processed" / "transits_clean.parquet"
            if p.exists():
                out.append((bid, p))
        return out
    out = []
    for p in sorted(batches_dir.glob("batch-*/processed/transits_clean.parquet")):
        bid = p.parent.parent.name
        out.append((bid, p))
    return out


def load_sample_table(sample_csv: Path) -> pd.DataFrame:
    """Load the Gaia sample CSV with integer ``source_id`` and clean metadata maps."""
    df = pd.read_csv(sample_csv)
    df["source_id"] = df["source_id"].astype(np.int64)
    if "batch_id" not in df.columns:
        df["batch_id"] = "unknown"
    if "role" not in df.columns:
        df["role"] = "science"
    return df


def load_transits_for_batches(
    data_root: Path,
    sample_df: Optional[pd.DataFrame] = None,
    batches: Optional[Iterable[str]] = None,
    max_stars: Optional[int] = None,
) -> pd.DataFrame:
    """Load and concatenate ``transits_clean.parquet`` across requested batches."""
    pairs = discover_batch_transits(data_root, batches=batches)
    if not pairs:
        raise FileNotFoundError(f"No transits_clean.parquet files found under {data_root / 'batches'}")
    frames = []
    for bid, p in pairs:
        df = pd.read_parquet(p)
        if "batch_id" not in df.columns:
            df["batch_id"] = bid
        frames.append(df)
    all_df = pd.concat(frames, ignore_index=True)
    all_df["source_id"] = all_df["source_id"].astype(np.int64)
    if sample_df is not None:
        batch_map = dict(zip(sample_df["source_id"], sample_df["batch_id"].astype(str)))
        role_map = dict(zip(sample_df["source_id"], sample_df["role"].astype(str)))
        all_df["batch_id"] = all_df["source_id"].map(batch_map).fillna(all_df["batch_id"])
        all_df["role"] = all_df["source_id"].map(role_map).fillna("unknown")
    else:
        if "role" not in all_df.columns:
            all_df["role"] = "unknown"
    if max_stars is not None:
        keep_ids = all_df["source_id"].drop_duplicates().iloc[: int(max_stars)]
        all_df = all_df[all_df["source_id"].isin(set(keep_ids))].copy()
    return all_df


def finalize_candidate_table(
    df_results: pd.DataFrame,
    method: str,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Attach BH FDR q-values, standardize prefix columns, and extract candidates."""
    out = df_results.copy()
    out["method"] = method
    ok_mask = out["status"].eq("ok") & np.isfinite(out["p_value"]) & np.isfinite(out["significance"])
    out["bh_q"] = 1.0
    if ok_mask.any():
        out.loc[ok_mask, "bh_q"] = benjamini_hochberg(out.loc[ok_mask, "p_value"].to_numpy(dtype=float))
    out["fdr_pass"] = ok_mask & (out["significance"] >= min_significance) & (out["bh_q"] < fdr_q)

    # Order columns with standardized prefix first
    extra_cols = [c for c in out.columns if c not in STANDARD_CANDIDATE_PREFIX]
    ordered = [c for c in STANDARD_CANDIDATE_PREFIX if c in out.columns] + extra_cols
    out = out[ordered]

    cands = out[out["fdr_pass"]].sort_values(["bh_q", "significance"], ascending=[True, False]).reset_index(drop=True)
    return out, cands
