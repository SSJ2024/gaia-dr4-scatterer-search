"""Cross-method candidate matching across all four technosignature pipelines.

Combines candidate tables from:
1. ``scatterer`` (existing brightening-only Gaia DR4 scatterer pipeline: ``candidates.csv``)
2. ``transit_dimming`` (``transit_dimming_candidates.csv``)
3. ``astrometric_orbit`` (``astrometric_orbit_candidates.csv``)
4. ``dyson_ir_excess`` (``dyson_ir_excess_candidates.csv``)

Produces:
- ``cross_method_candidates.csv``: per-star table showing which methods flagged
  each star, their significances, ``n_methods_flagged``, and
  ``is_multi_method`` (``n_methods_flagged >= 2``).
- ``cross_method_summary.json``: per-method counts, multi-method counts, and
  pairwise overlap matrix across all four methods.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


ALL_METHODS = ("scatterer", "transit_dimming", "astrometric_orbit", "dyson_ir_excess")


def _load_scatterer_candidates(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not path.exists():
        return pd.DataFrame(columns=["source_id", "batch_id", "role", "significance"])
    df = pd.read_csv(path)
    if df.empty:
        return pd.DataFrame(columns=["source_id", "batch_id", "role", "significance"])
    df["source_id"] = df["source_id"].astype(np.int64)
    if "significance" not in df.columns:
        ta = df["track_a_astrom_snr"].fillna(0.0) if "track_a_astrom_snr" in df.columns else 0.0
        tb = df["track_b_snr"].fillna(0.0) if "track_b_snr" in df.columns else 0.0
        df["significance"] = np.maximum(ta, tb)
    if "batch_id" not in df.columns:
        df["batch_id"] = "unknown"
    if "role" not in df.columns:
        df["role"] = "unknown"
    return df[["source_id", "batch_id", "role", "significance"]].drop_duplicates("source_id")


def _load_standard_candidates(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not path.exists():
        return pd.DataFrame(columns=["source_id", "batch_id", "role", "significance"])
    df = pd.read_csv(path)
    if df.empty:
        return pd.DataFrame(columns=["source_id", "batch_id", "role", "significance"])
    df["source_id"] = df["source_id"].astype(np.int64)
    return df[["source_id", "batch_id", "role", "significance"]].drop_duplicates("source_id")


def run_cross_method_matching(
    out_dir: Path,
    scatterer_candidates_csv: Optional[Path] = None,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Cross-match candidates across scatterer, transit_dimming, astrometric_orbit, and dyson_ir_excess."""
    tables: Dict[str, pd.DataFrame] = {
        "scatterer": _load_scatterer_candidates(scatterer_candidates_csv),
        "transit_dimming": _load_standard_candidates(out_dir / "transit_dimming_candidates.csv"),
        "astrometric_orbit": _load_standard_candidates(out_dir / "astrometric_orbit_candidates.csv"),
        "dyson_ir_excess": _load_standard_candidates(out_dir / "dyson_ir_excess_candidates.csv"),
    }

    meta: Dict[int, Tuple[str, str]] = {}
    sig_maps: Dict[str, Dict[int, float]] = {}
    id_sets: Dict[str, set] = {}

    for m_name, df in tables.items():
        id_sets[m_name] = set(df["source_id"].astype(int).tolist())
        sig_maps[m_name] = dict(zip(df["source_id"].astype(int), df["significance"].astype(float)))
        for sid, bid, role in zip(df["source_id"].astype(int), df["batch_id"].astype(str), df["role"].astype(str)):
            if sid not in meta:
                meta[sid] = (bid, role)

    all_ids = sorted(meta.keys())
    rows: List[Dict[str, object]] = []
    for sid in all_ids:
        bid, role = meta[sid]
        flagged = [m for m in ALL_METHODS if sid in id_sets[m]]
        sigs = {m: (float(sig_maps[m][sid]) if sid in sig_maps[m] else np.nan) for m in ALL_METHODS}
        max_sig = float(np.nanmax([sigs[m] for m in ALL_METHODS])) if flagged else 0.0
        rows.append({
            "source_id": sid,
            "batch_id": bid,
            "role": role,
            "n_methods_flagged": len(flagged),
            "is_multi_method": len(flagged) >= 2,
            "methods_flagged": ",".join(flagged),
            "max_significance": max_sig,
            "scatterer_sig": sigs["scatterer"],
            "transit_dimming_sig": sigs["transit_dimming"],
            "astrometric_orbit_sig": sigs["astrometric_orbit"],
            "dyson_ir_excess_sig": sigs["dyson_ir_excess"],
        })

    df_cross = pd.DataFrame(rows)
    if not df_cross.empty:
        df_cross = df_cross.sort_values(
            ["n_methods_flagged", "max_significance"], ascending=[False, False]
        ).reset_index(drop=True)

    pairwise: Dict[str, Dict[str, int]] = {}
    for m1 in ALL_METHODS:
        pairwise[m1] = {}
        for m2 in ALL_METHODS:
            pairwise[m1][m2] = int(len(id_sets[m1] & id_sets[m2]))

    multi_df = df_cross[df_cross["is_multi_method"]] if not df_cross.empty else df_cross
    summary: Dict[str, object] = {
        "n_unique_stars_flagged": int(len(df_cross)),
        "n_multi_method_2plus": int(len(multi_df)),
        "n_multi_method_3plus": int((df_cross["n_methods_flagged"] >= 3).sum()) if not df_cross.empty else 0,
        "counts_by_method": {m: int(len(id_sets[m])) for m in ALL_METHODS},
        "pairwise_overlap": pairwise,
        "multi_method_by_role": (
            multi_df["role"].value_counts().to_dict() if not multi_df.empty else {}
        ),
    }

    df_cross.to_csv(out_dir / "cross_method_candidates.csv", index=False)
    (out_dir / "cross_method_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return df_cross, summary
