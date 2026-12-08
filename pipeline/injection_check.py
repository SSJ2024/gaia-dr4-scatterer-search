"""Lightweight synthetic injection-recovery & false-positive validation on real Gaia DR4 transits.

Injects known off-axis brightening signals (delta_AL = gamma * (f/(1+f)) * r_AL) into real
hygiene-cleaned pilot star transits (preserving real non-Gaussian noise, cadence, scan angles,
and TDI gate patterns) to verify Track A & Track B recovery completeness and empirical FPR.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from .models import analyze_single_star


def run_injection_recovery_subset(
    df_transits: pd.DataFrame,
    df_sample: pd.DataFrame,
    n_stars: int = 25,
    seed: int = 20261209,
) -> Dict:
    """Inject synthetic Track A glints (f_inj = 0.05, 0.10, 0.20; r_inj = 1, 2, 5 AU) into quiet stars."""
    rng = np.random.default_rng(seed)
    dist_map = dict(zip(df_sample["source_id"].astype(int), df_sample["distance_pc"].astype(float)))
    quiet_sids = df_sample.loc[
        (df_sample["ruwe"].fillna(99) < 1.25) & (df_sample["role"].isin(["neg_quiet_control", "pilot_fgk_ms"])),
        "source_id",
    ].astype(int).tolist()

    avail_sids = [s for s in quiet_sids if s in set(df_transits["source_id"].astype(int).unique())]
    chosen = avail_sids[:n_stars]

    scenarios = [
        {"name": "null_f0", "f_inj": 0.0, "a_au": 0.0},
        {"name": "trackA_1AU_f08", "f_inj": 0.08, "a_au": 1.0},
        {"name": "trackA_2AU_f05", "f_inj": 0.05, "a_au": 2.0},
        {"name": "trackA_5AU_f03", "f_inj": 0.03, "a_au": 5.0},
    ]

    summary: Dict[str, Dict] = {}
    for sc in scenarios:
        n_tested = 0
        n_rec_4s = 0
        n_rec_5s = 0
        snrs: List[float] = []
        r_ratio: List[float] = []

        for sid in chosen:
            g = df_transits[df_transits["source_id"] == sid].copy()
            clean = g[g["hygiene_ok"]]
            pairs = clean.loc[clean["in_two_fov_pair"], "pair_id"].unique()
            # Filter pairs with constant gate & g_class
            good_pairs = []
            for pid in pairs:
                sub = clean[clean["pair_id"] == pid]
                if sub["gate_mode"].nunique() == 1 and sub["g_class"].nunique() == 1:
                    good_pairs.append(pid)
            if len(clean) < 20 or len(good_pairs) < 2:
                continue

            d_pc = float(dist_map.get(sid, 120.0))
            if sc["f_inj"] > 0:
                pid_inj = int(rng.choice(good_pairs))
                mask = (g["pair_id"] == pid_inj) & g["hygiene_ok"]
                f0_est = float(np.median(clean["g_flux"]))
                # Random sky projection cos(psi - phi)
                phi = float(rng.uniform(0.0, 2.0 * np.pi))
                psi_p = np.deg2rad(g.loc[mask, "psi_deg"].to_numpy(dtype=np.float64))
                r_mas = 1000.0 * sc["a_au"] / d_pc
                proj = np.cos(psi_p - phi)
                delta_mas = (sc["f_inj"] / (1.0 + sc["f_inj"])) * r_mas * proj
                g.loc[mask, "g_flux"] = g.loc[mask, "g_flux"] + sc["f_inj"] * f0_est
                g.loc[mask, "w_al_mas"] = g.loc[mask, "w_al_mas"] + delta_mas

            res = analyze_single_star(g, distance_pc=d_pc, rho_wf=0.0, n_time_slides=100, rng=rng)
            if res["status"] != "ok":
                continue
            n_tested += 1
            snrs.append(res["track_a_astrom_snr"])
            if res["track_a_astrom_snr"] >= 4.0:
                n_rec_4s += 1
            if res["track_a_astrom_snr"] >= 5.0:
                n_rec_5s += 1
            if sc["a_au"] > 0 and res["r_al_au"] > 0:
                r_ratio.append(res["r_al_au"] / sc["a_au"])

        summary[sc["name"]] = {
            "f_inj": sc["f_inj"],
            "a_au": sc["a_au"],
            "n_tested": n_tested,
            "frac_ge_4sigma": round(n_rec_4s / max(n_tested, 1), 3),
            "frac_ge_5sigma": round(n_rec_5s / max(n_tested, 1), 3),
            "median_astrom_snr": round(float(np.median(snrs)), 3) if snrs else 0.0,
            "median_r_al_over_a_true": round(float(np.median(r_ratio)), 3) if r_ratio else None,
        }
    return summary
