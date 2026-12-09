"""Periodic & Aperiodic Megastructure Transit / Dimming Search for Gaia DR4.

Implements two complementary published photometric dimming methods on Gaia DR4
cleaned G-band epoch photometry (``transits_clean.parquet``):

1. Periodic box-shaped transit search via Box-fitting Least Squares (BLS):
   Kovacs, G., Zucker, S., & Mazeh, T. (2002), A&A, 391, 369
   ("A box-fitting algorithm in the search for periodic transits"),
   using ``astropy.timeseries.BoxLeastSquares`` restricted to positive flux
   decrements (dimmings, ``depth > 0``) with >= 3 in-transit epochs across
   >= 2 distinct transit windows.

2. Aperiodic, asymmetric deep dimming search (KIC 8462852 / Boyajian's Star):
   Boyajian, T. S., LaCourse, D. M., Rappaport, S. A., et al. (2016),
   MNRAS, 457, 3988 ("Planet Hunters IX. KIC 8462852 - where's the flux?"),
   quantifying negative flux excursions below the robust quiet baseline
   normalized by the Gaia quiet-star photometric floor, visit-clustered
   (> 0.25 d separation), and requiring dimming-dominated asymmetry
   (dimming SNR >> brightening SNR) to separate megastructure/dust dips from
   symmetric stellar variability.
"""

from __future__ import annotations

import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from scipy import stats

from ..common import finalize_candidate_table


# Empirical Gaia DR4 quiet-star G-band photometric floor from pilot-5k calibration:
# median sigma_G = 2.338 mmag -> 2.338e-3 / 1.0857 = 2.153e-3 fractional flux.
QUIET_G_FLUX_FLOOR = 0.002153


def _cluster_visits(t_days: np.ndarray, z: np.ndarray, gap_days: float = 0.25) -> Tuple[np.ndarray, np.ndarray]:
    """Combine epochs within ``gap_days`` (e.g. 106.5-min FoV pairs) into independent visits."""
    order = np.argsort(t_days)
    t_s = t_days[order]
    z_s = z[order]
    visit_t: List[float] = []
    visit_z: List[float] = []
    cur_z: List[float] = [float(z_s[0])]
    cur_t: List[float] = [float(t_s[0])]
    for tk, zk in zip(t_s[1:], z_s[1:]):
        if tk - cur_t[-1] <= gap_days:
            cur_t.append(float(tk))
            cur_z.append(float(zk))
        else:
            # Combine z-scores Stouffer-style: sum(z) / sqrt(n)
            visit_t.append(float(np.mean(cur_t)))
            visit_z.append(float(np.sum(cur_z) / np.sqrt(len(cur_z))))
            cur_t = [float(tk)]
            cur_z = [float(zk)]
    visit_t.append(float(np.mean(cur_t)))
    visit_z.append(float(np.sum(cur_z) / np.sqrt(len(cur_z))))
    return np.asarray(visit_t, dtype=float), np.asarray(visit_z, dtype=float)


def analyze_star_transit_dimming(
    t_days: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray,
    min_epochs: int = 12,
    bls_durations_d: Tuple[float, ...] = (0.05, 0.12, 0.25),
) -> Dict[str, float | int | str | bool]:
    """Run Kovacs+2002 BLS and Boyajian+2016 aperiodic dimming analysis on one star."""
    finite = np.isfinite(t_days) & np.isfinite(flux) & np.isfinite(flux_err) & (flux > 0) & (flux_err > 0)
    t = t_days[finite]
    f = flux[finite]
    fe = flux_err[finite]
    n_ep = int(len(t))
    if n_ep < min_epochs:
        return {
            "status": "insufficient_epochs",
            "n_epochs": n_ep,
            "significance": 0.0,
            "p_value": 1.0,
            "dimming_mode": "none",
            "bls_period_d": np.nan,
            "bls_duration_d": np.nan,
            "bls_depth_frac": 0.0,
            "bls_snr": 0.0,
            "bls_sde": 0.0,
            "bls_n_in_transit": 0,
            "bls_n_transits": 0,
            "max_dim_frac": 0.0,
            "n_dim_visits_3sig": 0,
            "n_dim_visits_5sig": 0,
            "dim_snr_aperiodic": 0.0,
            "bright_snr_aperiodic": 0.0,
            "dim_asymmetry": 0.0,
        }

    order = np.argsort(t)
    t = t[order]
    f = f[order]
    fe = fe[order]

    # Robust quiet baseline (median is insensitive to deep dips or flares)
    f0 = float(np.median(f))
    rel_f = f / f0
    # Upper-half scatter (rel_f >= 1.0) measures intrinsic stellar variability without being inflated by dips
    upper_dev = rel_f[rel_f >= 1.0] - 1.0
    sigma_upper = float(1.4826 * np.median(upper_dev)) if len(upper_dev) >= 3 else 0.0
    rel_fe = np.sqrt((fe / f0) ** 2 + QUIET_G_FLUX_FLOOR ** 2 + sigma_upper ** 2)
    z = (rel_f - 1.0) / rel_fe

    # 1. Boyajian et al. (2016) aperiodic & asymmetric dimming metrics
    _, vz = _cluster_visits(t, z, gap_days=0.25)
    dim_visits_3 = vz[vz < -3.0]
    dim_visits_5 = vz[vz < -5.0]
    bright_visits_3 = vz[vz > 3.0]

    dim_snr_ap = float(np.sqrt(np.sum(dim_visits_3 ** 2))) if len(dim_visits_3) else 0.0
    bright_snr_ap = float(np.sqrt(np.sum(bright_visits_3 ** 2))) if len(bright_visits_3) else 0.0
    dim_asym = float((dim_snr_ap - bright_snr_ap) / (dim_snr_ap + bright_snr_ap + 1e-6))
    max_dim_frac = float(max(0.0, 1.0 - np.min(rel_f)))

    # Require >= 2 independent dimming visits and dimming-dominated asymmetry
    valid_aperiodic = (len(dim_visits_3) >= 2) and (dim_asym >= 0.5)
    ap_score = dim_snr_ap if valid_aperiodic else 0.0

    # 2. Kovacs, Zucker & Mazeh (2002) periodic Box-fitting Least Squares (BLS)
    baseline_d = float(t[-1] - t[0])
    bls_period = np.nan
    bls_dur = np.nan
    bls_depth = 0.0
    bls_snr = 0.0
    bls_sde = 0.0
    bls_n_in = 0
    bls_n_tr = 0

    if baseline_d >= 5.0:
        max_p = min(500.0, 0.5 * baseline_d)
        min_p = 0.5
        if max_p > min_p * 1.2:
            durations = np.asarray([d for d in bls_durations_d if d < 0.4 * min_p], dtype=float)
            if len(durations) == 0:
                durations = np.asarray([0.05, 0.12], dtype=float)
            bls = BoxLeastSquares(t, rel_f, dy=rel_fe)
            periods = np.exp(np.linspace(np.log(min_p), np.log(max_p), 400))
            res = bls.power(periods, durations, objective="snr")
            pwr = np.where(np.isfinite(res.power), res.power, 0.0)
            best_idx = int(np.argmax(pwr))
            cand_p = float(res.period[best_idx])
            cand_dur = float(res.duration[best_idx])
            cand_t0 = float(res.transit_time[best_idx])
            cand_depth = float(res.depth[best_idx])
            med_pwr = float(np.median(pwr))
            mad_pwr = max(1e-6, float(1.4826 * np.median(np.abs(pwr - med_pwr))))
            cand_sde = float((pwr[best_idx] - med_pwr) / mad_pwr)

            if cand_depth > 0.0 and pwr[best_idx] > 0.0:
                in_tr = bls.transit_mask(t, cand_p, cand_dur, cand_t0)
                bls_n_in = int(np.sum(in_tr))
                bls_n_out = int(n_ep - bls_n_in)
                if bls_n_in >= 3 and bls_n_out >= 5:
                    t_in = t[in_tr]
                    tr_cycles = np.unique(np.round((t_in - cand_t0) / cand_p).astype(int))
                    bls_n_tr = int(len(tr_cycles))
                    # Out-of-transit scatter-normalized transit SNR (Kovacs et al. 2002)
                    oot_f = rel_f[~in_tr]
                    sigma_oot = max(QUIET_G_FLUX_FLOOR, float(1.4826 * np.median(np.abs(oot_f - np.median(oot_f)))))
                    cand_snr_oot = float(cand_depth / (sigma_oot * np.sqrt(1.0 / bls_n_in + 1.0 / bls_n_out)))
                    if bls_n_tr >= 2 and cand_sde >= 5.0:
                        bls_period = cand_p
                        bls_dur = cand_dur
                        bls_depth = cand_depth
                        bls_snr = cand_snr_oot
                        bls_sde = cand_sde

    # Combine periodic BLS and aperiodic Boyajian channels
    if bls_snr >= ap_score and bls_snr > 0.0:
        sig = bls_snr
        mode = "periodic_bls"
        p_val = float(stats.norm.sf(sig))
    elif ap_score > 0.0:
        sig = ap_score
        mode = "aperiodic_dim"
        p_val = float(stats.chi2.sf(sig ** 2, df=max(1, len(dim_visits_3))) * (0.5 ** len(dim_visits_3)))
        p_val = max(p_val, 1e-300)
    else:
        sig = 0.0
        mode = "none"
        p_val = 1.0

    return {
        "status": "ok",
        "n_epochs": n_ep,
        "significance": float(sig),
        "p_value": float(p_val),
        "dimming_mode": mode,
        "bls_period_d": float(bls_period) if np.isfinite(bls_period) else np.nan,
        "bls_duration_d": float(bls_dur) if np.isfinite(bls_dur) else np.nan,
        "bls_depth_frac": float(bls_depth),
        "bls_snr": float(bls_snr),
        "bls_sde": float(bls_sde),
        "bls_n_in_transit": int(bls_n_in),
        "bls_n_transits": int(bls_n_tr),
        "max_dim_frac": float(max_dim_frac),
        "n_dim_visits_3sig": int(len(dim_visits_3)),
        "n_dim_visits_5sig": int(len(dim_visits_5)),
        "dim_snr_aperiodic": float(dim_snr_ap),
        "bright_snr_aperiodic": float(bright_snr_ap),
        "dim_asymmetry": float(dim_asym),
    }


def run_transit_dimming_pipeline(
    df_transits: pd.DataFrame,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float | int]]:
    """Run the periodic + aperiodic transit/dimming pipeline across all stars."""
    t0 = time.time()
    use = df_transits[df_transits["hygiene_ok"].astype(bool)].copy()
    flux_col = "af_flux_clean" if "af_flux_clean" in use.columns else "g_flux"
    err_col = "af_flux_err_clean" if "af_flux_err_clean" in use.columns else "g_flux_error"

    rows: List[Dict[str, object]] = []
    for sid, grp in use.groupby("source_id", sort=False):
        res = analyze_star_transit_dimming(
            grp["t_days"].to_numpy(dtype=float),
            grp[flux_col].to_numpy(dtype=float),
            grp[err_col].to_numpy(dtype=float),
        )
        res["source_id"] = int(sid)
        res["batch_id"] = str(grp["batch_id"].iloc[0]) if "batch_id" in grp.columns else "unknown"
        res["role"] = str(grp["role"].iloc[0]) if "role" in grp.columns else "unknown"
        rows.append(res)

    df_raw = pd.DataFrame(rows)
    df_all, df_cands = finalize_candidate_table(
        df_raw,
        method="transit_dimming",
        fdr_q=fdr_q,
        min_significance=min_significance,
    )
    elapsed = time.time() - t0
    stats_out = {
        "method": "transit_dimming",
        "n_stars_total": int(len(df_all)),
        "n_stars_ok": int((df_all["status"] == "ok").sum()),
        "n_candidates_fdr": int(len(df_cands)),
        "n_periodic_bls_cands": int((df_cands["dimming_mode"] == "periodic_bls").sum()) if len(df_cands) else 0,
        "n_aperiodic_cands": int((df_cands["dimming_mode"] == "aperiodic_dim").sum()) if len(df_cands) else 0,
        "elapsed_sec": round(elapsed, 2),
    }
    return df_all, df_cands, stats_out
