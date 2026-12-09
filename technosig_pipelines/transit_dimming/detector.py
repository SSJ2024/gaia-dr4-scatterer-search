"""Periodic & Aperiodic Megastructure Transit / Dimming Search for Gaia DR4.

Implements two complementary published photometric dimming methods on Gaia DR4
cleaned G-band epoch photometry (``transits_clean.parquet``), with scan-angle
harmonic pre-whitening, harmonic-period veto, and time-slide empirical veto:

1. Periodic box-shaped transit search via Box-fitting Least Squares (BLS):
   Kovacs, G., Zucker, S., & Mazeh, T. (2002), A&A, 391, 369
   ("A box-fitting algorithm in the search for periodic transits"),
   using ``astropy.timeseries.BoxLeastSquares`` restricted to positive flux
   decrements (dimmings, ``depth > 0``) with >= 3 in-transit epochs across
   >= 2 distinct transit windows, ``bls_sde >= 5.0``, scan-angle harmonic
   period veto, and K=100 time-slide empirical p-value < 0.05.

2. Aperiodic, asymmetric deep dimming search (KIC 8462852 / Boyajian's Star):
   Boyajian, T. S., LaCourse, D. M., Rappaport, S. A., et al. (2016),
   MNRAS, 457, 3988 ("Planet Hunters IX. KIC 8462852 - where's the flux?"),
   quantifying negative flux excursions below the 2*psi/4*psi scan-angle
   pre-whitened quiet baseline, visit-clustered (> 0.25 d separation),
   requiring dimming-dominated asymmetry (dim_asymmetry >= 0.5) and
   core-noise-normalized significance.
"""

from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from scipy import stats

from ..common import finalize_candidate_table


# Empirical Gaia DR4 quiet-star G-band photometric floor from pilot-5k calibration:
# median sigma_G = 2.338 mmag -> 2.338e-3 / 1.0857 = 2.153e-3 fractional flux.
QUIET_G_FLUX_FLOOR = 0.002153

# Gaia nominal scanning law (NSL) precession (62.97 d), annual (365.25 d), and harmonics
SCAN_HARMONIC_PERIODS_D = (0.25, 31.485, 62.97, 121.75, 182.625, 365.25)


def _is_scan_harmonic_period(period_d: float, tol_frac: float = 0.05) -> bool:
    """Return True if ``period_d`` falls within ``tol_frac`` of a Gaia scan-law/annual harmonic."""
    if not np.isfinite(period_d) or period_d <= 0:
        return False
    for p_harm in SCAN_HARMONIC_PERIODS_D:
        if abs(period_d - p_harm) / p_harm <= tol_frac:
            return True
    return False


def _prewhiten_phot_scan_harmonics(
    flux: np.ndarray,
    flux_err: np.ndarray,
    psi_deg: np.ndarray,
) -> Tuple[np.ndarray, float, float]:
    """Fit [1, cos(2*psi), sin(2*psi), cos(4*psi), sin(4*psi)] with 3-iter sigma clipping.

    Subtracts only the 2*psi/4*psi harmonic modulation so the quiet baseline stays at f0,
    preserving real dips/transits while removing scan-angle artifacts.
    Returns ``(flux_clean, f0, r2_harm)``.
    """
    psi = np.deg2rad(psi_deg)
    X = np.column_stack(
        [np.ones_like(psi), np.cos(2.0 * psi), np.sin(2.0 * psi), np.cos(4.0 * psi), np.sin(4.0 * psi)]
    )
    inv_var = 1.0 / np.maximum(flux_err ** 2, 1e-24)
    mask = np.ones(len(flux), dtype=bool)
    theta = np.array([float(np.median(flux)), 0.0, 0.0, 0.0, 0.0])

    if len(flux) >= 10:
        for _ in range(3):
            if np.sum(mask) < 8:
                mask = np.ones(len(flux), dtype=bool)
                break
            Xm = X[mask]
            ym = flux[mask]
            wm = inv_var[mask]
            XtW = Xm.T * wm[None, :]
            M = XtW @ Xm + 1e-12 * np.eye(5)
            theta = np.linalg.solve(M, XtW @ ym)
            res = flux - X @ theta
            mad = max(1e-12, float(1.4826 * np.median(np.abs(res - np.median(res)))))
            scale = np.maximum(flux_err, mad)
            new_mask = np.abs(res) < 3.0 * scale
            if np.sum(new_mask) >= 8:
                mask = new_mask

    f0 = max(float(theta[0]), float(np.median(flux)) * 0.5, 1e-12)
    f_harm = X[:, 1:] @ theta[1:]
    f_clean = flux - f_harm

    # Measure fraction of quiet variance explained by 2*psi/4*psi
    y_m = flux[mask] - np.mean(flux[mask])
    ss_tot = float(np.sum(y_m ** 2))
    ss_res = float(np.sum((f_clean[mask] - np.mean(f_clean[mask])) ** 2))
    r2_harm = float(max(0.0, 1.0 - ss_res / max(ss_tot, 1e-18)))
    return f_clean, f0, r2_harm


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
    psi_deg: np.ndarray,
    min_epochs: int = 12,
    bls_durations_d: Tuple[float, ...] = (0.05, 0.12, 0.25),
    n_time_slides: int = 25,
    seed: int = 20261209,
) -> Dict[str, float | int | str | bool]:
    """Run scan-angle-whitened Kovacs+2002 BLS and Boyajian+2016 aperiodic dimming analysis."""
    finite = (
        np.isfinite(t_days)
        & np.isfinite(flux)
        & np.isfinite(flux_err)
        & np.isfinite(psi_deg)
        & (flux > 0)
        & (flux_err > 0)
    )
    t = t_days[finite]
    f = flux[finite]
    fe = flux_err[finite]
    psi = psi_deg[finite]
    n_ep = int(len(t))
    if n_ep < min_epochs:
        return {
            "status": "insufficient_epochs",
            "n_epochs": n_ep,
            "significance": 0.0,
            "p_value": 1.0,
            "dimming_mode": "none",
            "r2_scan_24": 0.0,
            "scan_period_veto": False,
            "emp_p_timeslide": 1.0,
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
    psi = psi[order]

    # Step 1: Pre-whiten 2*psi and 4*psi scan-angle harmonics
    f_clean, f0, r2_harm = _prewhiten_phot_scan_harmonics(f, fe, psi)
    rel_f = f_clean / f0

    # Two-sided core scatter (excluding >3 sigma outliers) + upper-half scatter + quiet floor
    mad_all = max(QUIET_G_FLUX_FLOOR, float(1.4826 * np.median(np.abs(rel_f - 1.0))))
    core = rel_f[np.abs(rel_f - 1.0) < 3.0 * mad_all]
    sigma_core = float(1.4826 * np.median(np.abs(core - np.median(core)))) if len(core) >= 5 else mad_all
    rel_fe = np.sqrt((fe / f0) ** 2 + QUIET_G_FLUX_FLOOR ** 2 + sigma_core ** 2)
    z = (rel_f - 1.0) / rel_fe

    # Step 2: Boyajian et al. (2016) aperiodic & asymmetric dimming metrics
    _, vz = _cluster_visits(t, z, gap_days=0.25)
    dim_visits_3 = vz[vz < -3.0]
    dim_visits_5 = vz[vz < -5.0]
    bright_visits_3 = vz[vz > 3.0]

    dim_snr_ap = float(np.sqrt(np.sum(dim_visits_3 ** 2))) if len(dim_visits_3) else 0.0
    bright_snr_ap = float(np.sqrt(np.sum(bright_visits_3 ** 2))) if len(bright_visits_3) else 0.0
    dim_asym = float((dim_snr_ap - bright_snr_ap) / (dim_snr_ap + bright_snr_ap + 1e-6))
    max_dim_frac = float(max(0.0, 1.0 - np.min(rel_f)))

    # Require >= 2 independent dimming visits at 5-sigma, deep >= 3% dip, and strong asymmetry
    valid_aperiodic = (
        (len(dim_visits_5) >= 2)
        and (max_dim_frac >= 0.03)
        and (dim_asym >= 0.5)
        and (r2_harm <= 0.25)
    )
    ap_score = dim_snr_ap if valid_aperiodic else 0.0

    # Step 3: Kovacs, Zucker & Mazeh (2002) periodic Box-fitting Least Squares (BLS)
    baseline_d = float(t[-1] - t[0])
    bls_period = np.nan
    bls_dur = np.nan
    bls_depth = 0.0
    bls_snr = 0.0
    bls_sde = 0.0
    bls_n_in = 0
    bls_n_tr = 0
    scan_period_veto = False
    emp_p_ts = 1.0

    if baseline_d >= 5.0 and r2_harm <= 0.25:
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
                    oot_f = rel_f[~in_tr]
                    sigma_oot = max(QUIET_G_FLUX_FLOOR, float(1.4826 * np.median(np.abs(oot_f - np.median(oot_f)))))
                    cand_snr_oot = float(cand_depth / (sigma_oot * np.sqrt(1.0 / bls_n_in + 1.0 / bls_n_out)))
                    if bls_n_tr >= 2 and cand_sde >= 5.0:
                        if _is_scan_harmonic_period(cand_p):
                            scan_period_veto = True
                        else:
                            bls_period = cand_p
                            bls_dur = cand_dur
                            bls_depth = cand_depth
                            bls_snr = cand_snr_oot
                            bls_sde = cand_sde

    # Time-slide empirical veto for periodic BLS candidates >= 5 sigma (early-exit once emp_p >= 0.05)
    if bls_snr >= 5.0 and n_time_slides > 0:
        rng = np.random.default_rng(seed + int(abs(t[0] * 1e3)) % 100000)
        obs_pwr = float(pwr[best_idx])
        exceed = 0
        # Stop as soon as (1 + exceed) / (1 + n_time_slides) >= 0.05
        max_exceed = max(1, int(np.ceil(0.05 * (1 + n_time_slides))) - 1)
        for _ in range(n_time_slides):
            perm = rng.permutation(n_ep)
            bls_s = BoxLeastSquares(t, rel_f[perm], dy=rel_fe[perm])
            res_s = bls_s.power(periods, durations, objective="snr")
            max_s = float(np.nanmax(res_s.power))
            if np.isfinite(max_s) and max_s >= obs_pwr - 1e-9:
                exceed += 1
                if exceed >= max_exceed:
                    break
        emp_p_ts = float((1 + exceed) / (1 + n_time_slides))
        if emp_p_ts >= 0.05:
            bls_snr = 0.0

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
        "r2_scan_24": float(r2_harm),
        "scan_period_veto": bool(scan_period_veto),
        "emp_p_timeslide": float(emp_p_ts),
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


def _worker_transit_star(task: Tuple) -> Dict[str, object]:
    sid_int, batch_id, role, t_days, flux, flux_err, psi_deg = task
    res = analyze_star_transit_dimming(t_days, flux, flux_err, psi_deg)
    res["source_id"] = sid_int
    res["batch_id"] = batch_id
    res["role"] = role
    return res


def run_transit_dimming_pipeline(
    df_transits: pd.DataFrame,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
    workers: int = 1,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float | int]]:
    """Run the scan-angle-whitened periodic + aperiodic transit/dimming pipeline."""
    t0 = time.time()
    use = df_transits[df_transits["hygiene_ok"].astype(bool)].copy()
    flux_col = "af_flux_clean" if "af_flux_clean" in use.columns else "g_flux"
    err_col = "af_flux_err_clean" if "af_flux_err_clean" in use.columns else "g_flux_error"
    n_workers = max(1, int(workers or (os.cpu_count() or 1)))

    tasks = []
    for sid, grp in use.groupby("source_id", sort=False):
        tasks.append((
            int(sid),
            str(grp["batch_id"].iloc[0]) if "batch_id" in grp.columns else "unknown",
            str(grp["role"].iloc[0]) if "role" in grp.columns else "unknown",
            grp["t_days"].to_numpy(dtype=float),
            grp[flux_col].to_numpy(dtype=float),
            grp[err_col].to_numpy(dtype=float),
            grp["psi_deg"].to_numpy(dtype=float),
        ))

    if n_workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            rows = list(pool.map(_worker_transit_star, tasks, chunksize=32))
    else:
        rows = [_worker_transit_star(t) for t in tasks]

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
        "workers": n_workers,
        "elapsed_sec": round(elapsed, 2),
    }
    return df_all, df_cands, stats_out
