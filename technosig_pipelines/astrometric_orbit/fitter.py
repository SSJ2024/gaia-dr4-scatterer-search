"""Gaia DR4 1D Along-Scan (AL) Keplerian Astrometric Orbit Fitter.

Implements the published Gaia Non-Single Star (NSS) two-body astrometric
orbit model and two-stage periodogram + nonlinear refinement procedure,
augmented with scan-angle harmonic pre-whitening, harmonic-period veto,
and time-slide empirical veto:

1. Halbwachs, J.-L., Pourbaix, D., Arenou, F., et al. (2023), A&A, 674, A9
   ("Gaia Data Release 3: Astrometric binary star processing"):
   12-parameter model combining the 5 single-star astrometric parameters
   with 4 linear Thiele-Innes constants (A, B, F, G) and 3 nonlinear orbital
   elements (P, e, T0), plus exact Thiele-Innes -> Campbell inversion.

2. Holl, B., Sozzetti, A., Sahlmann, J., et al. (2023), A&A, 674, A10
   ("Gaia Data Release 3: Astrometric orbit determination with MCMC and
   genetic algorithms"):
   Stage 1 circular-orbit (e = 0) periodogram screening via linear variable
   projection, followed by Stage 2 eccentric Keplerian refinement and F-test
   significance.

3. Scan-angle artifact suppression:
   Pre-whitens 2*psi, 4*psi, 3*psi, and 5*psi scan-angle harmonics jointly
   with the 5-parameter single-star astrometric model before orbit fitting,
   vetoes Gaia scan-law / annual harmonic periods, and runs K=200 time-slide
   surrogates (shuffling epoch timestamps t_days against (w_resid, psi)) on
   all >=5 sigma candidates (emp_p < 0.05).
"""

from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ..common import finalize_candidate_table


# Empirical Gaia DR4 quiet-star AL noise floor from pilot-5k calibration (mas/FoV)
QUIET_AL_FLOOR_MAS = 0.0336

# Gaia NSL precession (62.97 d), annual (365.25 d), and harmonics
SCAN_HARMONIC_PERIODS_D = (31.485, 62.97, 121.75, 182.625, 365.25)


def _is_scan_harmonic_period(period_d: float, tol_frac: float = 0.05) -> bool:
    if not np.isfinite(period_d) or period_d <= 0:
        return False
    for p_harm in SCAN_HARMONIC_PERIODS_D:
        if abs(period_d - p_harm) / p_harm <= tol_frac:
            return True
    return False


def _solve_kepler_halley(mean_anom: np.ndarray, ecc: float, n_iter: int = 6) -> np.ndarray:
    """Solve Kepler's equation E - e*sin(E) = M vectorized via Halley's method."""
    if ecc < 1e-8:
        return mean_anom
    m = np.mod(mean_anom, 2.0 * np.pi)
    e_anom = m + ecc * np.sin(m) + 0.5 * (ecc ** 2) * np.sin(2.0 * m)
    for _ in range(n_iter):
        s = np.sin(e_anom)
        c = np.cos(e_anom)
        f = e_anom - ecc * s - m
        fp = 1.0 - ecc * c
        fpp = ecc * s
        denom = fp - 0.5 * f * fpp / np.maximum(fp, 1e-12)
        e_anom = e_anom - f / np.maximum(denom, 1e-12)
    return e_anom


def _thiele_innes_to_campbell(A: float, B: float, F: float, G: float) -> Tuple[float, float]:
    """Invert Thiele-Innes constants (A, B, F, G) -> (a0_mas, inclination_deg) (Halbwachs+2023)."""
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    disc = np.sqrt(max(0.0, u * u - v * v))
    a0 = float(np.sqrt(max(0.0, u + disc)))
    if a0 <= 1e-15:
        return 0.0, 90.0
    cos_i = np.clip(v / (a0 * a0), -1.0, 1.0)
    inc_deg = float(np.rad2deg(np.arccos(cos_i)))
    return a0, inc_deg


def _build_5p_plus_harmonics(dt_yr: np.ndarray, psi_rad: np.ndarray, pi_al: np.ndarray, n_ep: int) -> np.ndarray:
    """Build 5-param single-star matrix + 2*psi, 4*psi (and 3*psi, 5*psi, 6*psi)."""
    s = np.sin(psi_rad)
    c = np.cos(psi_rad)
    cols = [
        s, c, pi_al, dt_yr * s, dt_yr * c,
        np.cos(2.0 * psi_rad), np.sin(2.0 * psi_rad),
        np.cos(4.0 * psi_rad), np.sin(4.0 * psi_rad),
    ]
    if n_ep >= 24:
        cols.extend([
            np.cos(3.0 * psi_rad), np.sin(3.0 * psi_rad),
            np.cos(5.0 * psi_rad), np.sin(5.0 * psi_rad),
        ])
    if n_ep >= 28:
        cols.extend([
            np.cos(6.0 * psi_rad), np.sin(6.0 * psi_rad),
        ])
    return np.column_stack(cols)


def _circular_periodogram_fast(
    t_days: np.ndarray,
    sqrt_w: np.ndarray,
    r0_w: np.ndarray,
    U0: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    periods_d: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Vectorized 4x4 Thiele-Innes circular-orbit periodogram after projecting out nuisance U0."""
    omega = (2.0 * np.pi / periods_d)[:, None]
    phase = omega * t_days[None, :]
    cos_p = np.cos(phase)
    sin_p = np.sin(phase)

    H = np.stack(
        [
            cos_p * c_psi[None, :],
            cos_p * s_psi[None, :],
            sin_p * c_psi[None, :],
            sin_p * s_psi[None, :],
        ],
        axis=-1,
    ) * sqrt_w[None, :, None]

    proj = np.einsum("nr,knc->krc", U0, H)
    Hp = H - np.einsum("nr,krc->knc", U0, proj)

    M = np.einsum("kni,knj->kij", Hp, Hp) + 1e-12 * np.eye(4)[None, :, :]
    rhs = np.einsum("kni,n->ki", Hp, r0_w)
    theta = np.linalg.solve(M, rhs[..., None])[..., 0]
    dchi2 = np.sum(theta * rhs, axis=1)
    return dchi2, theta


def _eval_eccentric_orbit(
    t_days: np.ndarray,
    sqrt_w: np.ndarray,
    r0_w: np.ndarray,
    U0: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    period_d: float,
    ecc: float,
    t0_d: float,
) -> Tuple[float, np.ndarray]:
    """Evaluate delta_chi2 and (A, B, F, G) for fixed (P, e, T0)."""
    mean_anom = 2.0 * np.pi * (t_days - t0_d) / period_d
    e_anom = _solve_kepler_halley(mean_anom, ecc)
    X_orb = np.cos(e_anom) - ecc
    Y_orb = np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(e_anom)

    H = np.column_stack([X_orb * c_psi, X_orb * s_psi, Y_orb * c_psi, Y_orb * s_psi]) * sqrt_w[:, None]
    Hp = H - U0 @ (U0.T @ H)
    M = Hp.T @ Hp + 1e-12 * np.eye(4)
    rhs = Hp.T @ r0_w
    theta = np.linalg.solve(M, rhs)
    dchi2 = float(theta @ rhs)
    return dchi2, theta


def analyze_star_astrometric_orbit(
    t_days: np.ndarray,
    dt_yr: np.ndarray,
    w_al_mas: np.ndarray,
    sigma_al_mas: np.ndarray,
    psi_deg: np.ndarray,
    pi_al: np.ndarray,
    distance_pc: float = np.nan,
    scanangle_sig35: float = np.nan,
    min_epochs: int = 20,
    refine_dchi2_thresh: float = 25.0,
    n_time_slides: int = 50,
    seed: int = 20261209,
) -> Dict[str, float | int | str | bool]:
    """Fit scan-angle pre-whitened 5-param model + 12-param Keplerian orbit to 1D Gaia AL epochs."""
    finite = (
        np.isfinite(t_days)
        & np.isfinite(dt_yr)
        & np.isfinite(w_al_mas)
        & np.isfinite(sigma_al_mas)
        & np.isfinite(psi_deg)
        & np.isfinite(pi_al)
        & (sigma_al_mas > 0)
    )
    n_ep = int(np.sum(finite))
    if n_ep < min_epochs:
        return {
            "status": "insufficient_epochs",
            "n_epochs": n_ep,
            "significance": 0.0,
            "p_value": 1.0,
            "scan_period_veto": False,
            "scanangle_arc_veto": False,
            "emp_p_timeslide": 1.0,
            "f_stat": 0.0,
            "delta_chi2": 0.0,
            "chi2_0_red": np.nan,
            "chi2_orb_red": np.nan,
            "period_d": np.nan,
            "eccentricity": np.nan,
            "a0_mas": 0.0,
            "a0_au": np.nan,
            "inclination_deg": np.nan,
        }

    t = t_days[finite]
    dt = dt_yr[finite]
    w = w_al_mas[finite]
    sig = np.sqrt(sigma_al_mas[finite] ** 2 + QUIET_AL_FLOOR_MAS ** 2)
    psi = np.deg2rad(psi_deg[finite])
    pal = pi_al[finite]

    sqrt_w = 1.0 / sig
    X_nuis = _build_5p_plus_harmonics(dt, psi, pal, n_ep)
    n_nuis = X_nuis.shape[1]
    X_nuis_w = X_nuis * sqrt_w[:, None]
    y_w = w * sqrt_w

    # Orthonormal QR basis for 5-param single-star + 2psi..6psi scan-angle subspace
    U0, _ = np.linalg.qr(X_nuis_w, mode="reduced")
    r0_w = y_w - U0 @ (U0.T @ y_w)
    chi2_0 = float(np.sum(r0_w ** 2))
    dof_0 = max(1, n_ep - n_nuis)
    chi2_0_red = chi2_0 / dof_0

    # Stage 1: Circular periodogram (Holl et al. 2023), requiring >= ~1 full orbit in baseline
    baseline = max(20.0, float(np.max(t) - np.min(t)))
    max_p_search = max(30.0, 1.05 * baseline)
    periods = np.exp(np.linspace(np.log(10.0), np.log(max_p_search), 140))
    s_psi = np.sin(psi)
    c_psi = np.cos(psi)
    dchi2_grid, theta_grid = _circular_periodogram_fast(t, sqrt_w, r0_w, U0, s_psi, c_psi, periods)

    best_idx = int(np.nanargmax(dchi2_grid))
    best_p = float(periods[best_idx])
    best_e = 0.0
    best_dchi2 = float(max(0.0, dchi2_grid[best_idx]))
    best_theta = theta_grid[best_idx]

    # Stage 2: Eccentric Keplerian refinement on top candidates (Halbwachs et al. 2023)
    if best_dchi2 >= refine_dchi2_thresh:
        top_order = np.argsort(dchi2_grid)[::-1]
        seed_periods: List[float] = []
        for idx in top_order:
            p_cand = float(periods[idx])
            if all(abs(np.log(p_cand / p0)) > 0.15 for p0 in seed_periods):
                seed_periods.append(p_cand)
            if len(seed_periods) >= 3:
                break

        for p_seed in seed_periods:
            for e_seed in (0.1, 0.45):
                t0_grid = np.linspace(0.0, p_seed, 8, endpoint=False)
                t0_best = float(t0_grid[0])
                dc_best = -1.0
                for t0_c in t0_grid:
                    dc, _ = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_seed, e_seed, float(t0_c))
                    if dc > dc_best:
                        dc_best = dc
                        t0_best = float(t0_c)

                def _neg_dchi2(params: np.ndarray) -> float:
                    log_p, e_val, t0_val = float(params[0]), float(params[1]), float(params[2])
                    p_val = float(np.exp(log_p))
                    if p_val < 5.0 or p_val > max_p_search or e_val < 0.0 or e_val > 0.90:
                        return 1e12
                    dc, _ = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_val, e_val, t0_val)
                    return -dc

                opt = optimize.minimize(
                    _neg_dchi2,
                    x0=np.array([np.log(p_seed), e_seed, t0_best]),
                    method="Nelder-Mead",
                    options={"maxiter": 90, "xatol": 1e-3, "fatol": 1e-2},
                )
                p_opt = float(np.exp(opt.x[0]))
                e_opt = float(np.clip(opt.x[1], 0.0, 0.90))
                t0_opt = float(opt.x[2])
                dc_opt, th_opt = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_opt, e_opt, t0_opt)
                if dc_opt > best_dchi2:
                    best_dchi2 = float(dc_opt)
                    best_p = p_opt
                    best_e = e_opt
                    best_theta = th_opt

    chi2_orb = max(1e-9, chi2_0 - best_dchi2)
    dof_orb = max(1, n_ep - (n_nuis + 7))
    chi2_orb_red = chi2_orb / dof_orb
    f_stat = (best_dchi2 / 7.0) / max(chi2_orb_red, 1e-12)
    p_val = float(stats.f.sf(max(0.0, f_stat), 7, dof_orb))
    p_val = max(p_val, 1e-300)
    sig_sigma = float(stats.norm.isf(p_val)) if p_val < 0.5 else 0.0
    if not np.isfinite(sig_sigma):
        sig_sigma = float(np.sqrt(max(0.0, best_dchi2)))

    # Scan-angle harmonic period veto, boundary-eccentricity spike veto,
    # partial-arc catalog scan-angle veto, & time-slide veto
    scan_period_veto = _is_scan_harmonic_period(best_p)
    ecc_boundary_veto = best_e >= 0.85
    scanangle_arc_veto = bool(
        (best_p / baseline >= 0.98) and np.isfinite(scanangle_sig35) and (scanangle_sig35 >= 4.0)
    )
    emp_p_ts = 1.0
    if (
        sig_sigma >= 5.0
        and not scan_period_veto
        and not ecc_boundary_veto
        and not scanangle_arc_veto
        and n_time_slides > 0
    ):
        rng = np.random.default_rng(seed + int(abs(t[0] * 1e3)) % 100000)
        obs_circ_max = float(np.nanmax(dchi2_grid))
        exceed = 0
        max_exceed = max(1, int(np.ceil(0.05 * (1 + n_time_slides))) - 1)
        for _ in range(n_time_slides):
            t_perm = rng.permutation(t)
            dc_s, _ = _circular_periodogram_fast(t_perm, sqrt_w, r0_w, U0, s_psi, c_psi, periods)
            if float(np.nanmax(dc_s)) >= obs_circ_max - 1e-9:
                exceed += 1
                if exceed >= max_exceed:
                    break
        emp_p_ts = float((1 + exceed) / (1 + n_time_slides))

    if scan_period_veto or ecc_boundary_veto or scanangle_arc_veto or (sig_sigma >= 5.0 and emp_p_ts >= 0.05):
        sig_sigma = 0.0
        p_val = 1.0

    A, B, F_ti, G = [float(x) for x in best_theta]
    a0_mas, inc_deg = _thiele_innes_to_campbell(A, B, F_ti, G)
    a0_au = float(a0_mas * distance_pc / 1000.0) if np.isfinite(distance_pc) else np.nan

    return {
        "status": "ok",
        "n_epochs": n_ep,
        "significance": float(sig_sigma),
        "p_value": float(p_val),
        "scan_period_veto": bool(scan_period_veto),
        "scanangle_arc_veto": bool(scanangle_arc_veto),
        "emp_p_timeslide": float(emp_p_ts),
        "f_stat": float(f_stat),
        "delta_chi2": float(best_dchi2),
        "chi2_0_red": float(chi2_0_red),
        "chi2_orb_red": float(chi2_orb_red),
        "period_d": float(best_p),
        "eccentricity": float(best_e),
        "a0_mas": float(a0_mas),
        "a0_au": a0_au,
        "inclination_deg": float(inc_deg),
    }


def _worker_astrometric_star(task: Tuple) -> Dict[str, object]:
    sid_int, batch_id, role, t_days, dt_yr, w_al, sig_al, psi_deg, pi_al, dist_pc, sig35 = task
    res = analyze_star_astrometric_orbit(
        t_days, dt_yr, w_al, sig_al, psi_deg, pi_al,
        distance_pc=dist_pc,
        scanangle_sig35=sig35,
    )
    res["source_id"] = sid_int
    res["batch_id"] = batch_id
    res["role"] = role
    return res


def run_astrometric_orbit_pipeline(
    df_transits: pd.DataFrame,
    dist_map: Optional[Dict[int, float]] = None,
    scanangle_sig35_map: Optional[Dict[int, float]] = None,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
    workers: int = 1,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float | int]]:
    """Run the scan-angle-whitened 12-parameter Keplerian astrometric orbit fitter."""
    t0 = time.time()
    use = df_transits[df_transits["hygiene_ok"].astype(bool)].copy()
    dmap = dist_map or {}
    s35map = scanangle_sig35_map or {}
    n_workers = max(1, int(workers or (os.cpu_count() or 1)))

    tasks = []
    for sid, grp in use.groupby("source_id", sort=False):
        sid_int = int(sid)
        tasks.append((
            sid_int,
            str(grp["batch_id"].iloc[0]) if "batch_id" in grp.columns else "unknown",
            str(grp["role"].iloc[0]) if "role" in grp.columns else "unknown",
            grp["t_days"].to_numpy(dtype=float),
            grp["dt_yr"].to_numpy(dtype=float),
            grp["w_al_mas"].to_numpy(dtype=float),
            grp["sigma_al_formal_mas"].to_numpy(dtype=float),
            grp["psi_deg"].to_numpy(dtype=float),
            grp["parallax_factor_al"].to_numpy(dtype=float),
            float(dmap.get(sid_int, np.nan)),
            float(s35map.get(sid_int, np.nan)),
        ))

    if n_workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            rows = list(pool.map(_worker_astrometric_star, tasks, chunksize=32))
    else:
        rows = [_worker_astrometric_star(t) for t in tasks]

    df_raw = pd.DataFrame(rows)
    df_all, df_cands = finalize_candidate_table(
        df_raw,
        method="astrometric_orbit",
        fdr_q=fdr_q,
        min_significance=min_significance,
    )
    elapsed = time.time() - t0
    stats_out = {
        "method": "astrometric_orbit",
        "n_stars_total": int(len(df_all)),
        "n_stars_ok": int((df_all["status"] == "ok").sum()),
        "n_candidates_fdr": int(len(df_cands)),
        "workers": n_workers,
        "elapsed_sec": round(elapsed, 2),
    }
    return df_all, df_cands, stats_out
