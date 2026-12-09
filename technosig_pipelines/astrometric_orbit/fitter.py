"""Gaia DR4 1D Along-Scan (AL) Keplerian Astrometric Orbit Fitter.

Implements the published Gaia Non-Single Star (NSS) two-body astrometric
orbit model and two-stage periodogram + nonlinear refinement procedure:

1. Halbwachs, J.-L., Pourbaix, D., Arenou, F., et al. (2023), A&A, 674, A9
   ("Gaia Data Release 3: Astrometric binary star processing"):
   12-parameter model combining the 5 single-star astrometric parameters
   (Delta alpha*, Delta delta, Delta parallax, Delta mu_alpha*, Delta mu_delta)
   with the 4 linear Thiele-Innes constants (A, B, F, G) and 3 nonlinear
   orbital elements (P, e, T0), plus exact Thiele-Innes -> Campbell inversion
   for photocentric semi-major axis a0 and inclination i.

2. Holl, B., Sozzetti, A., Sahlmann, J., et al. (2023), A&A, 674, A10
   ("Gaia Data Release 3: Astrometric orbit determination with MCMC and
   genetic algorithms"):
   Stage 1 circular-orbit (e = 0) periodogram screening via linear variable
   projection (orthogonalizing out the 5-parameter single-star basis), followed
   by Stage 2 eccentric Keplerian refinement over (P, e, T0) and F-test
   significance comparing the 12-parameter orbit against the 5-parameter
   single-star solution.
"""

from __future__ import annotations

import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ..common import finalize_candidate_table


# Empirical Gaia DR4 quiet-star AL noise floor from pilot-5k calibration (mas/FoV)
QUIET_AL_FLOOR_MAS = 0.0336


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


def _build_5p_matrix(dt_yr: np.ndarray, psi_rad: np.ndarray, pi_al: np.ndarray) -> np.ndarray:
    s = np.sin(psi_rad)
    c = np.cos(psi_rad)
    return np.column_stack([s, c, pi_al, dt_yr * s, dt_yr * c])


def _circular_periodogram_fast(
    t_days: np.ndarray,
    sqrt_w: np.ndarray,
    r0_w: np.ndarray,
    Q0_sqrtw_X0: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    periods_d: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Vectorized 4x4 Thiele-Innes circular-orbit periodogram after projecting out 5-param M0."""
    # Precompute weighted trig columns for all periods: shape (K, N)
    omega = (2.0 * np.pi / periods_d)[:, None]
    phase = omega * t_days[None, :]
    cos_p = np.cos(phase)
    sin_p = np.sin(phase)

    # Orbit basis H has 4 columns per period: [cos*c_psi, cos*s_psi, sin*c_psi, sin*s_psi]
    # Apply sqrt(w) and project out the orthonormal 5-param basis U0 (shape N x 5):
    # H_proj = H_w - U0 @ (U0.T @ H_w)
    H = np.stack(
        [
            cos_p * c_psi[None, :],
            cos_p * s_psi[None, :],
            sin_p * c_psi[None, :],
            sin_p * s_psi[None, :],
        ],
        axis=-1,
    ) * sqrt_w[None, :, None]  # (K, N, 4)

    # Project out U0: (K, N, 4)
    proj = np.einsum("nr,knc->krc", Q0_sqrtw_X0, H)
    Hp = H - np.einsum("nr,krc->knc", Q0_sqrtw_X0, proj)

    # Normal equations M = Hp^T Hp (K, 4, 4), rhs = Hp^T r0_w (K, 4)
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
    min_epochs: int = 16,
    refine_dchi2_thresh: float = 25.0,
) -> Dict[str, float | int | str]:
    """Fit 5-param single-star model and 12-param Keplerian orbit to 1D Gaia AL epochs."""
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
    X0 = _build_5p_matrix(dt, psi, pal)
    X0_w = X0 * sqrt_w[:, None]
    y_w = w * sqrt_w

    # Orthonormal QR basis for 5-param single-star subspace
    U0, _ = np.linalg.qr(X0_w, mode="reduced")
    r0_w = y_w - U0 @ (U0.T @ y_w)
    chi2_0 = float(np.sum(r0_w ** 2))
    dof_0 = max(1, n_ep - 5)
    chi2_0_red = chi2_0 / dof_0

    # Stage 1: Circular periodogram (Holl et al. 2023)
    baseline = max(20.0, float(np.max(t) - np.min(t)))
    periods = np.exp(np.linspace(np.log(10.0), np.log(max(2500.0, 1.5 * baseline)), 140))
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
        # Pick up to 3 well-separated period peaks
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
                # Coarse T0 phase scan (8 phases)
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
                    if p_val < 5.0 or p_val > 5000.0 or e_val < 0.0 or e_val > 0.90:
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
    dof_orb = max(1, n_ep - 12)
    chi2_orb_red = chi2_orb / dof_orb
    f_stat = ((best_dchi2) / 7.0) / max(chi2_orb_red, 1e-12)
    p_val = float(stats.f.sf(max(0.0, f_stat), 7, dof_orb))
    p_val = max(p_val, 1e-300)
    # Convert F-test p-value to equivalent positive Gaussian sigma
    sig_sigma = float(stats.norm.isf(p_val)) if p_val < 0.5 else 0.0
    if not np.isfinite(sig_sigma):
        sig_sigma = float(np.sqrt(max(0.0, best_dchi2)))

    A, B, F_ti, G = [float(x) for x in best_theta]
    a0_mas, inc_deg = _thiele_innes_to_campbell(A, B, F_ti, G)
    a0_au = float(a0_mas * distance_pc / 1000.0) if np.isfinite(distance_pc) else np.nan

    return {
        "status": "ok",
        "n_epochs": n_ep,
        "significance": float(sig_sigma),
        "p_value": float(p_val),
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


def run_astrometric_orbit_pipeline(
    df_transits: pd.DataFrame,
    dist_map: Optional[Dict[int, float]] = None,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float | int]]:
    """Run the 12-parameter Keplerian astrometric orbit fitter across all stars."""
    t0 = time.time()
    use = df_transits[df_transits["hygiene_ok"].astype(bool)].copy()
    dmap = dist_map or {}

    rows: List[Dict[str, object]] = []
    for sid, grp in use.groupby("source_id", sort=False):
        sid_int = int(sid)
        res = analyze_star_astrometric_orbit(
            grp["t_days"].to_numpy(dtype=float),
            grp["dt_yr"].to_numpy(dtype=float),
            grp["w_al_mas"].to_numpy(dtype=float),
            grp["sigma_al_formal_mas"].to_numpy(dtype=float),
            grp["psi_deg"].to_numpy(dtype=float),
            grp["parallax_factor_al"].to_numpy(dtype=float),
            distance_pc=float(dmap.get(sid_int, np.nan)),
        )
        res["source_id"] = sid_int
        res["batch_id"] = str(grp["batch_id"].iloc[0]) if "batch_id" in grp.columns else "unknown"
        res["role"] = str(grp["role"].iloc[0]) if "role" in grp.columns else "unknown"
        rows.append(res)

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
        "elapsed_sec": round(elapsed, 2),
    }
    return df_all, df_cands, stats_out
