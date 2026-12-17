"""Staged non-nested models, profile-GLS detection, empirical nulls, and physical closure.

Implements manuscript.pdf Sections 4.1-4.3, 5.1-5.4, 6.1-6.3, 7.1, 8.1, and Appendix A.5:
- M0: 5-parameter quiet single star + constant F_{G,0}
- M1: M0 + opposite-parity scan-angle harmonics (3*psi, 5*psi AL; 2*psi, 4*psi G; eqs. 5-6)
      with P ~ 1 yr annual-aliasing flag
- M1,var: M1 + unconstrained positive photometric excursions f_i >= 0 with strictly zero
          astrometric displacement (d_i = 0)
- M2,fixed: M1 + stationary VIM r = const (+ linear PM drift option for background blends)
- M2,lens: M1 + Paczynski astrometric microlensing A(u) & Einstein centroid deflection
- M3 (staged strictly by illuminated visit count):
    - Stage 3a (Track A, >=1 illuminated two-FoV pair): 2 params (r_AL, f_ev) via joint
      (w_i, F_{G,i}) nuisance-projected GLS (eq. 26)
    - Stage 3b (Track B, >=3 independent revisit clusters): 2D r(t) reconstruction +
      conjunction polarity-reversal diagnostic (Fig. 4b)
    - Stage 3c (>=8 illuminated visits only): guarded to prevent underdetermined fits
- Empirical null calibration (Sec. 8.1):
    - Time-slide / epoch-permutation surrogates
    - Dimming-side mirror test (Delta F_G < 0)
    - Benjamini-Hochberg FDR (q < 0.01) & FWER (p < 0.01)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from .config import (
    C_LIGHT,
    GATE12_MAX_GATED_FREL,
    GATE12_MAX_ILLUM_FREL,
    GATE12_MIN_MIXED_TRANSIT_FRAC,
    GATE12_MIN_UNIQUE_GATES,
    H_PLANCK,
    K_BOLTZ,
    R_SUN_AU,
)


def build_astrometric_design_matrix(
    dt_yr: np.ndarray,
    psi_deg: np.ndarray,
    parallax_factor_al: np.ndarray,
    include_harmonics: bool = True,
) -> np.ndarray:
    """Design matrix X_AL for M0 (5 cols) or M1 (9 cols: + cos/sin 3*psi, 5*psi; eq. 5)."""
    psi = np.deg2rad(psi_deg)
    s = np.sin(psi)
    c = np.cos(psi)
    cols = [s, c, parallax_factor_al, dt_yr * s, dt_yr * c]
    if include_harmonics:
        cols.extend([np.cos(3.0 * psi), np.sin(3.0 * psi), np.cos(5.0 * psi), np.sin(5.0 * psi)])
    return np.column_stack(cols)


def build_photometric_design_matrix(
    psi_deg: np.ndarray,
    include_harmonics: bool = True,
) -> np.ndarray:
    """Design matrix X_G for constant flux (1 col) or M1 (5 cols: + cos/sin 2*psi, 4*psi; eq. 6)."""
    psi = np.deg2rad(psi_deg)
    ones = np.ones_like(psi)
    if not include_harmonics:
        return ones[:, None]
    return np.column_stack([ones, np.cos(2.0 * psi), np.sin(2.0 * psi), np.cos(4.0 * psi), np.sin(4.0 * psi)])


def wls_fit(X: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """Weighted least squares returning (theta, resid, chi2, projected_precision_Q)."""
    inv_var = 1.0 / np.maximum(sigma ** 2, 1e-24)
    # Solve (X^T C^-1 X) theta = X^T C^-1 y using stabilized normal equations
    XtW = X.T * inv_var[None, :]
    M = XtW @ X
    # Light ridge for numerical rank safety on sparse scan angles
    reg = 1e-12 * np.eye(M.shape[0])
    M_inv = np.linalg.pinv(M + reg)
    theta = M_inv @ (XtW @ y)
    resid = y - X @ theta
    chi2 = float(np.sum(inv_var * (resid ** 2)))
    # Projected precision matrix Q = C^-1 - C^-1 X (X^T C^-1 X)^-1 X^T C^-1 (eq. 35)
    Q = np.diag(inv_var) - (XtW.T @ M_inv @ XtW)
    return theta, resid, chi2, Q


def robust_baseline_flux(flux: np.ndarray, sigma_f: np.ndarray, psi_deg: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Estimate quiet baseline flux under M1 (2*psi, 4*psi) using iterative sigma clipping.

    Excludes positive brightening excursions (>3 sigma) so baseline F0 is not biased upward.
    """
    X_g = build_photometric_design_matrix(psi_deg, include_harmonics=True)
    mask = np.ones(len(flux), dtype=bool)
    theta = np.zeros(X_g.shape[1])
    for _ in range(3):
        if np.sum(mask) < X_g.shape[1] + 2:
            mask = np.ones(len(flux), dtype=bool)
            break
        theta, _, _, _ = wls_fit(X_g[mask], flux[mask], sigma_f[mask])
        res = flux - X_g @ theta
        mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        scale = np.maximum(sigma_f, mad)
        # Clip >3 sigma excursions (both signs for quiet baseline estimation)
        new_mask = np.abs(res) < 3.0 * scale
        if np.sum(new_mask) >= X_g.shape[1] + 2:
            mask = new_mask
    f_model = X_g @ theta
    f0 = float(theta[0])
    resid_f = flux - f_model
    f_ratio = resid_f / max(f0, 1e-12)
    return f_model, resid_f, f_ratio, f0


def compute_nuisance_projected_snr(
    resid_w: np.ndarray,
    h: np.ndarray,
    Q: np.ndarray,
) -> Tuple[float, float, float]:
    """Exact profile-GLS amplitude, uncertainty, and signed S/N (eq. 26 & Appendix A.5)."""
    hQh = float(h @ (Q @ h))
    if hQh <= 1e-18:
        return 0.0, np.inf, 0.0
    alpha_hat = float(h @ (Q @ resid_w)) / hQh
    sigma_alpha = float(np.sqrt(1.0 / hQh))
    snr = alpha_hat / sigma_alpha
    return alpha_hat, sigma_alpha, snr


def joint_errors_in_variables_track_a(
    resid_w: np.ndarray,
    resid_f: np.ndarray,
    f0: float,
    sigma_w: np.ndarray,
    sigma_f: np.ndarray,
    Q_al: np.ndarray,
    pair_mask: np.ndarray,
    rho_wf: float = 0.0,
    sign: float = +1.0,
) -> Dict[str, float]:
    """Fit Stage 3a (Track A) on a single two-FoV pair jointly in (w_i, F_{G,i}).

    Avoids errors-in-variables attenuation bias (Sec. 4.1) by fitting latent event flux ratio
    f_ev >= 0 (or <= 0 for dimming mirror test with sign=-1) and projected offset r_AL jointly
    with empirical flux-centroid correlation rho_wf.
    """
    idx = np.where(pair_mask)[0]
    if len(idx) < 2:
        return {
            "f_ev": 0.0,
            "f_ev_err": np.inf,
            "phot_snr": 0.0,
            "delta_al_mas": 0.0,
            "delta_al_err_mas": np.inf,
            "astrom_snr": 0.0,
            "r_al_mas": 0.0,
            "joint_chi2_gain": 0.0,
        }

    # Photometric latent flux ratio f_ev across the pair
    sf_rel = sigma_f[idx] / max(f0, 1e-12)
    f_obs = sign * (resid_f[idx] / max(f0, 1e-12))
    iv_f = 1.0 / np.maximum(sf_rel ** 2, 1e-18)
    f_ev = float(np.sum(iv_f * f_obs) / np.sum(iv_f))
    f_ev_err = float(np.sqrt(1.0 / np.sum(iv_f)))
    phot_snr = f_ev / max(f_ev_err, 1e-18)

    if f_ev <= 0.0:
        return {
            "f_ev": f_ev,
            "f_ev_err": f_ev_err,
            "phot_snr": phot_snr,
            "delta_al_mas": 0.0,
            "delta_al_err_mas": np.inf,
            "astrom_snr": 0.0,
            "r_al_mas": 0.0,
            "joint_chi2_gain": 0.0,
        }

    # Conditional centroid residual removing expected correlated instrumental flux-centroid term
    # E[eps_w | eps_F] = rho_wf * (sigma_w / sigma_f) * eps_F  (Sec. 4.2)
    eps_f_cond = resid_f.copy()
    eps_f_cond[idx] = resid_f[idx] - sign * f0 * f_ev
    w_corr = resid_w - rho_wf * (sigma_w / np.maximum(sigma_f, 1e-12)) * eps_f_cond

    # Profile-GLS template h = 1 on pair transits, 0 elsewhere (eq. 26)
    h = np.zeros(len(resid_w), dtype=np.float64)
    h[idx] = 1.0
    # Inflate effective variance slightly for conditional covariance (1 - rho^2) safety
    delta_hat, delta_err, astrom_snr = compute_nuisance_projected_snr(w_corr, h, Q_al)
    # Invert delta_AL = (f / (1 + f)) * r_AL (conservative lower bound since gamma <= 1)
    r_al_mas = abs(delta_hat) * (1.0 + f_ev) / max(f_ev, 1e-9)
    # Delta chi2 over M1,var (isolating astrometric-photometric coupling itself!)
    chi2_gain_over_m1var = float(astrom_snr ** 2)

    return {
        "f_ev": f_ev,
        "f_ev_err": f_ev_err,
        "phot_snr": phot_snr,
        "delta_al_mas": delta_hat,
        "delta_al_err_mas": delta_err,
        "astrom_snr": abs(astrom_snr),
        "signed_astrom_snr": astrom_snr,
        "r_al_mas": r_al_mas,
        "joint_chi2_gain": chi2_gain_over_m1var,
    }


def fit_m2_fixed_vim(
    resid_w: np.ndarray,
    f_ratio: np.ndarray,
    psi_deg: np.ndarray,
    dt_yr: np.ndarray,
    Q_al: np.ndarray,
    include_pm_drift: bool = False,
) -> Dict[str, float]:
    """Fit M2,fixed: stationary sky-plane VIM r = (r_a*, r_d) (and optional PM drift)."""
    pos_f = np.maximum(f_ratio, 0.0)
    eta = pos_f / (1.0 + pos_f)
    psi = np.deg2rad(psi_deg)
    H_cols = [eta * np.sin(psi), eta * np.cos(psi)]
    if include_pm_drift:
        H_cols.extend([eta * dt_yr * np.sin(psi), eta * dt_yr * np.cos(psi)])
    H = np.column_stack(H_cols)
    HQH = H.T @ (Q_al @ H)
    if np.linalg.cond(HQH) > 1e12 or np.max(np.abs(eta)) < 1e-6:
        return {"m2_fixed_chi2_gain": 0.0, "r_fixed_mas": 0.0, "r_a_mas": 0.0, "r_d_mas": 0.0}
    theta = np.linalg.pinv(HQH + 1e-12 * np.eye(HQH.shape[0])) @ (H.T @ (Q_al @ resid_w))
    chi2_gain = float(theta @ (HQH @ theta))
    return {
        "m2_fixed_chi2_gain": max(chi2_gain, 0.0),
        "r_fixed_mas": float(np.hypot(theta[0], theta[1])),
        "r_a_mas": float(theta[0]),
        "r_d_mas": float(theta[1]),
    }


def fit_m2_microlensing(
    t_days: np.ndarray,
    f_ratio: np.ndarray,
    sigma_f_rel: np.ndarray,
    resid_w: np.ndarray,
    psi_deg: np.ndarray,
    Q_al: np.ndarray,
) -> Dict[str, float]:
    """Lightweight M2,lens Paczynski amplification + Einstein centroid deflection test.

    Only fits around the peak brightening epoch if a >=3 sigma brightening exists.
    """
    snr_f = f_ratio / np.maximum(sigma_f_rel, 1e-9)
    peak_idx = int(np.argmax(snr_f))
    if snr_f[peak_idx] < 3.0 or f_ratio[peak_idx] <= 0.0:
        return {"m2_lens_chi2_gain": 0.0, "lens_u0": np.nan, "lens_tE_d": np.nan, "lens_thetaE_mas": np.nan}

    t0_init = float(t_days[peak_idx])
    # Fit photometric Paczynski curve A(u) - 1 = (u^2+2)/(u*sqrt(u^2+4)) - 1
    def phot_loss(params: np.ndarray) -> float:
        u0, log_tE, dt0 = params
        if u0 <= 0.05 or u0 > 5.0 or log_tE < -1.0 or log_tE > 3.0:
            return 1e12
        tE = 10.0 ** log_tE
        u = np.sqrt(u0 ** 2 + ((t_days - (t0_init + dt0)) / tE) ** 2)
        A_minus_1 = (u ** 2 + 2.0) / (u * np.sqrt(u ** 2 + 4.0)) - 1.0
        return float(np.sum(((f_ratio - A_minus_1) / np.maximum(sigma_f_rel, 1e-6)) ** 2))

    res = optimize.minimize(phot_loss, x0=np.array([1.0, 1.3, 0.0]), method="Nelder-Mead", options={"maxiter": 150})
    u0, log_tE, dt0 = res.x
    tE = 10.0 ** np.clip(log_tE, -1.0, 3.0)
    u0 = float(np.clip(u0, 0.05, 5.0))
    tau = (t_days - (t0_init + dt0)) / tE
    u = np.sqrt(u0 ** 2 + tau ** 2)
    # 2D Einstein deflection vector components proportional to (u0, tau) / (u^2 + 2)
    psi = np.deg2rad(psi_deg)
    h1 = (u0 / (u ** 2 + 2.0)) * np.sin(psi)
    h2 = (u0 / (u ** 2 + 2.0)) * np.cos(psi)
    h3 = (tau / (u ** 2 + 2.0)) * np.sin(psi)
    h4 = (tau / (u ** 2 + 2.0)) * np.cos(psi)
    H = np.column_stack([h1, h2, h3, h4])
    HQH = H.T @ (Q_al @ H)
    if np.linalg.cond(HQH) > 1e12:
        return {"m2_lens_chi2_gain": 0.0, "lens_u0": u0, "lens_tE_d": tE, "lens_thetaE_mas": 0.0}
    theta = np.linalg.pinv(HQH + 1e-12 * np.eye(4)) @ (H.T @ (Q_al @ resid_w))
    chi2_gain = float(max(theta @ (HQH @ theta), 0.0))
    theta_e = float(np.sqrt(0.5 * np.sum(theta ** 2)))
    return {
        "m2_lens_chi2_gain": chi2_gain,
        "lens_u0": u0,
        "lens_tE_d": float(tE),
        "lens_thetaE_mas": theta_e,
    }


def evaluate_track_b_and_polarity(
    df_clean: pd.DataFrame,
    resid_w: np.ndarray,
    resid_f: np.ndarray,
    f0: float,
    sigma_w: np.ndarray,
    sigma_f: np.ndarray,
    Q_al: np.ndarray,
    rho_wf: float = 0.0,
    phot_snr_thresh: float = 2.5,
    sign: float = +1.0,
) -> Dict[str, float]:
    """Track B (Stage 3b): multi-epoch (>=3 independent revisit clusters) 2D r(t) & polarity test.

    Also enforces Stage 3c guard: full 11-param reflector fit is prohibited unless >=8
    illuminated independent visits exist (Section 7.1).
    """
    f_rel = sign * (resid_f / max(f0, 1e-12))
    sf_rel = sigma_f / max(f0, 1e-12)
    illum_mask = (f_rel / np.maximum(sf_rel, 1e-9)) >= phot_snr_thresh
    n_illum_transits = int(np.sum(illum_mask))
    visits = df_clean["visit_id"].to_numpy()
    illum_visits = np.unique(visits[illum_mask])
    n_illum_visits = int(len(illum_visits))

    out = {
        "track_b_n_illum_transits": n_illum_transits,
        "track_b_n_illum_visits": n_illum_visits,
        "stage_3b_eligible": n_illum_visits >= 3,
        "stage_3c_eligible": n_illum_visits >= 8,
        "track_b_chi2_gain_static": 0.0,
        "track_b_chi2_gain_moving": 0.0,
        "track_b_delta_moving_vs_static": 0.0,
        "track_b_snr": 0.0,
        "polarity_flip_score": np.nan,
    }
    if n_illum_visits < 3 or n_illum_transits < 3:
        return out

    # Remove conditional instrumental flux-centroid covariance
    eps_f_cond = np.where(illum_mask, 0.0, resid_f)
    w_corr = resid_w - rho_wf * (sigma_w / np.maximum(sigma_f, 1e-12)) * eps_f_cond

    eta = np.where(illum_mask, f_rel / (1.0 + np.maximum(f_rel, 0.0)), 0.0)
    psi = np.deg2rad(df_clean["psi_deg"].to_numpy(dtype=np.float64))
    dt_yr = df_clean["dt_yr"].to_numpy(dtype=np.float64)

    # Static 2D offset on illuminated epochs
    H_stat = np.column_stack([eta * np.sin(psi), eta * np.cos(psi)])
    M_stat = H_stat.T @ (Q_al @ H_stat)
    th_stat = np.linalg.pinv(M_stat + 1e-12 * np.eye(2)) @ (H_stat.T @ (Q_al @ w_corr))
    chi2_stat = float(max(th_stat @ (M_stat @ th_stat), 0.0))

    # Stage 3b linear-motion 2D r(t) = r0 + v * dt (4 params, identifiable for >=3 visits)
    H_mov = np.column_stack([eta * np.sin(psi), eta * np.cos(psi), eta * dt_yr * np.sin(psi), eta * dt_yr * np.cos(psi)])
    M_mov = H_mov.T @ (Q_al @ H_mov)
    th_mov = np.linalg.pinv(M_mov + 1e-12 * np.eye(4)) @ (H_mov.T @ (Q_al @ w_corr))
    chi2_mov = float(max(th_mov @ (M_mov @ th_mov), 0.0))

    # Conjunction polarity-reversal diagnostic (Fig. 4b): compare signed residual before vs after peak
    t_ill = df_clean["t_days"].to_numpy(dtype=np.float64)[illum_mask]
    f_ill = f_rel[illum_mask]
    w_ill = w_corr[illum_mask]
    t_peak = t_ill[int(np.argmax(f_ill))]
    pre = w_ill[t_ill < t_peak]
    post = w_ill[t_ill > t_peak]
    if len(pre) >= 1 and len(post) >= 1:
        # Negative product indicates sign flip across peak (forward-scattering dust signature)
        med_pre = float(np.median(pre))
        med_post = float(np.median(post))
        denom = max(abs(med_pre) * abs(med_post), 1e-9)
        polarity_score = float(np.sign(med_pre * med_post) * min(abs(med_pre), abs(med_post)) / max(abs(med_pre), abs(med_post), 1e-9))
    else:
        polarity_score = np.nan

    out.update(
        {
            "track_b_chi2_gain_static": chi2_stat,
            "track_b_chi2_gain_moving": chi2_mov,
            "track_b_delta_moving_vs_static": max(chi2_mov - chi2_stat, 0.0),
            "track_b_snr": float(np.sqrt(max(chi2_mov, 0.0))),
            "polarity_flip_score": polarity_score,
        }
    )
    return out


def physical_closure_bounds(
    distance_pc: float,
    f_opt: float,
    delta_al_mas: float,
) -> Dict[str, float]:
    """Compute coupled spatial localization r_AL (eq. 24) and min cross-section (eq. 25)."""
    if f_opt <= 0 or distance_pc <= 0:
        return {"r_al_au": 0.0, "min_cross_section_au2": 0.0, "r_al_over_rsun": 0.0}
    delta_arcsec = abs(delta_al_mas) * 1e-3
    r_al_au = distance_pc * ((1.0 + f_opt) / f_opt) * delta_arcsec
    min_cs_au2 = 4.0 * np.pi * (distance_pc ** 2) * (((1.0 + f_opt) ** 2) / f_opt) * (delta_arcsec ** 2)
    return {
        "r_al_au": float(r_al_au),
        "min_cross_section_au2": float(min_cs_au2),
        "r_al_over_rsun": float(r_al_au / R_SUN_AU),
    }


def planck_bnu(wavelength_um: float, temp_k: float) -> float:
    """Planck function B_nu(lambda, T) in SI units (W m^-2 Hz^-1 sr^-1)."""
    lam = wavelength_um * 1e-6
    nu = C_LIGHT / lam
    x = (H_PLANCK * nu) / (K_BOLTZ * max(temp_k, 1.0))
    if x > 700:
        return 0.0
    return float((2.0 * H_PLANCK * (nu ** 3) / (C_LIGHT ** 2)) / np.expm1(x))


def thermal_ir_upper_limit(
    excess_flux_ratio_ul: float,
    wavelength_um: float,
    t_dust_k: float,
    t_star_k: float = 5778.0,
) -> float:
    """Invert eq. (22) to obtain f_IR^UL(T) from mid-IR excess-to-photosphere ratio upper limit."""
    b_dust = planck_bnu(wavelength_um, t_dust_k)
    b_star = planck_bnu(wavelength_um, t_star_k)
    if b_dust <= 0 or b_star <= 0:
        return np.inf
    return float(excess_flux_ratio_ul * ((t_dust_k / t_star_k) ** 4) * (b_star / b_dust))


# Empirically calibrated quiet-star noise floor from Phase II smoke-100 + batch-001
# (median sigma_AL(M1) ~ 0.034 mas/FoV, median sigma_G ~ 2.6 mmag across G=9-15).
EMPIRICAL_QUIET_SIGMA_AL_BINS: Tuple[Tuple[float, float, float], ...] = (
    (0.0, 10.5, 0.0350),
    (10.5, 12.0, 0.0316),
    (12.0, 13.0, 0.0281),
    (13.0, 14.0, 0.0365),
    (14.0, 99.0, 0.0521),
)
EMPIRICAL_QUIET_SIGMA_G_MMAG_BINS: Tuple[Tuple[float, float, float], ...] = (
    (0.0, 10.5, 1.680),
    (10.5, 12.0, 3.012),
    (12.0, 13.0, 2.722),
    (13.0, 14.0, 3.064),
    (14.0, 99.0, 2.500),
)
DEFAULT_QUIET_SIGMA_AL_MAS: float = 0.034
DEFAULT_QUIET_SIGMA_G_MMAG: float = 2.6


def quiet_star_noise_floor(g_mag: float) -> Tuple[float, float]:
    """Return empirically calibrated quiet-star (sigma_AL_mas, sigma_G_mmag) for apparent G."""
    if not np.isfinite(g_mag):
        return DEFAULT_QUIET_SIGMA_AL_MAS, DEFAULT_QUIET_SIGMA_G_MMAG
    sig_al = DEFAULT_QUIET_SIGMA_AL_MAS
    for lo, hi, val in EMPIRICAL_QUIET_SIGMA_AL_BINS:
        if lo <= g_mag < hi:
            sig_al = val
            break
    sig_g = DEFAULT_QUIET_SIGMA_G_MMAG
    for lo, hi, val in EMPIRICAL_QUIET_SIGMA_G_MMAG_BINS:
        if lo <= g_mag < hi:
            sig_g = val
            break
    return sig_al, sig_g


def analyze_single_star(
    df_star: pd.DataFrame,
    distance_pc: float = 100.0,
    rho_wf: float = 0.0,
    n_time_slides: int = 200,
    rng: Optional[np.random.Generator] = None,
) -> Dict[str, float]:
    """Run full M0 -> M1 -> M1,var -> M2,fixed -> M2,lens -> M3a/3b + empirical nulls on one star."""
    if rng is None:
        rng = np.random.default_rng(20261208)

    df = df_star[df_star["hygiene_ok"]].sort_values("t_days").reset_index(drop=True)
    sid = int(df_star["source_id"].iloc[0])
    n_tot = int(len(df_star))
    n_ok = int(len(df))

    base = {
        "source_id": sid,
        "n_transits_total": n_tot,
        "n_transits_hygiene_ok": n_ok,
        "n_visits": int(df["visit_id"].nunique()) if n_ok else 0,
        "n_two_fov_pairs": int(df.loc[df["in_two_fov_pair"], "pair_id"].nunique()) if n_ok else 0,
        "status": "ok",
    }
    if n_ok < 15:
        base["status"] = "insufficient_transits"
        return base

    dt_yr = df["dt_yr"].to_numpy(dtype=np.float64)
    t_days = df["t_days"].to_numpy(dtype=np.float64)
    psi_deg = df["psi_deg"].to_numpy(dtype=np.float64)
    pfac = df["parallax_factor_al"].to_numpy(dtype=np.float64)
    w_al = df["w_al_mas"].to_numpy(dtype=np.float64)
    sig_w = df["sigma_al_formal_mas"].to_numpy(dtype=np.float64)
    g_flux = df["g_flux"].to_numpy(dtype=np.float64)
    sig_f = df["g_flux_error"].to_numpy(dtype=np.float64)
    g_med = float(np.nanmedian(df["g_mag"].to_numpy(dtype=np.float64))) if "g_mag" in df.columns else np.nan
    sigma_al_floor, sigma_g_floor_mmag = quiet_star_noise_floor(g_med)

    # Gate & window-class empirical offset nuisance columns (manuscript Sec. 3.2)
    gates = df["gate_mode"].to_numpy(dtype=int)
    gclasses = df["g_class"].to_numpy(dtype=int)
    gate_dummies = []
    u_gates = np.unique(gates)
    if len(u_gates) > 1:
        # Drop most common gate as reference level
        ref_gate = u_gates[np.argmax([np.sum(gates == g) for g in u_gates])]
        for g in u_gates:
            if g != ref_gate and np.sum(gates == g) >= 2:
                gate_dummies.append((gates == g).astype(np.float64))
    u_gc = np.unique(gclasses)
    if len(u_gc) > 1:
        ref_gc = u_gc[np.argmax([np.sum(gclasses == c) for c in u_gc])]
        for c in u_gc:
            if c != ref_gc and np.sum(gclasses == c) >= 2:
                gate_dummies.append((gclasses == c).astype(np.float64))
    X_gate = np.column_stack(gate_dummies) if gate_dummies else None

    # --- M0: 5-param astrometry + constant flux ---
    X0 = build_astrometric_design_matrix(dt_yr, psi_deg, pfac, include_harmonics=False)
    th0, res_w0, chi2_w0, _ = wls_fit(X0, w_al, sig_w)
    # Record per-star chi2_red diagnostic, but use the empirically calibrated quiet-star
    # noise floor (not per-star self-inflation) so real sustained VIM/orbital signals are not suppressed.
    dof0 = max(n_ok - 5, 1)
    al_scale = float(np.sqrt(max(chi2_w0 / dof0, 1.0)))
    sig_w_eff = np.maximum(sig_w, sigma_al_floor)

    # --- M1: M0 + odd AL harmonics (3*psi, 5*psi) + empirical gate/window offsets ---
    X1_base = build_astrometric_design_matrix(dt_yr, psi_deg, pfac, include_harmonics=True)
    X1 = np.column_stack([X1_base, X_gate]) if X_gate is not None else X1_base
    th1, res_w1, chi2_w1, Q_al = wls_fit(X1, w_al, sig_w_eff)
    # Also compute unscaled harmonic chi2 drop to flag scan-angle dominated / P~1yr aliases
    _, _, chi2_w1_unscaled, _ = wls_fit(X1_base, w_al, sig_w)
    harmonic_delta_chi2 = float(max(chi2_w0 - chi2_w1_unscaled, 0.0))
    harm_amp3 = float(np.hypot(th1[5], th1[6]))
    harm_amp5 = float(np.hypot(th1[7], th1[8]))

    # Quiet photometric baseline under M1 (2*psi, 4*psi) + empirical gate/window offsets
    f_model, res_f1, f_ratio, f0 = robust_baseline_flux(g_flux, sig_f, psi_deg)
    if X_gate is not None:
        # Remove empirical gate/g_class zero-point offset in flux as well
        th_fg, res_fg, _, _ = wls_fit(np.column_stack([np.ones(n_ok), X_gate]), res_f1, sig_f)
        res_f1 = res_fg
        f_ratio = res_f1 / max(f0, 1e-12)
    sf_rel = sig_f / max(f0, 1e-12)
    # Use empirically calibrated quiet-star photometric floor (from smoke-100 + batch-001)
    # instead of per-star MAD self-inflation (which suppressed sustained variable movers like VIMO).
    sig_f_floor = max(f0, 1e-12) * (sigma_g_floor_mmag / 1085.736)
    sig_f_eff = np.maximum(sig_f, sig_f_floor)
    sf_rel_eff = sig_f_eff / max(f0, 1e-12)

    # --- Track A (Stage 3a): scan all 106.5-min two-FoV pairs for positive brightenings ---
    pair_ids = df["pair_id"].to_numpy()
    in_pair = df["in_two_fov_pair"].to_numpy()
    unique_pairs = np.unique(pair_ids[in_pair])

    best_pos = {"astrom_snr": 0.0, "phot_snr": 0.0, "f_ev": 0.0, "delta_al_mas": 0.0, "r_al_mas": 0.0, "joint_chi2_gain": 0.0}
    best_pos_score = -1.0
    best_neg = {"astrom_snr": 0.0, "phot_snr": 0.0, "f_ev": 0.0, "delta_al_mas": 0.0, "joint_chi2_gain": 0.0}
    best_neg_score = -1.0

    for pid in unique_pairs:
        pmask = pair_ids == pid
        # Enforce constant TDI gate and window class across the 106.5-min pair (Sec. 3.2)
        if len(np.unique(gates[pmask])) > 1 or len(np.unique(gclasses[pmask])) > 1:
            continue
        r_pos = joint_errors_in_variables_track_a(res_w1, res_f1, f0, sig_w_eff, sig_f_eff, Q_al, pmask, rho_wf=rho_wf, sign=+1.0)
        # Require positive brightening (>=3 sigma phot) before scoring astrometric significance
        if r_pos["phot_snr"] >= 3.0 and r_pos["astrom_snr"] > best_pos_score:
            best_pos_score = r_pos["astrom_snr"]
            best_pos = r_pos
        # Dimming-side mirror test (Delta F_G < 0; Sec. 8.1)
        r_neg = joint_errors_in_variables_track_a(res_w1, res_f1, f0, sig_w_eff, sig_f_eff, Q_al, pmask, rho_wf=rho_wf, sign=-1.0)
        if r_neg["phot_snr"] >= 3.0 and r_neg["astrom_snr"] > best_neg_score:
            best_neg_score = r_neg["astrom_snr"]
            best_neg = r_neg

    # --- Time-slide / epoch-permutation empirical null for Track A (Sec. 8.1) ---
    # Permute photometric residuals against astrometric residuals to destroy true coupling
    # while preserving exact non-Gaussian tails, cadence, and scan angles.
    null_snrs = np.zeros(n_time_slides, dtype=np.float64)
    if len(unique_pairs) > 0 and n_time_slides > 0:
        # Precompute constant-gate/constant-g_class pair templates matching the observed Track A scan
        pair_h_list = []
        for pid in unique_pairs:
            pmask = pair_ids == pid
            if len(np.unique(gates[pmask])) > 1 or len(np.unique(gclasses[pmask])) > 1:
                continue
            h = pmask.astype(np.float64)
            hQh = float(h @ (Q_al @ h))
            if hQh > 1e-18:
                pair_h_list.append((pid, h, np.sqrt(hQh)))
        if pair_h_list:
            Qr_al = Q_al @ res_w1
            pair_astrom_z = np.array([abs(float(h @ Qr_al)) / d for _, h, d in pair_h_list])
            pair_indices = [np.where(pair_ids == pid)[0] for pid, _, _ in pair_h_list]
            for k in range(n_time_slides):
                perm = rng.permutation(n_ok)
                rf_perm = res_f1[perm]
                sf_perm = sig_f_eff[perm]
                max_z = 0.0
                for j, idx in enumerate(pair_indices):
                    iv = 1.0 / np.maximum(sf_perm[idx] ** 2, 1e-18)
                    f_hat = float(np.sum(iv * rf_perm[idx]) / np.sum(iv))
                    f_err = float(np.sqrt(1.0 / np.sum(iv)))
                    if f_hat / max(f_err, 1e-18) >= 3.0:
                        if pair_astrom_z[j] > max_z:
                            max_z = pair_astrom_z[j]
                null_snrs[k] = max_z

    # Guard against 1-ULP IEEE-754 rounding differences between equivalent SNR expressions
    ta_thresh = best_pos["astrom_snr"] * (1.0 - 1e-12)
    emp_p_track_a = float((1 + np.sum(null_snrs >= ta_thresh)) / (n_time_slides + 1))

    # --- M2,fixed, M2,lens, and Track B (Stage 3b) ---
    m2_fix = fit_m2_fixed_vim(res_w1, f_ratio, psi_deg, dt_yr, Q_al, include_pm_drift=False)
    m2_lens = fit_m2_microlensing(t_days, f_ratio, sf_rel_eff, res_w1, psi_deg, Q_al)
    tb_pos = evaluate_track_b_and_polarity(df, res_w1, res_f1, f0, sig_w_eff, sig_f_eff, Q_al, rho_wf=rho_wf, sign=+1.0)
    tb_neg = evaluate_track_b_and_polarity(df, res_w1, res_f1, f0, sig_w_eff, sig_f_eff, Q_al, rho_wf=rho_wf, sign=-1.0)

    # --- Time-slide / epoch-permutation empirical null for Track B (v0.2.0-trackb-veto) ---
    # Permute photometric residuals against fixed astrometry, scan angles, and revisit structure.
    emp_p_track_b = 1.0
    if tb_pos["stage_3b_eligible"] and tb_pos["track_b_snr"] > 0.0 and n_time_slides > 0:
        f_rel_b = res_f1 / max(f0, 1e-12)
        illum_b = (f_rel_b / np.maximum(sf_rel_eff, 1e-9)) >= 2.5
        eta_b = np.where(illum_b, f_rel_b / (1.0 + np.maximum(f_rel_b, 0.0)), 0.0)
        psi_rad_b = np.deg2rad(psi_deg)
        A_b = np.column_stack([np.sin(psi_rad_b), np.cos(psi_rad_b), dt_yr * np.sin(psi_rad_b), dt_yr * np.cos(psi_rad_b)])
        Qr_b = Q_al @ res_w1
        visits_b = df["visit_id"].to_numpy()
        tb_thresh = tb_pos["track_b_snr"] * (1.0 - 1e-12)
        ge_tb = 0
        for _ in range(n_time_slides):
            perm = rng.permutation(n_ok)
            eta_p = eta_b[perm]
            idx_p = np.where(eta_p > 0.0)[0]
            if len(idx_p) < 3 or len(np.unique(visits_b[idx_p])) < 3:
                continue
            H_sub = eta_p[idx_p, None] * A_b[idx_p]
            Q_sub = Q_al[np.ix_(idx_p, idx_p)]
            M_p = H_sub.T @ (Q_sub @ H_sub)
            b_p = H_sub.T @ Qr_b[idx_p]
            th_p = np.linalg.pinv(M_p + 1e-12 * np.eye(4)) @ b_p
            chi2_p = float(max(th_p @ b_p, 0.0))
            if np.sqrt(chi2_p) >= tb_thresh:
                ge_tb += 1
        emp_p_track_b = float((1 + ge_tb) / (n_time_slides + 1))

    # --- TDI Gate 12 / ungated (Gate 0) saturation-boundary veto (v0.2.1-gate12-veto) ---
    # Stars near G ~ 11.1-11.7 straddle the Gaia TDI Gate 12 / ungated boundary, mixing
    # gates {0, 10, 11, 12} within single FoV transits. Ungated (gate_mode == 0) transits
    # exhibit an 8-17x flux scatter jump and one-sided positive brightening tail (+0.8%-2.6%)
    # tightly correlated with AL centroid shifts (rho_wf ~ +0.25 to +0.78), while gated
    # transits remain quiet (< 2%). Flag and veto this regime when the brightening matches
    # the low-amplitude boundary artefact, without killing genuine >=3% brightenings or
    # events present on clean gated transits (>=2%).
    n_unique_gate_modes = int(len(u_gates))
    has_gate0_and_gate12 = bool((0 in u_gates) and (12 in u_gates))
    m_gate0 = gates == 0
    m_gated = gates != 0
    n_gate0 = int(np.sum(m_gate0))
    n_gated = int(np.sum(m_gated))
    frac_gate0 = float(n_gate0 / n_ok)
    frac_gate12 = float(np.mean(gates == 12))
    if "n_unique_gates_transit" in df.columns:
        frac_mixed_gate_transits = float(np.mean(df["n_unique_gates_transit"].to_numpy(dtype=int) > 1))
        mixed_ok = frac_mixed_gate_transits >= GATE12_MIN_MIXED_TRANSIT_FRAC
    else:
        frac_mixed_gate_transits = np.nan
        mixed_ok = True

    f_rel_pos = res_f1 / max(f0, 1e-12)
    illum_pos_mask = (f_rel_pos / np.maximum(sf_rel_eff, 1e-9)) >= 2.5
    max_frel_illum_tb = float(np.max(f_rel_pos[illum_pos_mask])) if np.any(illum_pos_mask) else 0.0
    max_frel_illum = float(max(max_frel_illum_tb, best_pos["f_ev"]))
    max_frel_gated = float(np.max(f_rel_pos[m_gated])) if n_gated > 0 else 0.0
    frac_illum_gate0 = float(np.mean(m_gate0[illum_pos_mask])) if np.any(illum_pos_mask) else 0.0

    std_f_g0 = float(np.std(f_rel_pos[m_gate0])) if n_gate0 >= 4 else 0.0
    std_f_gated = float(np.std(f_rel_pos[m_gated])) if n_gated >= 4 else np.nan
    gate0_flux_rms_ratio = float(std_f_g0 / max(std_f_gated, 1e-6)) if (n_gate0 >= 4 and n_gated >= 4) else 0.0
    std_w_g0 = float(np.std(res_w1[m_gate0])) if n_gate0 >= 4 else 0.0
    std_w_gated = float(np.std(res_w1[m_gated])) if n_gated >= 4 else np.nan
    gate0_al_rms_ratio = float(std_w_g0 / max(std_w_gated, 1e-6)) if (n_gate0 >= 4 and n_gated >= 4) else 0.0
    rho_wf_gate0 = (
        float(np.corrcoef(res_w1[m_gate0], f_rel_pos[m_gate0])[0, 1])
        if (n_gate0 >= 5 and np.std(res_w1[m_gate0]) > 0 and np.std(f_rel_pos[m_gate0]) > 0)
        else 0.0
    )

    gate12_boundary_regime = bool(
        has_gate0_and_gate12 and (n_unique_gate_modes >= GATE12_MIN_UNIQUE_GATES) and mixed_ok
    )
    gate12_artefact_flag = bool(
        gate12_boundary_regime
        and (max_frel_illum < GATE12_MAX_ILLUM_FREL)
        and (max_frel_gated < GATE12_MAX_GATED_FREL)
    )
    gate12_veto_pass = not gate12_artefact_flag

    # Dimming-mirror & Gate 12 veto flags (v0.2.0 + v0.2.1-gate12-veto)
    track_a_mirror_veto_pass = bool(best_neg["astrom_snr"] < 5.0)
    track_b_mirror_veto_pass = bool((tb_neg["track_b_snr"] < 5.0) and (best_neg["astrom_snr"] < 5.0))
    track_b_coupled_pass_p05 = bool((tb_pos["track_b_snr"] >= 5.0) and (emp_p_track_b < 0.05))
    track_a_veto_pass_p01 = bool(
        (best_pos["astrom_snr"] >= 5.0)
        and (emp_p_track_a < 0.01)
        and track_a_mirror_veto_pass
        and gate12_veto_pass
    )
    track_b_veto_pass_p01 = bool(
        (tb_pos["track_b_snr"] >= 5.0)
        and (emp_p_track_b < 0.01)
        and track_b_mirror_veto_pass
        and gate12_veto_pass
    )

    # Physical closure bounds for best Track A event
    phys = physical_closure_bounds(distance_pc, best_pos["f_ev"], best_pos["delta_al_mas"])

    # Empirical residual diagnostics for this star
    w_rms_m0 = float(np.std(res_w0))
    w_rms_m1 = float(np.std(res_w1))
    g_rel_rms = float(np.std(res_f1) / max(f0, 1e-12))
    rho_wf_star = float(np.corrcoef(res_w1, res_f1)[0, 1]) if (np.std(res_w1) > 0 and np.std(res_f1) > 0) else 0.0

    # Intra-pair (Delta t = 106.5 min) residual correlation
    pair_w1, pair_w2 = [], []
    for pid in unique_pairs:
        idx = np.where(pair_ids == pid)[0]
        if len(idx) >= 2:
            pair_w1.append(res_w1[idx[0]])
            pair_w2.append(res_w1[idx[1]])
    intra_pair_corr = (
        float(np.corrcoef(pair_w1, pair_w2)[0, 1])
        if (len(pair_w1) >= 5 and np.std(pair_w1) > 0 and np.std(pair_w2) > 0)
        else np.nan
    )

    out = {
        **base,
        "plx_fit_mas": float(th0[2]),
        "pmra_fit_masyr": float(th0[3]),
        "pmdec_fit_masyr": float(th0[4]),
        "al_rms_m0_mas": w_rms_m0,
        "al_rms_m1_mas": w_rms_m1,
        "al_err_scale": al_scale,
        "g_rel_rms": g_rel_rms,
        "g_mmag_rms": float(1085.7 * g_rel_rms),
        "rho_wf_star": rho_wf_star,
        "intra_pair_corr": intra_pair_corr,
        "harmonic_delta_chi2": harmonic_delta_chi2,
        "harm_amp3_mas": harm_amp3,
        "harm_amp5_mas": harm_amp5,
        # TDI Gate 12 / Gate 0 saturation-boundary diagnostics & veto (v0.2.1-gate12-veto)
        "n_unique_gate_modes": n_unique_gate_modes,
        "has_gate0_and_gate12": has_gate0_and_gate12,
        "frac_gate0": frac_gate0,
        "frac_gate12": frac_gate12,
        "frac_mixed_gate_transits": frac_mixed_gate_transits,
        "gate0_flux_rms_ratio": gate0_flux_rms_ratio,
        "gate0_al_rms_ratio": gate0_al_rms_ratio,
        "rho_wf_gate0": rho_wf_gate0,
        "max_frel_illum": max_frel_illum,
        "max_frel_gated": max_frel_gated,
        "frac_illum_gate0": frac_illum_gate0,
        "gate12_boundary_regime": gate12_boundary_regime,
        "gate12_artefact_flag": gate12_artefact_flag,
        "gate12_veto_pass": gate12_veto_pass,
        # Track A (Stage 3a) positive vs dimming mirror
        "track_a_f_ev": best_pos["f_ev"],
        "track_a_phot_snr": best_pos["phot_snr"],
        "track_a_delta_al_mas": best_pos["delta_al_mas"],
        "track_a_astrom_snr": best_pos["astrom_snr"],
        "track_a_r_al_mas": best_pos["r_al_mas"],
        "track_a_emp_p": emp_p_track_a,
        "track_a_mirror_veto_pass": track_a_mirror_veto_pass,
        "track_a_veto_pass_p01": track_a_veto_pass_p01,
        "mirror_dim_astrom_snr": best_neg["astrom_snr"],
        "mirror_dim_phot_snr": best_neg["phot_snr"],
        # Competing models & Track B (with v0.2.0 empirical null + mirror veto + v0.2.1 Gate 12 veto)
        **m2_fix,
        **m2_lens,
        **tb_pos,
        "track_b_emp_p": emp_p_track_b,
        "mirror_track_b_snr": tb_neg["track_b_snr"],
        "track_b_mirror_veto_pass": track_b_mirror_veto_pass,
        "track_b_coupled_pass_p05": track_b_coupled_pass_p05,
        "track_b_veto_pass_p01": track_b_veto_pass_p01,
        # Physical closure
        **phys,
    }
    return out


def benjamini_hochberg_fdr(p_values: np.ndarray, q: float = 0.01) -> Tuple[np.ndarray, np.ndarray]:
    """Benjamini-Hochberg FDR control on empirical null p-values (Section 8.1)."""
    p = np.asarray(p_values, dtype=np.float64)
    n = len(p)
    if n == 0:
        return np.array([], dtype=bool), np.array([], dtype=np.float64)
    order = np.argsort(p)
    ranked_p = p[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    # Adjusted q-values (step-up)
    q_vals = np.minimum.accumulate((ranked_p * n / ranks)[::-1])[::-1]
    q_vals = np.clip(q_vals, 0.0, 1.0)
    adj_q = np.empty(n, dtype=np.float64)
    adj_q[order] = q_vals
    passed = adj_q < q
    return passed, adj_q
