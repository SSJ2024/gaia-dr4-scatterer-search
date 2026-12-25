"""Non-Keplerian Astrometric Acceleration / Kink / Jump Anomaly Search for Gaia DR4.

For every hygiene-passing star (n_epochs >= 24) in unpacked Gaia DR4 batches:
  1. Fit baseline 5-parameter straight-line + parallax model (M_5p) and nuisance-whitened
     model (M_0 = 5p + 2psi..6psi scan-angle harmonics + TDI gate / g_class offsets).
  2. Fit smooth polynomial alternatives:
       - M_acc7: constant 2D acceleration (2 DOF)
       - M_jerk9: constant 2D acceleration + jerk (4 DOF)
  3. Fit sharp non-Keplerian impulse alternatives across interior breakpoints t_b:
       - M_kink: continuous position, instantaneous 2D velocity kink Delta_v * max(0, t - t_b)
       - M_jump: instantaneous 2D position step Delta_r * H(t - t_b)
  4. On every star with nonlinear departure (dchi2 >= 20 vs M_0), fit a full 12-param
     Keplerian two-body orbit (circular periodogram up to 2.5 * baseline + Halley eccentric
     refinement up to e=0.92), then test:
       - Model preference: BIC(Kepler) vs BIC(Kink / Jump / Acc7)
       - Post-Keplerian residual: fit Kink and Jump ON TOP OF the best Keplerian residual
         (to catch triples, abrupt changes, or periastron/model-mismatch residuals).
  5. Compute instrumental & astrophysical artefact diagnostics:
       - Gate 12 / Gate 0 saturation-boundary regime & artefact flags (matching v0.2.1)
       - Breakpoint-aligned TDI gate / g_class fraction jump (instrumental step veto)
       - Breakpoint-aligned G-band photometric jump / flare / RMS jump (VIM/variable veto)
       - Leave-one-visit-out (LOOV) robustness & max single-visit chi2 fraction
       - Scan-angle diversity across breakpoint (pre/post psi span)
       - Time-slide empirical p-value (permuting epoch residuals vs (t, psi)) for top candidates
  6. Run a synthetic injection-recovery & false-positive calibration suite on real Gaia DR4
     quiet-star cadences & residuals (quiet null, Keplerian binary, smooth accel, gate step,
     single-visit glitch, velocity kink, position jump).

IMPORTANT: Candidate language only. Unexplained anomalies are NOT claims of technology.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.config import (
    GATE12_MAX_GATED_FREL,
    GATE12_MAX_ILLUM_FREL,
    GATE12_MIN_MIXED_TRANSIT_FRAC,
    GATE12_MIN_UNIQUE_GATES,
)
from pipeline.models import (
    benjamini_hochberg_fdr,
    quiet_star_noise_floor,
    robust_baseline_flux,
    wls_fit,
)
from technosig_pipelines.astrometric_orbit.fitter import (
    _circular_periodogram_fast,
    _eval_eccentric_orbit,
    _is_scan_harmonic_period,
    _thiele_innes_to_campbell,
)

# Conversion: 1 mas/yr at 1 pc = 4.74047 km/s
KMS_PER_MASYR_PC = 4.74047


def _build_5p(dt_yr: np.ndarray, psi_rad: np.ndarray, pi_al: np.ndarray) -> np.ndarray:
    s = np.sin(psi_rad)
    c = np.cos(psi_rad)
    return np.column_stack([s, c, pi_al, dt_yr * s, dt_yr * c])


def _build_nuisance_matrix(
    dt_yr: np.ndarray,
    psi_rad: np.ndarray,
    pi_al: np.ndarray,
    gates: np.ndarray,
    gclasses: np.ndarray,
    n_ep: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return (X_nuis, X_gate) with 5p + 2psi..6psi scan-angle harmonics + gate/g_class dummies."""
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
    if n_ep >= 30:
        cols.extend([np.cos(6.0 * psi_rad), np.sin(6.0 * psi_rad)])

    gate_dummies = []
    u_gates = np.unique(gates)
    if len(u_gates) > 1:
        ref_gate = u_gates[int(np.argmax([np.sum(gates == g) for g in u_gates]))]
        for g in u_gates:
            if g != ref_gate and np.sum(gates == g) >= 2:
                gate_dummies.append((gates == g).astype(np.float64))
    u_gc = np.unique(gclasses)
    if len(u_gc) > 1:
        ref_gc = u_gc[int(np.argmax([np.sum(gclasses == gc) for gc in u_gc]))]
        for gc in u_gc:
            if gc != ref_gc and np.sum(gclasses == gc) >= 2:
                gate_dummies.append((gclasses == gc).astype(np.float64))

    if gate_dummies:
        X_gate = np.column_stack(gate_dummies)
        cols.extend(gate_dummies)
    else:
        X_gate = np.empty((n_ep, 0), dtype=np.float64)

    return np.column_stack(cols), X_gate


def _orthonormal_basis(X_w: np.ndarray) -> Tuple[np.ndarray, int]:
    """Rank-safe orthonormal basis via SVD (handles rare collinear gate/g_class columns)."""
    U, S, _ = np.linalg.svd(X_w, full_matrices=False)
    if len(S) == 0:
        return np.empty((X_w.shape[0], 0), dtype=np.float64), 0
    keep = S > (1e-10 * S[0])
    U_k = U[:, keep]
    return U_k, int(U_k.shape[1])


def _proj_2col_dchi2(H_w: np.ndarray, U0: np.ndarray, r_w: np.ndarray) -> Tuple[float, np.ndarray]:
    """Project out U0 from 2-column matrix H_w and solve for (dchi2, theta_2)."""
    Hp = H_w - U0 @ (U0.T @ H_w)
    m00 = float(np.dot(Hp[:, 0], Hp[:, 0])) + 1e-12
    m01 = float(np.dot(Hp[:, 0], Hp[:, 1]))
    m11 = float(np.dot(Hp[:, 1], Hp[:, 1])) + 1e-12
    det = m00 * m11 - m01 * m01
    if det <= 1e-22:
        return 0.0, np.zeros(2, dtype=np.float64)
    b0 = float(np.dot(Hp[:, 0], r_w))
    b1 = float(np.dot(Hp[:, 1], r_w))
    th0 = (m11 * b0 - m01 * b1) / det
    th1 = (-m01 * b0 + m00 * b1) / det
    dc = max(0.0, th0 * b0 + th1 * b1)
    return float(dc), np.array([th0, th1], dtype=np.float64)


def _proj_kcol_dchi2(H_w: np.ndarray, U0: np.ndarray, r_w: np.ndarray) -> Tuple[float, np.ndarray]:
    Hp = H_w - U0 @ (U0.T @ H_w)
    M = Hp.T @ Hp + 1e-12 * np.eye(Hp.shape[1])
    rhs = Hp.T @ r_w
    try:
        th = np.linalg.solve(M, rhs)
    except np.linalg.LinAlgError:
        th = np.linalg.pinv(M) @ rhs
    return float(max(0.0, th @ rhs)), th


def _scan_breakpoints(
    t: np.ndarray,
    dt_yr: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    sqrt_w: np.ndarray,
    U0: np.ndarray,
    r_w: np.ndarray,
    mode: str,
    n_grid: int = 21,
    min_side: int = 8,
    min_frac: float = 0.12,
    visit_ids: np.ndarray | None = None,
) -> Tuple[float, float, np.ndarray, np.ndarray]:
    """Scan interior breakpoints for kink ('kink') or step jump ('jump').

    Returns (best_dchi2, best_t_break, best_theta_2, best_resid_w_after).
    """
    n = len(t)
    t_min, t_max = float(t[0]), float(t[-1])
    span = t_max - t_min
    if span <= 30.0 or n < 2 * min_side + 2:
        return 0.0, float(0.5 * (t_min + t_max)), np.zeros(2), r_w.copy()

    lo = max(t[min_side - 1], t_min + min_frac * span)
    hi = min(t[n - min_side], t_max - min_frac * span)
    if hi <= lo:
        return 0.0, float(0.5 * (t_min + t_max)), np.zeros(2), r_w.copy()

    t_grid = np.linspace(lo, hi, n_grid)
    # Require distinct counts on both sides and avoid placing breakpoint inside a single visit
    if visit_ids is not None:
        # Snap to midpoint of inter-visit gaps nearest grid points when possible
        v_breaks = np.where(visit_ids[1:] != visit_ids[:-1])[0]
        if len(v_breaks) >= 3:
            mids = 0.5 * (t[v_breaks] + t[v_breaks + 1])
            mids = mids[(mids >= lo) & (mids <= hi)]
            if len(mids) > 0:
                if len(mids) <= n_grid + 8:
                    t_grid = mids
                else:
                    idx = np.unique(np.linspace(0, len(mids) - 1, n_grid).astype(int))
                    t_grid = mids[idx]

    best_dc = -1.0
    best_tb = float(t_grid[0])
    best_th = np.zeros(2)
    ws_s = sqrt_w * s_psi
    ws_c = sqrt_w * c_psi

    for tb in t_grid:
        if mode == "kink":
            dt_pos = np.maximum(0.0, t - tb) / 365.25
            if np.sum(dt_pos > 0) < min_side or np.sum(dt_pos == 0) < min_side:
                continue
            H_w = np.column_stack([dt_pos * ws_s, dt_pos * ws_c])
        else:
            step = (t >= tb).astype(np.float64)
            n_post = int(np.sum(step > 0))
            if n_post < min_side or (n - n_post) < min_side:
                continue
            H_w = np.column_stack([step * ws_s, step * ws_c])
        dc, th = _proj_2col_dchi2(H_w, U0, r_w)
        if dc > best_dc:
            best_dc = dc
            best_tb = float(tb)
            best_th = th

    if best_dc <= 0.0:
        return 0.0, best_tb, np.zeros(2), r_w.copy()

    if mode == "kink":
        dt_pos = np.maximum(0.0, t - best_tb) / 365.25
        H_best = np.column_stack([dt_pos * ws_s, dt_pos * ws_c])
    else:
        step = (t >= best_tb).astype(np.float64)
        H_best = np.column_stack([step * ws_s, step * ws_c])
    Hp = H_best - U0 @ (U0.T @ H_best)
    r_after = r_w - Hp @ best_th
    return float(best_dc), best_tb, best_th, r_after


def _fit_kepler_orbit_on_resids(
    t: np.ndarray,
    sqrt_w: np.ndarray,
    r0_w: np.ndarray,
    U0: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    n_periods: int = 160,
    max_p_factor: float = 2.5,
    refine_thresh: float = 16.0,
) -> Dict[str, float | np.ndarray]:
    """Fit 12-param Keplerian orbit (projecting out U0) and return best dchi2 & residual vector."""
    baseline = max(30.0, float(np.max(t) - np.min(t)))
    max_p = max(60.0, max_p_factor * baseline)
    periods = np.exp(np.linspace(np.log(10.0), np.log(max_p), n_periods))

    dc_grid, th_grid = _circular_periodogram_fast(t, sqrt_w, r0_w, U0, s_psi, c_psi, periods)
    best_i = int(np.nanargmax(dc_grid))
    best_p = float(periods[best_i])
    best_e = 0.0
    best_t0 = 0.0
    best_dc = float(max(0.0, dc_grid[best_i]))
    best_th = th_grid[best_i].copy()

    if best_dc >= refine_thresh:
        order = np.argsort(dc_grid)[::-1]
        seeds: List[float] = []
        for idx in order:
            pc = float(periods[idx])
            if all(abs(np.log(pc / p0)) > 0.14 for p0 in seeds):
                seeds.append(pc)
            if len(seeds) >= 4:
                break

        for p_seed in seeds:
            for e_seed in (0.15, 0.55):
                t0_grid = np.linspace(0.0, p_seed, 8, endpoint=False)
                t0_best = 0.0
                dc_b = -1.0
                for t0c in t0_grid:
                    dc_c, _ = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_seed, e_seed, float(t0c))
                    if dc_c > dc_b:
                        dc_b = dc_c
                        t0_best = float(t0c)

                def _neg_dc(params: np.ndarray) -> float:
                    p_val = float(np.exp(params[0]))
                    e_val = float(params[1])
                    t0_val = float(params[2])
                    if p_val < 5.0 or p_val > max_p or e_val < 0.0 or e_val > 0.92:
                        return 1e12
                    dc_v, _ = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_val, e_val, t0_val)
                    return -dc_v

                opt = optimize.minimize(
                    _neg_dc,
                    x0=np.array([np.log(p_seed), e_seed, t0_best]),
                    method="Nelder-Mead",
                    options={"maxiter": 100, "xatol": 1e-3, "fatol": 1e-2},
                )
                p_opt = float(np.exp(opt.x[0]))
                e_opt = float(np.clip(opt.x[1], 0.0, 0.92))
                t0_opt = float(opt.x[2])
                dc_opt, th_opt = _eval_eccentric_orbit(t, sqrt_w, r0_w, U0, s_psi, c_psi, p_opt, e_opt, t0_opt)
                if dc_opt > best_dc:
                    best_dc = float(dc_opt)
                    best_p = p_opt
                    best_e = e_opt
                    best_t0 = t0_opt
                    best_th = th_opt.copy()

    # Construct best Keplerian residual vector r_kep_w and orthonormal basis of Keplerian subspace
    from technosig_pipelines.astrometric_orbit.fitter import _solve_kepler_halley
    if best_e < 1e-6:
        ph = 2.0 * np.pi * t / best_p
        X_orb, Y_orb = np.cos(ph), np.sin(ph)
    else:
        ma = 2.0 * np.pi * (t - best_t0) / best_p
        ea = _solve_kepler_halley(ma, best_e)
        X_orb = np.cos(ea) - best_e
        Y_orb = np.sqrt(max(0.0, 1.0 - best_e * best_e)) * np.sin(ea)

    H = np.column_stack([X_orb * c_psi, X_orb * s_psi, Y_orb * c_psi, Y_orb * s_psi]) * sqrt_w[:, None]
    Hp = H - U0 @ (U0.T @ H)
    r_kep_w = r0_w - Hp @ best_th
    a0_mas, inc_deg = _thiele_innes_to_campbell(float(best_th[0]), float(best_th[1]), float(best_th[2]), float(best_th[3]))
    return {
        "dchi2_kep": float(best_dc),
        "kep_period_d": float(best_p),
        "kep_ecc": float(best_e),
        "kep_a0_mas": float(a0_mas),
        "kep_inc_deg": float(inc_deg),
        "kep_scan_period_veto": bool(_is_scan_harmonic_period(best_p)),
        "r_kep_w": r_kep_w,
        "Hp_kep": Hp,
    }


def _gate12_metrics(
    df: pd.DataFrame,
    res_w1: np.ndarray,
    res_f1: np.ndarray,
    f0: float,
    sf_rel_eff: np.ndarray,
    gates: np.ndarray,
) -> Dict[str, object]:
    n_ok = len(df)
    u_gates = np.unique(gates)
    n_unique_gate_modes = int(len(u_gates))
    has_gate0_and_gate12 = bool((0 in u_gates) and (12 in u_gates))
    m_gate0 = gates == 0
    m_gated = gates != 0
    n_gated = int(np.sum(m_gated))
    if "n_unique_gates_transit" in df.columns:
        frac_mixed_gate_transits = float(np.mean(df["n_unique_gates_transit"].to_numpy(dtype=int) > 1))
        mixed_ok = frac_mixed_gate_transits >= GATE12_MIN_MIXED_TRANSIT_FRAC
    else:
        frac_mixed_gate_transits = np.nan
        mixed_ok = True
    f_rel_pos = res_f1 / max(f0, 1e-12)
    illum_pos_mask = (f_rel_pos / np.maximum(sf_rel_eff, 1e-9)) >= 2.5
    max_frel_illum = float(np.max(f_rel_pos[illum_pos_mask])) if np.any(illum_pos_mask) else 0.0
    max_frel_gated = float(np.max(f_rel_pos[m_gated])) if n_gated > 0 else 0.0
    gate12_boundary_regime = bool(
        has_gate0_and_gate12 and (n_unique_gate_modes >= GATE12_MIN_UNIQUE_GATES) and mixed_ok
    )
    gate12_artefact_flag = bool(
        gate12_boundary_regime
        and (max_frel_illum < GATE12_MAX_ILLUM_FREL)
        and (max_frel_gated < GATE12_MAX_GATED_FREL)
    )
    return {
        "n_unique_gate_modes": n_unique_gate_modes,
        "has_gate0_and_gate12": has_gate0_and_gate12,
        "frac_mixed_gate_transits": frac_mixed_gate_transits,
        "gate12_boundary_regime": gate12_boundary_regime,
        "gate12_artefact_flag": gate12_artefact_flag,
    }


def _break_diagnostics(
    t: np.ndarray,
    tb: float,
    gates: np.ndarray,
    gclasses: np.ndarray,
    psi_deg: np.ndarray,
    res_f1: np.ndarray,
    sf_eff: np.ndarray,
    f0: float,
) -> Dict[str, float]:
    """Check whether TDI gate, window class, photometry, or scan angle shifts sharply at breakpoint tb."""
    pre = t < tb
    post = t >= tb
    if np.sum(pre) < 4 or np.sum(post) < 4:
        return {
            "gate_shift_max": 0.0,
            "gclass_shift_max": 0.0,
            "phot_jump_sigma": 0.0,
            "phot_rms_ratio": 1.0,
            "psi_span_pre_deg": 0.0,
            "psi_span_post_deg": 0.0,
        }
    gate_shift_max = 0.0
    for g in np.unique(gates):
        diff = abs(float(np.mean(gates[post] == g)) - float(np.mean(gates[pre] == g)))
        if diff > gate_shift_max:
            gate_shift_max = diff
    gclass_shift_max = 0.0
    for gc in np.unique(gclasses):
        diff = abs(float(np.mean(gclasses[post] == gc)) - float(np.mean(gclasses[pre] == gc)))
        if diff > gclass_shift_max:
            gclass_shift_max = diff

    # Photometric mean shift across breakpoint & RMS jump
    iv = 1.0 / np.maximum(sf_eff ** 2, 1e-18)
    m_pre = float(np.sum(iv[pre] * res_f1[pre]) / np.sum(iv[pre]))
    e_pre = float(np.sqrt(1.0 / np.sum(iv[pre])))
    m_post = float(np.sum(iv[post] * res_f1[post]) / np.sum(iv[post]))
    e_post = float(np.sqrt(1.0 / np.sum(iv[post])))
    phot_jump_sigma = abs(m_post - m_pre) / max(np.hypot(e_pre, e_post), 1e-12)
    rms_pre = float(np.std(res_f1[pre]))
    rms_post = float(np.std(res_f1[post]))
    phot_rms_ratio = float(max(rms_post, rms_pre) / max(min(rms_post, rms_pre), 1e-9 * max(f0, 1.0)))

    # Mod-180 scan-angle diversity on each side
    def _psi180_span(ang: np.ndarray) -> float:
        a = np.sort(np.mod(ang, 180.0))
        if len(a) < 2:
            return 0.0
        gaps = np.diff(np.concatenate([a, [a[0] + 180.0]]))
        return float(180.0 - np.max(gaps))

    return {
        "gate_shift_max": round(gate_shift_max, 4),
        "gclass_shift_max": round(gclass_shift_max, 4),
        "phot_jump_sigma": round(phot_jump_sigma, 3),
        "phot_rms_ratio": round(phot_rms_ratio, 3),
        "psi_span_pre_deg": round(_psi180_span(psi_deg[pre]), 1),
        "psi_span_post_deg": round(_psi180_span(psi_deg[post]), 1),
    }


def _leave_one_visit_out(
    t: np.ndarray,
    dt_yr: np.ndarray,
    w_al: np.ndarray,
    sig_eff: np.ndarray,
    psi_rad: np.ndarray,
    pi_al: np.ndarray,
    gates: np.ndarray,
    gclasses: np.ndarray,
    visit_ids: np.ndarray,
    r0_w: np.ndarray,
    tb: float,
    mode: str,
) -> Tuple[float, float, float]:
    """Return (max_visit_chi2_frac, loov_dchi2, loov_snr) after dropping the top-residual visit."""
    chi2_i = r0_w ** 2
    tot_chi2 = float(np.sum(chi2_i))
    if tot_chi2 <= 1e-12:
        return 0.0, 0.0, 0.0

    # Find visit contributing largest chi2
    uv = np.unique(visit_ids)
    if len(uv) < 5:
        return 1.0, 0.0, 0.0
    v_chi2 = np.array([float(np.sum(chi2_i[visit_ids == v])) for v in uv])
    worst_i = int(np.argmax(v_chi2))
    max_v_frac = float(v_chi2[worst_i] / tot_chi2)
    worst_v = uv[worst_i]

    keep = visit_ids != worst_v
    if int(np.sum(keep)) < 20:
        return max_v_frac, 0.0, 0.0

    t_k, dt_k, w_k, s_k = t[keep], dt_yr[keep], w_al[keep], sig_eff[keep]
    psi_k, pal_k, g_k, gc_k = psi_rad[keep], pi_al[keep], gates[keep], gclasses[keep]
    sw_k = 1.0 / s_k
    X_n, _ = _build_nuisance_matrix(dt_k, psi_k, pal_k, g_k, gc_k, len(t_k))
    U_k, rank_k = _orthonormal_basis(X_n * sw_k[:, None])
    r_k = w_k * sw_k - U_k @ (U_k.T @ (w_k * sw_k))
    if mode == "kink":
        dt_pos = np.maximum(0.0, t_k - tb) / 365.25
        H_k = np.column_stack([dt_pos * sw_k * np.sin(psi_k), dt_pos * sw_k * np.cos(psi_k)])
    else:
        step = (t_k >= tb).astype(np.float64)
        H_k = np.column_stack([step * sw_k * np.sin(psi_k), step * sw_k * np.cos(psi_k)])
    dc_k, _ = _proj_2col_dchi2(H_k, U_k, r_k)
    chi2_after = max(1e-9, float(np.sum(r_k ** 2)) - dc_k)
    dof_after = max(1, len(t_k) - rank_k - 2)
    f_k = (dc_k / 2.0) / max(chi2_after / dof_after, 1e-12)
    p_k = max(float(stats.f.sf(max(0.0, f_k), 2, dof_after)), 1e-300)
    snr_k = float(stats.norm.isf(p_k)) if p_k < 0.5 else 0.0
    return max_v_frac, float(dc_k), float(snr_k)


def analyze_star_acceleration(
    df_star: pd.DataFrame,
    distance_pc: float = np.nan,
    min_epochs: int = 24,
    kep_trigger_dchi2: float = 20.0,
    n_time_slides: int = 100,
    seed: int = 20261225,
) -> Dict[str, object]:
    """Run full straight+parallax, accel, jerk, kink, jump, Keplerian, and artefact analysis on one star."""
    df = df_star[df_star["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
    n_ep = len(df)
    sid = int(df_star["source_id"].iloc[0])
    if n_ep < min_epochs:
        return {"source_id": sid, "status": "insufficient_epochs", "n_epochs": n_ep}

    t = df["t_days"].to_numpy(dtype=np.float64)
    dt_yr = df["dt_yr"].to_numpy(dtype=np.float64)
    w_al = df["w_al_mas"].to_numpy(dtype=np.float64)
    sig_w = df["sigma_al_formal_mas"].to_numpy(dtype=np.float64)
    psi_deg = df["psi_deg"].to_numpy(dtype=np.float64)
    pal = df["parallax_factor_al"].to_numpy(dtype=np.float64)
    gates = df["gate_mode"].to_numpy(dtype=int)
    gclasses = df["g_class"].to_numpy(dtype=int)
    visit_ids = df["visit_id"].to_numpy() if "visit_id" in df.columns else np.arange(n_ep)
    g_flux = df["g_flux"].to_numpy(dtype=np.float64)
    sig_f = df["g_flux_error"].to_numpy(dtype=np.float64)
    g_med = float(np.nanmedian(df["g_mag"].to_numpy(dtype=np.float64))) if "g_mag" in df.columns else np.nan

    finite = (
        np.isfinite(t) & np.isfinite(dt_yr) & np.isfinite(w_al)
        & np.isfinite(sig_w) & (sig_w > 0) & np.isfinite(psi_deg) & np.isfinite(pal)
    )
    if int(np.sum(finite)) < min_epochs:
        return {"source_id": sid, "status": "insufficient_epochs", "n_epochs": int(np.sum(finite))}
    if not np.all(finite):
        df = df.loc[finite].reset_index(drop=True)
        t, dt_yr, w_al, sig_w = t[finite], dt_yr[finite], w_al[finite], sig_w[finite]
        psi_deg, pal, gates, gclasses = psi_deg[finite], pal[finite], gates[finite], gclasses[finite]
        visit_ids, g_flux, sig_f = visit_ids[finite], g_flux[finite], sig_f[finite]
        n_ep = len(t)

    psi_rad = np.deg2rad(psi_deg)
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    sigma_al_floor, sigma_g_floor_mmag = quiet_star_noise_floor(g_med)
    sig_eff = np.maximum(sig_w, sigma_al_floor)
    sqrt_w = 1.0 / sig_eff
    y_w = w_al * sqrt_w

    # 1. Pure 5-param straight+parallax fit
    X5 = _build_5p(dt_yr, psi_rad, pal)
    U5, rank5 = _orthonormal_basis(X5 * sqrt_w[:, None])
    r5_w = y_w - U5 @ (U5.T @ y_w)
    chi2_5p = float(np.sum(r5_w ** 2))
    dof_5p = max(1, n_ep - rank5)
    chi2_5p_red = chi2_5p / dof_5p
    rms_5p_mas = float(np.std(r5_w * sig_eff))

    # 2. Full nuisance-whitened baseline M_0 (5p + 2psi..6psi + gate/g_class)
    X_nuis, X_gate = _build_nuisance_matrix(dt_yr, psi_rad, pal, gates, gclasses, n_ep)
    U0, rank0 = _orthonormal_basis(X_nuis * sqrt_w[:, None])
    r0_w = y_w - U0 @ (U0.T @ y_w)
    res_w1 = r0_w * sig_eff
    chi2_0 = float(np.sum(r0_w ** 2))
    dof_0 = max(1, n_ep - rank0)
    chi2_0_red = chi2_0 / dof_0
    rms_m0_mas = float(np.std(res_w1))
    dchi2_nuis = max(0.0, chi2_5p - chi2_0)

    # Photometric baseline residual (for Gate 12 & VIM/flare cross-checks)
    _, res_f1, _, f0 = robust_baseline_flux(g_flux, sig_f, psi_deg)
    if X_gate.shape[1] > 0:
        _, res_fg, _, _ = wls_fit(np.column_stack([np.ones(n_ep), X_gate]), res_f1, sig_f)
        res_f1 = res_fg
    sig_f_floor = max(f0, 1e-12) * (sigma_g_floor_mmag / 1085.736)
    sig_f_eff = np.maximum(sig_f, sig_f_floor)
    sf_rel_eff = sig_f_eff / max(f0, 1e-12)
    g12 = _gate12_metrics(df, res_w1, res_f1, f0, sf_rel_eff, gates)

    # 3. Smooth polynomial models: M_acc7 (2 DOF) and M_jerk9 (4 DOF)
    H_acc = np.column_stack([0.5 * (dt_yr ** 2) * sqrt_w * s_psi, 0.5 * (dt_yr ** 2) * sqrt_w * c_psi])
    dchi2_acc7, th_acc = _proj_2col_dchi2(H_acc, U0, r0_w)
    a_mag_masyr2 = float(np.hypot(th_acc[0], th_acc[1]))
    dof_acc = max(1, n_ep - rank0 - 2)
    chi2_acc_red = max(1e-9, chi2_0 - dchi2_acc7) / dof_acc
    f_acc = (dchi2_acc7 / 2.0) / max(chi2_acc_red, 1e-12)
    p_acc = max(float(stats.f.sf(max(0.0, f_acc), 2, dof_acc)), 1e-300)
    snr_acc = float(stats.norm.isf(p_acc)) if p_acc < 0.5 else 0.0

    H_jerk = np.column_stack([
        H_acc,
        (dt_yr ** 3 / 6.0) * sqrt_w * s_psi,
        (dt_yr ** 3 / 6.0) * sqrt_w * c_psi,
    ])
    dchi2_jerk9, _ = _proj_kcol_dchi2(H_jerk, U0, r0_w)
    dof_jerk = max(1, n_ep - rank0 - 4)
    chi2_jerk_red = max(1e-9, chi2_0 - dchi2_jerk9) / dof_jerk
    f_jerk = (dchi2_jerk9 / 4.0) / max(chi2_jerk_red, 1e-12)
    p_jerk = max(float(stats.f.sf(max(0.0, f_jerk), 4, dof_jerk)), 1e-300)
    snr_jerk = float(stats.norm.isf(p_jerk)) if p_jerk < 0.5 else 0.0

    # 4. Non-Keplerian sharp breakpoint models: Kink & Step Jump
    dchi2_kink, tb_kink, th_kink, _ = _scan_breakpoints(
        t, dt_yr, s_psi, c_psi, sqrt_w, U0, r0_w, mode="kink", visit_ids=visit_ids
    )
    dv_masyr = float(np.hypot(th_kink[0], th_kink[1]))
    dof_k = max(1, n_ep - rank0 - 3)
    chi2_kink_red = max(1e-9, chi2_0 - dchi2_kink) / dof_k
    f_kink = (dchi2_kink / 3.0) / max(chi2_kink_red, 1e-12)
    p_kink = max(float(stats.f.sf(max(0.0, f_kink), 3, dof_k)), 1e-300)
    snr_kink = float(stats.norm.isf(p_kink)) if p_kink < 0.5 else 0.0

    dchi2_jump, tb_jump, th_jump, _ = _scan_breakpoints(
        t, dt_yr, s_psi, c_psi, sqrt_w, U0, r0_w, mode="jump", visit_ids=visit_ids
    )
    dr_mas = float(np.hypot(th_jump[0], th_jump[1]))
    chi2_jump_red = max(1e-9, chi2_0 - dchi2_jump) / dof_k
    f_jump = (dchi2_jump / 3.0) / max(chi2_jump_red, 1e-12)
    p_jump = max(float(stats.f.sf(max(0.0, f_jump), 3, dof_k)), 1e-300)
    snr_jump = float(stats.norm.isf(p_jump)) if p_jump < 0.5 else 0.0

    # Physical amplitude conversions
    d_ok = np.isfinite(distance_pc) and distance_pc > 0
    a_kmsyr = float(KMS_PER_MASYR_PC * a_mag_masyr2 * distance_pc / 1000.0) if d_ok else np.nan
    dv_kms = float(KMS_PER_MASYR_PC * dv_masyr * distance_pc / 1000.0) if d_ok else np.nan
    dr_au = float(dr_mas * distance_pc / 1000.0) if d_ok else np.nan

    # Base record
    ln_n = float(np.log(max(n_ep, 2)))
    # BIC advantage vs smooth accel (positive = sharp kink/jump preferred over smooth quadratic accel)
    # Note: acc7=2 DOF, kink/jump=3 DOF (2 vector + 1 breakpoint)
    dbic_kink_vs_acc = float(dchi2_kink - dchi2_acc7 - 1.0 * ln_n)
    dbic_jump_vs_acc = float(dchi2_jump - dchi2_acc7 - 1.0 * ln_n)
    dbic_kink_vs_jerk = float(dchi2_kink - dchi2_jerk9 + 1.0 * ln_n)
    dbic_jump_vs_jerk = float(dchi2_jump - dchi2_jerk9 + 1.0 * ln_n)

    out: Dict[str, object] = {
        "source_id": sid,
        "status": "ok",
        "n_epochs": n_ep,
        "n_visits": int(len(np.unique(visit_ids))),
        "baseline_days": round(float(t[-1] - t[0]), 2),
        "g_mag_med": round(g_med, 3) if np.isfinite(g_med) else np.nan,
        "distance_pc": round(float(distance_pc), 2) if d_ok else np.nan,
        "rms_5p_mas": round(rms_5p_mas, 5),
        "chi2_5p_red": round(chi2_5p_red, 4),
        "rms_m0_mas": round(rms_m0_mas, 5),
        "chi2_0_red": round(chi2_0_red, 4),
        "dchi2_nuis": round(dchi2_nuis, 2),
        "dchi2_acc7": round(dchi2_acc7, 2),
        "snr_acc7": round(snr_acc, 3),
        "a_masyr2": round(a_mag_masyr2, 5),
        "a_kmsyr": round(a_kmsyr, 4) if np.isfinite(a_kmsyr) else np.nan,
        "dchi2_jerk9": round(dchi2_jerk9, 2),
        "snr_jerk9": round(snr_jerk, 3),
        "dchi2_kink": round(dchi2_kink, 2),
        "snr_kink": round(snr_kink, 3),
        "p_kink": float(p_kink),
        "tb_kink_days": round(tb_kink, 2),
        "dv_masyr": round(dv_masyr, 5),
        "dv_kms": round(dv_kms, 4) if np.isfinite(dv_kms) else np.nan,
        "dchi2_jump": round(dchi2_jump, 2),
        "snr_jump": round(snr_jump, 3),
        "p_jump": float(p_jump),
        "tb_jump_days": round(tb_jump, 2),
        "dr_mas": round(dr_mas, 5),
        "dr_au": round(dr_au, 5) if np.isfinite(dr_au) else np.nan,
        "dbic_kink_vs_acc": round(dbic_kink_vs_acc, 2),
        "dbic_jump_vs_acc": round(dbic_jump_vs_acc, 2),
        "dbic_kink_vs_jerk": round(dbic_kink_vs_jerk, 2),
        "dbic_jump_vs_jerk": round(dbic_jump_vs_jerk, 2),
        **g12,
        # Keplerian defaults (filled if triggered)
        "kep_ran": False,
        "dchi2_kep": np.nan,
        "chi2_kep_red": np.nan,
        "kep_period_d": np.nan,
        "kep_ecc": np.nan,
        "kep_a0_mas": np.nan,
        "kep_inc_deg": np.nan,
        "kep_scan_period_veto": False,
        "dbic_kink_vs_kep": np.nan,
        "dbic_jump_vs_kep": np.nan,
        "dchi2_kink_post_kep": np.nan,
        "snr_kink_post_kep": 0.0,
        "p_kink_post_kep": 1.0,
        "dchi2_jump_post_kep": np.nan,
        "snr_jump_post_kep": 0.0,
        "p_jump_post_kep": 1.0,
        "dom_mode": "kink" if dchi2_kink >= dchi2_jump else "jump",
        "max_visit_chi2_frac": np.nan,
        "loov_dchi2": np.nan,
        "loov_snr": 0.0,
        "gate_shift_max": 0.0,
        "gclass_shift_max": 0.0,
        "phot_jump_sigma": 0.0,
        "phot_rms_ratio": 1.0,
        "psi_span_pre_deg": np.nan,
        "psi_span_post_deg": np.nan,
        "emp_p_nonkep": 1.0,
        "nonkep_flag_raw": False,
    }

    # 5. Trigger Keplerian orbit fit + post-Keplerian residual test for any notable nonlinear star
    nonlinear_trigger = (
        (dchi2_acc7 >= kep_trigger_dchi2)
        or (dchi2_kink >= kep_trigger_dchi2 + 5.0)
        or (dchi2_jump >= kep_trigger_dchi2 + 5.0)
        or (chi2_0_red >= 2.0)
    )
    if not nonlinear_trigger:
        return out

    kep = _fit_kepler_orbit_on_resids(t, sqrt_w, r0_w, U0, s_psi, c_psi)
    dc_kep = float(kep["dchi2_kep"])
    r_kep_w = kep["r_kep_w"]
    dof_kep = max(1, n_ep - rank0 - 7)
    chi2_kep = max(1e-9, chi2_0 - dc_kep)
    chi2_kep_red = chi2_kep / dof_kep

    # BIC(M_kep) - BIC(M_kink) = (dc_kink - dc_kep) + (7 - 3)*ln(N)
    dbic_kink_vs_kep = float((dchi2_kink - dc_kep) + 4.0 * ln_n)
    dbic_jump_vs_kep = float((dchi2_jump - dc_kep) + 4.0 * ln_n)

    # Post-Keplerian kink & jump residual tests (residual after removing best Keplerian orbit)
    U_kep, _ = _orthonormal_basis(np.column_stack([U0, kep["Hp_kep"]]))
    dc_kpk, tb_kpk, _, _ = _scan_breakpoints(
        t, dt_yr, s_psi, c_psi, sqrt_w, U_kep, r_kep_w, mode="kink", n_grid=15, visit_ids=visit_ids
    )
    dof_kpk = max(1, dof_kep - 3)
    f_kpk = (dc_kpk / 3.0) / max((max(1e-9, chi2_kep - dc_kpk) / dof_kpk), 1e-12)
    p_kpk = max(float(stats.f.sf(max(0.0, f_kpk), 3, dof_kpk)), 1e-300)
    snr_kpk = float(stats.norm.isf(p_kpk)) if p_kpk < 0.5 else 0.0

    dc_jpk, tb_jpk, _, _ = _scan_breakpoints(
        t, dt_yr, s_psi, c_psi, sqrt_w, U_kep, r_kep_w, mode="jump", n_grid=15, visit_ids=visit_ids
    )
    f_jpk = (dc_jpk / 3.0) / max((max(1e-9, chi2_kep - dc_jpk) / dof_kpk), 1e-12)
    p_jpk = max(float(stats.f.sf(max(0.0, f_jpk), 3, dof_kpk)), 1e-300)
    snr_jpk = float(stats.norm.isf(p_jpk)) if p_jpk < 0.5 else 0.0

    # Choose dominant non-Keplerian mode
    if (dchi2_kink >= dchi2_jump) and (snr_kpk >= snr_jpk - 0.5):
        dom_mode, dom_tb, dom_dc = "kink", tb_kink, dchi2_kink
    elif snr_kpk > snr_jpk + 0.5 and snr_kpk >= 5.0:
        dom_mode, dom_tb, dom_dc = "kink_post_kep", tb_kpk, dc_kpk
    elif snr_jpk >= 5.0 and snr_jpk > snr_kpk:
        dom_mode, dom_tb, dom_dc = "jump_post_kep", tb_jpk, dc_jpk
    else:
        dom_mode, dom_tb, dom_dc = "jump", tb_jump, dchi2_jump

    base_mode = "kink" if "kink" in dom_mode else "jump"
    bd = _break_diagnostics(t, dom_tb, gates, gclasses, psi_deg, res_f1, sig_f_eff, f0)
    max_v_frac, loov_dc, loov_snr = _leave_one_visit_out(
        t, dt_yr, w_al, sig_eff, psi_rad, pal, gates, gclasses, visit_ids, r0_w, dom_tb, base_mode
    )

    # Candidate raw flag (two complementary paths to non-Keplerian anomaly):
    # Path A (Direct non-Keplerian impulse): >=5 sigma vs M_0, strongly preferred over smooth accel
    #   (dBIC >= 10) AND preferred over Keplerian orbit (dBIC >= 10).
    # Path B (Post-Keplerian residual impulse): residual AFTER subtracting best Keplerian orbit
    #   still has a >=5.5 sigma kink or jump (catches triples, glitches, or non-Keplerian kicks).
    path_a = (
        ((snr_kink >= 5.0) and (dbic_kink_vs_acc >= 10.0) and (dbic_kink_vs_kep >= 10.0))
        or ((snr_jump >= 5.0) and (dbic_jump_vs_acc >= 10.0) and (dbic_jump_vs_kep >= 10.0))
    )
    path_b = (snr_kpk >= 5.5) or (snr_jpk >= 5.5)
    raw_flag = bool(path_a or path_b)

    # Empirical null time-slide p-value for raw flagged stars (permute residual r0_w against t, psi)
    emp_p = 1.0
    if raw_flag and n_time_slides > 0:
        rng = np.random.default_rng(seed + (sid % 10000000))
        if dom_mode in ("kink", "jump"):
            r_test = r0_w
            U_test = U0
            obs_dc = dom_dc
            obs_mode = base_mode
        else:
            r_test = r_kep_w
            U_test = U_kep
            obs_dc = dom_dc
            obs_mode = base_mode
        ge = 0
        for _ in range(n_time_slides):
            r_perm = rng.permutation(r_test)
            # Re-project out U_test to maintain exact orthogonality
            r_perm = r_perm - U_test @ (U_test.T @ r_perm)
            dc_p, _, _, _ = _scan_breakpoints(
                t, dt_yr, s_psi, c_psi, sqrt_w, U_test, r_perm, mode=obs_mode, n_grid=15, visit_ids=visit_ids
            )
            if dc_p >= obs_dc - 1e-9:
                ge += 1
        emp_p = float((1 + ge) / (n_time_slides + 1))

    out.update({
        "kep_ran": True,
        "dchi2_kep": round(dc_kep, 2),
        "chi2_kep_red": round(chi2_kep_red, 4),
        "kep_period_d": round(float(kep["kep_period_d"]), 2),
        "kep_ecc": round(float(kep["kep_ecc"]), 3),
        "kep_a0_mas": round(float(kep["kep_a0_mas"]), 4),
        "kep_inc_deg": round(float(kep["kep_inc_deg"]), 1),
        "kep_scan_period_veto": bool(kep["kep_scan_period_veto"]),
        "dbic_kink_vs_kep": round(dbic_kink_vs_kep, 2),
        "dbic_jump_vs_kep": round(dbic_jump_vs_kep, 2),
        "dchi2_kink_post_kep": round(dc_kpk, 2),
        "snr_kink_post_kep": round(snr_kpk, 3),
        "p_kink_post_kep": float(p_kpk),
        "dchi2_jump_post_kep": round(dc_jpk, 2),
        "snr_jump_post_kep": round(snr_jpk, 3),
        "p_jump_post_kep": float(p_jpk),
        "dom_mode": dom_mode,
        "nonkep_path_a": bool(path_a),
        "nonkep_path_b": bool(path_b),
        "max_visit_chi2_frac": round(max_v_frac, 4),
        "loov_dchi2": round(loov_dc, 2),
        "loov_snr": round(loov_snr, 3),
        **bd,
        "emp_p_nonkep": float(emp_p),
        "nonkep_flag_raw": bool(raw_flag),
    })
    return out


def _run_batch(args: Tuple[str, str, Dict[int, float], Dict[int, str], int, int]) -> Tuple[str, pd.DataFrame, bool, float]:
    bid, work_root_s, dist_map, role_map, n_slides, seed = args
    work_root = Path(work_root_s)
    cache_pq = work_root / "batches" / bid / "analysis" / "acceleration_anomaly_raw.parquet"
    if cache_pq.exists() and cache_pq.stat().st_size > 100:
        return bid, pd.read_parquet(cache_pq), True, 0.0

    t0 = time.time()
    df_tr = pd.read_parquet(work_root / "batches" / bid / "processed" / "transits_clean.parquet")
    rows: List[Dict[str, object]] = []
    for sid, grp in df_tr.groupby("source_id", sort=False):
        sid_i = int(sid)
        d_pc = dist_map.get(sid_i, np.nan)
        r = analyze_star_acceleration(
            grp, distance_pc=d_pc, n_time_slides=n_slides, seed=seed
        )
        r["batch_id"] = bid
        r["role"] = role_map.get(sid_i, "unknown")
        rows.append(r)

    df_b = pd.DataFrame(rows)
    cache_pq.parent.mkdir(parents=True, exist_ok=True)
    df_b.to_parquet(cache_pq, index=False)
    return bid, df_b, False, round(time.time() - t0, 2)


def run_synthetic_injection_suite(
    work_root: Path,
    sample_df: pd.DataFrame,
    n_hosts: int = 80,
    seed: int = 20261225,
) -> Dict[str, object]:
    """Inject realistic control & non-Keplerian signals onto real quiet DR4 star cadences."""
    rng = np.random.default_rng(seed)
    quiet_pool = sample_df[
        (sample_df["role"] == "chunk_fgk_ms")
        & (sample_df["non_single_star"].fillna(0) == 0)
        & (sample_df["ruwe"].fillna(9.0) < 1.15)
        & (sample_df["phot_variable_flag"].fillna("NOT_AVAILABLE").astype(str) != "VARIABLE")
        & (sample_df["blended"].fillna(False) == False)
    ]
    sample_sids = set(quiet_pool["source_id"].astype(int).tolist())
    hosts: List[Tuple[pd.DataFrame, float]] = []
    dist_map = dict(zip(sample_df["source_id"].astype(int), sample_df["distance_pc"].astype(float)))
    for pq_path in sorted((work_root / "batches").glob("batch-*/processed/transits_clean.parquet")):
        df_tr = pd.read_parquet(pq_path)
        for sid, grp in df_tr.groupby("source_id", sort=False):
            sid_i = int(sid)
            if sid_i not in sample_sids:
                continue
            g = grp[grp["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
            if len(g) < 40:
                continue
            hosts.append((g.copy(), float(dist_map.get(sid_i, 150.0))))
            if len(hosts) >= n_hosts:
                break
        if len(hosts) >= n_hosts:
            break

    scenarios = [
        "null_quiet",
        "kepler_binary_P400_a0p5",
        "kepler_binary_P900_e0p5_a0p8",
        "smooth_accel_0p15",
        "single_visit_glitch_10sig",
        "gate_step_0p4mas",
        "kink_0p3masyr",
        "kink_0p8masyr",
        "jump_0p4mas",
        "jump_0p8mas",
    ]
    results: Dict[str, Dict[str, object]] = {}

    for scen in scenarios:
        n_tot = 0
        n_raw_flag = 0
        n_survive_loov_art = 0
        n_acc_or_kep = 0
        for df_h, d_pc in hosts:
            g = df_h.copy()
            t = g["t_days"].to_numpy(float)
            dt_yr = g["dt_yr"].to_numpy(float)
            psi = np.deg2rad(g["psi_deg"].to_numpy(float))
            w = g["w_al_mas"].to_numpy(float).copy()
            sig = np.maximum(g["sigma_al_formal_mas"].to_numpy(float), 0.035)
            tb = float(np.median(t))
            pa = float(rng.uniform(0.0, 2.0 * np.pi))
            dir_proj = np.cos(pa) * np.sin(psi) + np.sin(pa) * np.cos(psi)

            if scen == "kepler_binary_P400_a0p5":
                ph = 2.0 * np.pi * (t - t[0]) / 400.0
                w += 0.5 * (np.cos(ph) * np.cos(psi) + np.sin(ph) * np.sin(psi))
            elif scen == "kepler_binary_P900_e0p5_a0p8":
                from technosig_pipelines.astrometric_orbit.fitter import _solve_kepler_halley
                ma = 2.0 * np.pi * (t - t[0]) / 900.0
                ea = _solve_kepler_halley(ma, 0.5)
                X = np.cos(ea) - 0.5
                Y = np.sqrt(0.75) * np.sin(ea)
                w += 0.8 * (X * np.cos(psi) + Y * np.sin(psi))
            elif scen == "smooth_accel_0p15":
                w += 0.5 * 0.15 * (dt_yr ** 2) * dir_proj
            elif scen == "single_visit_glitch_10sig":
                v_ids = g["visit_id"].to_numpy()
                uv = np.unique(v_ids)
                v_pick = rng.choice(uv)
                w[v_ids == v_pick] += 10.0 * sig[v_ids == v_pick]
            elif scen == "gate_step_0p4mas":
                # Simulate a gate switch at median epoch with a 0.4 mas offset
                g["gate_mode"] = np.where(t >= tb, 12, 11)
                w += np.where(t >= tb, 0.4, 0.0)
            elif scen == "kink_0p3masyr":
                w += 0.3 * np.maximum(0.0, (t - tb) / 365.25) * dir_proj
            elif scen == "kink_0p8masyr":
                w += 0.8 * np.maximum(0.0, (t - tb) / 365.25) * dir_proj
            elif scen == "jump_0p4mas":
                w += 0.4 * (t >= tb).astype(float) * dir_proj
            elif scen == "jump_0p8mas":
                w += 0.8 * (t >= tb).astype(float) * dir_proj

            g["w_al_mas"] = w
            r = analyze_star_acceleration(g, distance_pc=d_pc, n_time_slides=0)
            if r["status"] != "ok":
                continue
            n_tot += 1
            if r["dchi2_acc7"] >= 25.0 or (r["kep_ran"] and (r["dchi2_kep"] or 0.0) >= 40.0):
                n_acc_or_kep += 1
            if r["nonkep_flag_raw"]:
                n_raw_flag += 1
                # Apply the same non-catalog artefact vetoes
                art_ok = (
                    (not r["gate12_artefact_flag"])
                    and (r["gate_shift_max"] < 0.75)
                    and (r["gclass_shift_max"] < 0.75)
                    and (r["max_visit_chi2_frac"] < 0.55)
                    and (r["loov_snr"] >= 4.0)
                )
                if art_ok:
                    n_survive_loov_art += 1

        results[scen] = {
            "n_hosts": n_tot,
            "n_departed_acc_or_kep": n_acc_or_kep,
            "n_raw_nonkep_flag": n_raw_flag,
            "n_survive_art_and_loov": n_survive_loov_art,
            "rate_raw": round(n_raw_flag / max(n_tot, 1), 4),
            "rate_clean": round(n_survive_loov_art / max(n_tot, 1), 4),
        }
    return {"n_hosts_requested": n_hosts, "n_hosts_used": len(hosts), "scenarios": results}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--sample-csv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--n-slides", type=int, default=100)
    ap.add_argument("--n-inj-hosts", type=int, default=80)
    ap.add_argument("--seed", type=int, default=20261225)
    ap.add_argument("--max-new-batches", type=int, default=999)
    ap.add_argument("--skip-injections", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sample_df = pd.read_csv(args.sample_csv)
    sample_df["source_id"] = sample_df["source_id"].astype(np.int64)
    dist_map = dict(zip(sample_df["source_id"].astype(int), sample_df["distance_pc"].astype(float)))
    role_map = dict(zip(sample_df["source_id"].astype(int), sample_df["role"].astype(str)))

    batch_ids = sorted(
        p.parent.parent.name for p in (args.work_root / "batches").glob("batch-*/processed/transits_clean.parquet")
    )
    uncached = [
        bid for bid in batch_ids
        if not ((args.work_root / "batches" / bid / "analysis" / "acceleration_anomaly_raw.parquet").exists()
                and (args.work_root / "batches" / bid / "analysis" / "acceleration_anomaly_raw.parquet").stat().st_size > 100)
    ]
    todo_uncached = uncached[: args.max_new_batches]
    if todo_uncached:
        print(
            f"[AccelAnomaly] Running {len(todo_uncached)} uncached batches "
            f"({len(batch_ids) - len(uncached)}/{len(batch_ids)} cached, workers={args.workers})",
            flush=True,
        )
        tasks = [(bid, str(args.work_root), dist_map, role_map, args.n_slides, args.seed) for bid in todo_uncached]
        done = 0
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for bid, df_b, cached, sec in pool.map(_run_batch, tasks):
                done += 1
                if done <= 5 or done % 10 == 0 or done == len(todo_uncached):
                    tag = "CACHED" if cached else f"{sec:.1f}s"
                    n_raw = int(df_b["nonkep_flag_raw"].fillna(False).sum()) if "nonkep_flag_raw" in df_b.columns else 0
                    print(f"  [{done:3d}/{len(todo_uncached)}] {bid}: {len(df_b)} stars, raw_nonkep={n_raw} ({tag})", flush=True)
        if len(todo_uncached) < len(uncached):
            rem = len(uncached) - len(todo_uncached)
            print(f"[AccelAnomaly] Checkpointed cleanly ({rem} batches remaining). Re-run to continue.", flush=True)
            return

    print(f"[AccelAnomaly] Loading all {len(batch_ids)} cached batches...", flush=True)
    frames: List[pd.DataFrame] = [
        pd.read_parquet(args.work_root / "batches" / bid / "analysis" / "acceleration_anomaly_raw.parquet")
        for bid in batch_ids
    ]
    df_all = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    df_all["source_id"] = df_all["source_id"].astype(np.int64)

    # Merge sample metadata for controls / artefact / known-binary classification
    meta_cols = [
        "source_id", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "parallax",
        "pmra", "pmdec", "ruwe", "non_single_star", "solution_type", "nss_table",
        "phot_variable_flag", "phot_variable_best_class", "ipd_frac_multi_peak",
        "ipd_gof_harmonic_amplitude", "rv_assumed_sb2", "fraction_double_lined",
        "blended", "unreliable_astrometry", "astro_scanangle_sig35", "cmd_band",
    ]
    keep_meta = [c for c in meta_cols if c in sample_df.columns]
    df_all = df_all.merge(sample_df[keep_meta], on="source_id", how="left")

    # Apply global BH FDR on raw nonlinear/kink/jump empirical p-values for ok stars
    ok_mask = df_all["status"] == "ok"
    p_dom = np.minimum(df_all["p_kink"].fillna(1.0).to_numpy(float), df_all["p_jump"].fillna(1.0).to_numpy(float))
    bh_pass = np.zeros(len(df_all), dtype=bool)
    bh_q = np.ones(len(df_all), dtype=float)
    bp, bq = benjamini_hochberg_fdr(p_dom[ok_mask.to_numpy()], q=0.01)
    bh_pass[ok_mask.to_numpy()] = bp
    bh_q[ok_mask.to_numpy()] = bq
    df_all["nonkep_bh_q_raw"] = bh_q
    df_all["nonkep_bh_pass_raw"] = bh_pass

    # Deterministic hierarchical classification (keeps all flags transparent!)
    def _classify(row: pd.Series) -> str:
        if row["status"] != "ok":
            return "dropped_insufficient_epochs"
        if not bool(row.get("kep_ran", False)):
            return "quiet"
        if not bool(row.get("nonkep_flag_raw", False)):
            dc_k = float(row["dchi2_kep"]) if pd.notna(row["dchi2_kep"]) else 0.0
            dc_a = float(row["dchi2_acc7"]) if pd.notna(row["dchi2_acc7"]) else 0.0
            if dc_k >= 40.0 and dc_k >= dc_a + 6.0:
                return "keplerian_orbit"
            if dc_a >= 25.0:
                return "smooth_accel"
            return "quiet_mild_excess"

        # Known binaries / NSS / variables / blends / bad astrometry
        nss = row.get("non_single_star", 0)
        is_nss = (pd.notna(nss) and float(nss) > 0) or pd.notna(row.get("nss_table"))
        is_var = str(row.get("phot_variable_flag", "")) == "VARIABLE"
        is_sb2 = bool(row.get("rv_assumed_sb2") == True) or (pd.notna(row.get("fraction_double_lined")) and float(row["fraction_double_lined"]) > 0.1)
        is_blend = bool(row.get("blended") == True) or bool(row.get("unreliable_astrometry") == True)
        is_multi = pd.notna(row.get("ipd_frac_multi_peak")) and float(row["ipd_frac_multi_peak"]) > 2.0
        high_ruwe = pd.notna(row.get("ruwe")) and float(row["ruwe"]) > 1.4

        if bool(row.get("gate12_artefact_flag", False)):
            return "artefact_gate12"
        if float(row.get("gate_shift_max", 0.0)) >= 0.75 or float(row.get("gclass_shift_max", 0.0)) >= 0.75:
            return "artefact_gate_step"
        if float(row.get("max_visit_chi2_frac", 0.0)) >= 0.55 or float(row.get("loov_snr", 0.0)) < 4.0:
            return "artefact_single_visit"
        if float(row.get("phot_jump_sigma", 0.0)) >= 5.0:
            return "artefact_phot_coupled"
        if bool(row.get("kep_scan_period_veto", False)) and float(row.get("psi_span_pre_deg", 180.0)) < 15.0:
            return "artefact_scanangle"
        if is_nss or is_sb2 or is_var or is_blend or is_multi:
            return "known_binary_var_or_blend"
        if high_ruwe:
            return "high_ruwe_unresolved_binary"
        if float(row.get("emp_p_nonkep", 1.0)) >= 0.05:
            return "fails_timeslide_null"
        if float(row.get("psi_span_pre_deg", 180.0)) < 15.0 or float(row.get("psi_span_post_deg", 180.0)) < 15.0:
            return "artefact_scanangle_diversity"

        dm = str(row.get("dom_mode", ""))
        if "post_kep" in dm:
            return "candidate_post_kep_residual"
        if "kink" in dm:
            return "candidate_kink_nonkep"
        return "candidate_jump_nonkep"

    df_all["accel_class"] = df_all.apply(_classify, axis=1)

    df_all.to_parquet(args.out_dir / "acceleration_anomaly_all.parquet", index=False)
    df_raw_cands = df_all[df_all["nonkep_flag_raw"].fillna(False)].copy()
    df_raw_cands.to_csv(args.out_dir / "acceleration_anomaly_raw_flagged.csv", index=False)
    clean_mask = df_all["accel_class"].isin([
        "candidate_kink_nonkep", "candidate_jump_nonkep", "candidate_post_kep_residual"
    ])
    df_clean = df_all[clean_mask].sort_values(["snr_kink", "snr_jump"], ascending=False).reset_index(drop=True)
    df_clean.to_csv(args.out_dir / "acceleration_anomaly_candidates_pre_extvet.csv", index=False)

    # Control breakdown on real DR4 population
    ok_df = df_all[ok_mask]
    quiet_ctrl = ok_df[
        (ok_df["role"] == "chunk_fgk_ms")
        & (ok_df["non_single_star"].fillna(0) == 0)
        & (ok_df["ruwe"].fillna(9.0) < 1.15)
        & (ok_df["phot_variable_flag"].fillna("") != "VARIABLE")
    ]
    nss_tbo_ctrl = ok_df[ok_df["nss_table"].astype(str).str.contains("two_body", na=False)]
    nss_acc_ctrl = ok_df[ok_df["nss_table"].astype(str).str.contains("accel", na=False)]
    g12_ctrl = ok_df[ok_df["gate12_boundary_regime"].fillna(False)]

    inj_summary = {}
    if not args.skip_injections:
        print(f"[AccelAnomaly] Running synthetic injection suite ({args.n_inj_hosts} real quiet hosts)...", flush=True)
        inj_summary = run_synthetic_injection_suite(args.work_root, sample_df, n_hosts=args.n_inj_hosts, seed=args.seed)

    summary = {
        "pipeline": "acceleration_anomaly_v1.0",
        "disclaimer": "Candidate language only; unexplained non-Keplerian residuals are NOT evidence of technology.",
        "n_batches": len(batch_ids),
        "n_stars_total": int(len(df_all)),
        "n_stars_ok": int(ok_mask.sum()),
        "n_dropped_insufficient_epochs": int((~ok_mask).sum()),
        "n_kepler_triggered": int(df_all["kep_ran"].fillna(False).sum()),
        "n_raw_nonkep_flagged": int(len(df_raw_cands)),
        "n_candidates_pre_extvet": int(len(df_clean)),
        "class_counts": {str(k): int(v) for k, v in df_all["accel_class"].value_counts().items()},
        "controls_real_dr4": {
            "quiet_fgk_ms_ruwe_lt_1p15": {
                "n": int(len(quiet_ctrl)),
                "raw_nonkep": int(quiet_ctrl["nonkep_flag_raw"].fillna(False).sum()),
                "clean_candidates": int(quiet_ctrl["accel_class"].str.startswith("candidate_").sum()),
                "rate_clean": round(float(quiet_ctrl["accel_class"].str.startswith("candidate_").mean()), 5) if len(quiet_ctrl) else 0.0,
            },
            "known_nss_two_body_orbit": {
                "n": int(len(nss_tbo_ctrl)),
                "kep_or_acc_detected": int(((nss_tbo_ctrl["dchi2_kep"].fillna(0) >= 40.0) | (nss_tbo_ctrl["dchi2_acc7"].fillna(0) >= 25.0)).sum()),
                "raw_nonkep": int(nss_tbo_ctrl["nonkep_flag_raw"].fillna(False).sum()),
                "class_breakdown": {str(k): int(v) for k, v in nss_tbo_ctrl["accel_class"].value_counts().head(8).items()},
            },
            "known_nss_acceleration": {
                "n": int(len(nss_acc_ctrl)),
                "kep_or_acc_detected": int(((nss_acc_ctrl["dchi2_kep"].fillna(0) >= 40.0) | (nss_acc_ctrl["dchi2_acc7"].fillna(0) >= 25.0)).sum()),
                "raw_nonkep": int(nss_acc_ctrl["nonkep_flag_raw"].fillna(False).sum()),
                "class_breakdown": {str(k): int(v) for k, v in nss_acc_ctrl["accel_class"].value_counts().head(8).items()},
            },
            "gate12_boundary_regime": {
                "n": int(len(g12_ctrl)),
                "raw_nonkep": int(g12_ctrl["nonkep_flag_raw"].fillna(False).sum()),
                "vetoed_gate12": int((g12_ctrl["accel_class"] == "artefact_gate12").sum()),
                "clean_candidates": int(g12_ctrl["accel_class"].str.startswith("candidate_").sum()),
            },
        },
        "synthetic_injections": inj_summary,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (args.out_dir / "acceleration_anomaly_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
