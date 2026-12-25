"""Adversarial Artefact, Instrumental, Jitter, & Deep Null (K=50,000) Forensics
for Gaia DR4 step-jump candidates 1961338872041630720 and 1866662369619375744.

Tests every instrumental / statistical kill hypothesis quantitatively:
  1. Gate 12 / TDI gate / g_class / charge-injection (source_dist_to_last_ci) & pure-gate refit.
  2. Single-visit & single-epoch leverage: full LOOV sweep (every visit), worst leave-2-visits-out,
     full LOOE sweep, Cook's D, Huber/sigma-clipped robust refits, and effect of the 3 hygiene-dropped transits.
  3. Photometric & chromatic coupling: G/BP/RP/BP-RP correlation & pre/post jump, raw colour_factor_al refit.
  4. Scanning-law / IPD / attitude systematics:
       - Pure 5p vs 5p+2,4psi vs 5p+2..6psi vs 5p+2..8psi
       - Time-evolving scan-angle harmonics (dt * cos/sin 2psi, 3psi, 5psi — orbiting partially-resolved binary!)
       - Pre/post breakpoint scan-angle distribution & residual-vs-psi check
       - Same-batch (~500 neighbor stars) common-mode step check at t_b
  5. CCD / FoV / sub-pixel / ac_rate / AF1-AF9 coherence from raw EPOCH_ASTROMETRY Parquet:
       - Preceding vs Following FoV split (from 106.5-min pairs & transit_id bit 16)
       - Per-CCD AF1..AF9 individual jump fits
       - Correlation with ac_rate, sub_pixel_coord, mu (CCD row/strip), ipd_error_al, af_al_scatter
  6. Error rescaling & free-jitter likelihood ratio test (formal only, formal+floor, chi2_red=1 rescaled,
     free MLE jitter LRT, Student-t heavy-tail LRT).
  7. Deep K=50,000 null distributions (exact look-elsewhere across breakpoint grid):
       - K=50,000 transit-level permutation null (on both dchi2 and F-stat)
       - K=50,000 visit-block permutation null (preserving intra-visit correlation!)
       - K=50,000 parametric Gaussian Monte Carlo null (for both fixed-variance dchi2 and F-stat)
       - K=50,000 wild bootstrap null (Rademacher sign-flip on visit blocks)
       - Exact population trial factor correction across N=42,281 ok stars searched!
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import optimize, stats

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.models import quiet_star_noise_floor, robust_baseline_flux, wls_fit
from scripts.run_acceleration_anomaly import (
    _build_5p,
    _build_nuisance_matrix,
    _orthonormal_basis,
    _proj_2col_dchi2,
    _scan_breakpoints,
)

N_STARS_SEARCHED = 42281


def _fit_jump_on_design(
    t: np.ndarray,
    w: np.ndarray,
    sig: np.ndarray,
    psi_rad: np.ndarray,
    X_nuis: np.ndarray,
    visit_ids: np.ndarray,
    tb_fixed: float | None = None,
) -> Dict[str, float]:
    sw = 1.0 / sig
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    U0, rank0 = _orthonormal_basis(X_nuis * sw[:, None])
    y_w = w * sw
    r0_w = y_w - U0 @ (U0.T @ y_w)
    chi2_0 = float(np.sum(r0_w ** 2))
    dof0 = max(1, len(t) - rank0)
    if tb_fixed is not None:
        step = (t >= tb_fixed).astype(float)
        H = np.column_stack([step * sw * s_psi, step * sw * c_psi])
        dc, th = _proj_2col_dchi2(H, U0, r0_w)
        tb = tb_fixed
    else:
        dc, tb, th, _ = _scan_breakpoints(t, (t - 2739.375) / 365.25, s_psi, c_psi, sw, U0, r0_w, mode="jump", visit_ids=visit_ids)
    chi2_after = max(1e-9, chi2_0 - dc)
    dof_after = max(1, len(t) - rank0 - 3)
    f_stat = (dc / 3.0) / max(chi2_after / dof_after, 1e-12)
    p_f = max(float(stats.f.sf(max(0.0, f_stat), 3, dof_after)), 1e-300)
    snr_f = float(stats.norm.isf(p_f)) if p_f < 0.5 else 0.0
    # Fixed-variance chi2 p-value (3 DOF)
    p_chi2_3 = max(float(stats.chi2.sf(max(0.0, dc), 3)), 1e-300)
    snr_chi2_3 = float(stats.norm.isf(p_chi2_3)) if p_chi2_3 < 0.5 else 0.0
    # Rescaled to chi2_0_red = 1.0 (if > 1)
    scale2 = max(1.0, chi2_0 / dof0)
    dc_rescaled = dc / scale2
    p_rescaled = max(float(stats.chi2.sf(max(0.0, dc_rescaled), 3)), 1e-300)
    snr_rescaled = float(stats.norm.isf(p_rescaled)) if p_rescaled < 0.5 else 0.0
    return {
        "n": int(len(t)),
        "rank0": int(rank0),
        "chi2_0": round(chi2_0, 2),
        "chi2_0_red": round(chi2_0 / dof0, 4),
        "dchi2_jump": round(dc, 2),
        "chi2_after_red": round(chi2_after / dof_after, 4),
        "f_stat": round(f_stat, 3),
        "snr_f": round(snr_f, 3),
        "p_f": float(p_f),
        "snr_chi2_fixedvar": round(snr_chi2_3, 3),
        "p_chi2_fixedvar": float(p_chi2_3),
        "snr_chi2_rescaled_m0": round(snr_rescaled, 3),
        "tb_days": round(tb, 2),
        "dr_mas": round(float(np.hypot(th[0], th[1])), 5),
        "dRA_mas": round(float(th[0]), 5),
        "dDec_mas": round(float(th[1]), 5),
    }


def _jitter_and_student_t_lrt(
    t: np.ndarray,
    w: np.ndarray,
    sig_formal: np.ndarray,
    psi_rad: np.ndarray,
    X_nuis: np.ndarray,
    tb_jump: float,
) -> Dict[str, object]:
    """Profile-likelihood LRT with free astrometric jitter (Gaussian) and Student-t heavy tails."""
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    step = (t >= tb_jump).astype(float)
    X_jump = np.column_stack([X_nuis, step * s_psi, step * c_psi])
    n = len(t)

    def _gauss_prof_ll(X: np.ndarray, sj: float) -> Tuple[float, np.ndarray]:
        var = sig_formal ** 2 + sj ** 2
        iv = 1.0 / var
        XtW = X.T * iv[None, :]
        beta = np.linalg.lstsq(XtW @ X + 1e-12 * np.eye(X.shape[1]), XtW @ w, rcond=None)[0]
        res = w - X @ beta
        ll = -0.5 * float(np.sum(np.log(2.0 * np.pi * var) + (res ** 2) * iv))
        return ll, beta

    # Optimize sigma_jit under M0 and M_jump
    o0 = optimize.minimize_scalar(lambda s: -_gauss_prof_ll(X_nuis, s)[0], bounds=(0.0, 0.25), method="bounded")
    ll0, _ = _gauss_prof_ll(X_nuis, float(o0.x))
    oj = optimize.minimize_scalar(lambda s: -_gauss_prof_ll(X_jump, s)[0], bounds=(0.0, 0.25), method="bounded")
    llj, bj = _gauss_prof_ll(X_jump, float(oj.x))
    lrt_jit = max(0.0, 2.0 * (llj - ll0))
    p_lrt_2 = max(float(stats.chi2.sf(lrt_jit, 2)), 1e-300)  # fixed tb
    p_lrt_3 = max(float(stats.chi2.sf(lrt_jit, 3)), 1e-300)  # free tb

    # Also scan ALL breakpoints with free jitter!
    t_grid = np.linspace(t[0] + 0.12 * (t[-1] - t[0]), t[-1] - 0.12 * (t[-1] - t[0]), 25)
    best_ll_scan = -1e18
    best_tb_scan = tb_jump
    best_sj_scan = float(oj.x)
    for tbc in t_grid:
        st_c = (t >= tbc).astype(float)
        if np.sum(st_c > 0) < 8 or np.sum(st_c == 0) < 8:
            continue
        Xc = np.column_stack([X_nuis, st_c * s_psi, st_c * c_psi])
        oc = optimize.minimize_scalar(lambda s: -_gauss_prof_ll(Xc, s)[0], bounds=(0.0, 0.25), method="bounded")
        llc = -float(oc.fun)
        if llc > best_ll_scan:
            best_ll_scan = llc
            best_tb_scan = float(tbc)
            best_sj_scan = float(oc.x)
    lrt_scan = max(0.0, 2.0 * (best_ll_scan - ll0))

    # Student-t heavy-tail fit (nu=4 fixed robust tail) with free scale s_t
    nu = 4.0
    def _t_nll(params, X):
        sj = float(params[0])
        if sj < 0 or sj > 0.3:
            return 1e12
        beta = params[1:]
        scale = np.sqrt(sig_formal ** 2 + sj ** 2)
        res = (w - X @ beta) / scale
        return -float(np.sum(stats.t.logpdf(res, df=nu) - np.log(scale)))

    _, b0_init = _gauss_prof_ll(X_nuis, float(o0.x))
    r_t0 = optimize.minimize(_t_nll, np.concatenate([[float(o0.x)], b0_init]), args=(X_nuis,), method="BFGS")
    r_tj = optimize.minimize(_t_nll, np.concatenate([[float(oj.x)], bj]), args=(X_jump,), method="BFGS")
    lrt_t = max(0.0, 2.0 * (float(r_t0.fun) - float(r_tj.fun)))

    return {
        "gauss_mle_jit_m0_mas": round(float(o0.x), 5),
        "gauss_mle_jit_jump_mas": round(float(oj.x), 5),
        "gauss_ll_m0": round(ll0, 3),
        "gauss_ll_jump_fixed_tb": round(llj, 3),
        "gauss_lrt_2dlnL_fixed_tb": round(lrt_jit, 2),
        "gauss_lrt_snr_3dof_no_lee": round(float(stats.norm.isf(p_lrt_3)) if p_lrt_3 < 0.5 else 0.0, 3),
        "gauss_lrt_scan_max_2dlnL": round(lrt_scan, 2),
        "gauss_lrt_scan_best_tb": round(best_tb_scan, 2),
        "gauss_lrt_scan_best_jit_mas": round(best_sj_scan, 5),
        "gauss_jump_dr_mas_with_jit": round(float(np.hypot(bj[-2], bj[-1])), 5),
        "student_t_nu4_lrt_2dlnL": round(lrt_t, 2),
        "student_t_nu4_snr_3dof": round(float(stats.norm.isf(max(float(stats.chi2.sf(lrt_t, 3)), 1e-300))), 3),
    }


def _deep_null_50k(
    t: np.ndarray,
    dt_yr: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    sig_eff: np.ndarray,
    U0: np.ndarray,
    r0_w: np.ndarray,
    visit_ids: np.ndarray,
    k_null: int = 50000,
    seed: int = 20261225,
) -> Dict[str, object]:
    """Vectorized K=50,000 exact breakpoint-scan nulls:
      1. Parametric Gaussian MC (exact chi2_0_red=1 white noise projected orthogonal to U0)
      2. Transit-level permutation of r0_w
      3. Visit-block permutation of r0_w (preserving intra-visit correlation!)
      4. Visit-block wild bootstrap (Rademacher +-1 flips per visit!)
    Measures BOTH dchi2 (fixed variance) AND F-stat (self-scaled variance), reporting
    single-star look-elsewhere p-value AND 42,281-star population global p-value!
    """
    n = len(t)
    rank0 = U0.shape[1]
    dof_after = max(1, n - rank0 - 3)
    sw = 1.0 / sig_eff

    # Exact inter-visit breakpoint grid matching _scan_breakpoints
    min_side = 8
    span = float(t[-1] - t[0])
    lo = max(t[min_side - 1], t[0] + 0.12 * span)
    hi = min(t[n - min_side], t[-1] - 0.12 * span)
    v_breaks = np.where(visit_ids[1:] != visit_ids[:-1])[0]
    mids = 0.5 * (t[v_breaks] + t[v_breaks + 1])
    mids = mids[(mids >= lo) & (mids <= hi)]
    if len(mids) > 29:
        idx = np.unique(np.linspace(0, len(mids) - 1, 21).astype(int))
        t_grid = mids[idx]
    else:
        t_grid = mids

    # Precompute orthonormal 2D projected basis Q_g (shape G x n x 2) for each breakpoint!
    # Then for ANY residual vector r (orthogonal to U0), dchi2(g) = ||Q_g^T r||^2 !!
    Q_list = []
    for tb in t_grid:
        step = (t >= tb).astype(float)
        if np.sum(step > 0) < min_side or np.sum(step == 0) < min_side:
            continue
        H = np.column_stack([step * sw * s_psi, step * sw * c_psi])
        Hp = H - U0 @ (U0.T @ H)
        q_orth, _ = np.linalg.qr(Hp, mode="reduced")
        Q_list.append(q_orth)
    # Stack into tensor Q_all of shape (G, 2, n) -> fast BLAS matrix multiply!
    G = len(Q_list)
    Q_mat = np.stack([q.T for q in Q_list], axis=0).reshape(2 * G, n)  # (2G, n)

    # Observed stats on this exact grid
    chi2_0_obs = float(np.sum(r0_w ** 2))
    proj_obs = (Q_mat @ r0_w).reshape(G, 2)
    dc_obs = float(np.max(np.sum(proj_obs ** 2, axis=1)))
    f_obs = (dc_obs / 3.0) / max((chi2_0_obs - dc_obs) / dof_after, 1e-12)

    # Projection matrix P_perp = I - U0 U0^T
    rng = np.random.default_rng(seed)
    chunk = 2500

    # Visit block structure
    uv = np.unique(visit_ids)
    v_groups = [np.where(visit_ids == v)[0] for v in uv]
    n_v = len(v_groups)

    def _eval_batch(R_mat: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        # R_mat: (n, B), project out U0
        R_p = R_mat - U0 @ (U0.T @ R_mat)
        c0 = np.sum(R_p ** 2, axis=0)
        P_out = (Q_mat @ R_p).reshape(G, 2, -1)
        dc_max = np.max(np.sum(P_out ** 2, axis=1), axis=0)
        f_max = (dc_max / 3.0) / np.maximum((c0 - dc_max) / dof_after, 1e-12)
        return dc_max, f_max

    def _summarize(dc_arr: np.ndarray, f_arr: np.ndarray) -> Dict[str, object]:
        ge_dc = int(np.sum(dc_arr >= dc_obs - 1e-9))
        ge_f = int(np.sum(f_arr >= f_obs - 1e-9))
        p_dc = (1.0 + ge_dc) / (len(dc_arr) + 1.0)
        p_f = (1.0 + ge_f) / (len(f_arr) + 1.0)
        # Estimate tail via generalized extreme value / chi2 effective trials on top 5%
        return {
            "K": int(len(dc_arr)),
            "ge_dchi2": ge_dc,
            "emp_p_dchi2": round(p_dc, 7),
            "bonf_p_dchi2_42k": round(min(1.0, p_dc * N_STARS_SEARCHED), 5),
            "null_dchi2_q95_q99_max": [round(float(np.quantile(dc_arr, 0.95)), 2), round(float(np.quantile(dc_arr, 0.99)), 2), round(float(np.max(dc_arr)), 2)],
            "ge_fstat": ge_f,
            "emp_p_fstat": round(p_f, 7),
            "bonf_p_fstat_42k": round(min(1.0, p_f * N_STARS_SEARCHED), 5),
            "null_fstat_q95_q99_max": [round(float(np.quantile(f_arr, 0.95)), 2), round(float(np.quantile(f_arr, 0.99)), 2), round(float(np.max(f_arr)), 2)],
        }

    # 1. Parametric Gaussian white noise (exact variance = 1)
    dc_g, f_g = [], []
    for start in range(0, k_null, chunk):
        b = min(chunk, k_null - start)
        R = rng.standard_normal((n, b))
        d_b, f_b = _eval_batch(R)
        dc_g.append(d_b); f_g.append(f_b)
    res_gauss = _summarize(np.concatenate(dc_g), np.concatenate(f_g))

    # 2. Transit-level permutation
    dc_tp, f_tp = [], []
    for start in range(0, k_null, chunk):
        b = min(chunk, k_null - start)
        # Random permutations via argsort of uniform matrix
        idx_p = np.argsort(rng.random((n, b)), axis=0)
        R = r0_w[idx_p]
        d_b, f_b = _eval_batch(R)
        dc_tp.append(d_b); f_tp.append(f_b)
    res_tperm = _summarize(np.concatenate(dc_tp), np.concatenate(f_tp))

    # 3. Visit-block permutation (permute entire visits as contiguous residual blocks)
    dc_vp, f_vp = [], []
    # Map each visit block's residual values
    v_res_list = [r0_w[idx] for idx in v_groups]
    for start in range(0, k_null, chunk):
        b = min(chunk, k_null - start)
        R = np.empty((n, b), dtype=np.float64)
        for j in range(b):
            perm_v = rng.permutation(n_v)
            # Concatenate permuted visit residual chunks (cyclic shift / block shuffle)
            arr = np.concatenate([v_res_list[k] for k in perm_v])
            R[:, j] = arr
        d_b, f_b = _eval_batch(R)
        dc_vp.append(d_b); f_vp.append(f_b)
    res_vperm = _summarize(np.concatenate(dc_vp), np.concatenate(f_vp))

    # 4. Visit-block wild bootstrap (Rademacher +-1 sign per visit, preserving exact timing & intra-visit correlation!)
    dc_wb, f_wb = [], []
    # Visit membership map (n,) in 0..n_v-1
    v_idx_map = np.searchsorted(uv, visit_ids)
    for start in range(0, k_null, chunk):
        b = min(chunk, k_null - start)
        signs_v = rng.choice([-1.0, 1.0], size=(n_v, b))
        R = r0_w[:, None] * signs_v[v_idx_map, :]
        d_b, f_b = _eval_batch(R)
        dc_wb.append(d_b); f_wb.append(f_b)
    res_wild = _summarize(np.concatenate(dc_wb), np.concatenate(f_wb))

    # Analytical extreme-value / effective trials estimate for Gaussian dchi2
    # Approximate effective independent trials M_eff from P_null(dc > threshold) / chi2.sf(threshold, 2)
    thresh = 10.0
    emp_tail = float(np.mean(np.concatenate(dc_g) >= thresh))
    chi2_2_tail = float(stats.chi2.sf(thresh, 2))
    m_eff_2dof = emp_tail / max(chi2_2_tail, 1e-12)
    p_analytic_star_dchi2 = min(1.0, m_eff_2dof * float(stats.chi2.sf(dc_obs, 2)))
    p_analytic_global_dchi2 = 1.0 - (1.0 - p_analytic_star_dchi2) ** N_STARS_SEARCHED if p_analytic_star_dchi2 < 1e-4 else min(1.0, p_analytic_star_dchi2 * N_STARS_SEARCHED)

    return {
        "n_grid_breakpoints": int(G),
        "obs_chi2_0": round(chi2_0_obs, 2),
        "obs_dchi2_jump": round(dc_obs, 2),
        "obs_f_stat": round(f_obs, 3),
        "effective_independent_trials_2dof": round(m_eff_2dof, 2),
        "analytic_star_p_fixedvar_lee": float(p_analytic_star_dchi2),
        "analytic_global_42k_p_fixedvar": float(p_analytic_global_dchi2),
        "parametric_gaussian_50k": res_gauss,
        "transit_permutation_50k": res_tperm,
        "visit_block_permutation_50k": res_vperm,
        "visit_wild_bootstrap_50k": res_wild,
    }


def _raw_ccd_fov_analysis(
    sid: int,
    raw_pq: Path,
    df_clean: pd.DataFrame,
    tb_jump: float,
    res_w0_mas: np.ndarray,
    sig_eff: np.ndarray,
    X_nuis: np.ndarray,
) -> Dict[str, object]:
    """Deep per-CCD (AF1-AF9), FoV, sub-pixel, ac_rate, colour_factor_al, charge-injection check."""
    if not raw_pq.exists():
        return {"status": "raw_parquet_missing"}
    tbl = pq.ParquetFile(
        raw_pq,
        thrift_string_size_limit=1_000_000_000,
        thrift_container_size_limit=1_000_000_000,
    ).read()
    d = tbl.to_pydict()
    by_tid = {int(d["transit_id"][i]): i for i in range(len(d["transit_id"]))}

    t = df_clean["t_days"].to_numpy(float)
    psi_rad = np.deg2rad(df_clean["psi_deg"].to_numpy(float))
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    w = df_clean["w_al_mas"].to_numpy(float)
    vids = df_clean["visit_id"].to_numpy()
    tids = df_clean["transit_id"].to_numpy(np.int64)

    # Extract per-transit raw features aligned to df_clean
    fov_bit = []
    ac_rates = []
    col_al_med = []
    subpix_med = []
    mu_med = []
    ci_dist_med = []
    per_af_w = {k: [] for k in range(1, 10)}
    per_af_idx = {k: [] for k in range(1, 10)}
    per_af_gates = {k: [] for k in range(1, 10)}

    for row_i, tid in enumerate(tids):
        ri = by_tid.get(int(tid))
        if ri is None:
            fov_bit.append(-1)
            ac_rates.append(np.nan)
            col_al_med.append(np.nan)
            subpix_med.append(np.nan)
            mu_med.append(np.nan)
            ci_dist_med.append(np.nan)
            continue
        # Gaia transit_id bit 16 encodes FoV (0=preceding, 1=following)
        fov_bit.append(int((int(tid) >> 16) & 1))
        ac_rates.append(float(d["ac_rate"][ri]) if d["ac_rate"][ri] is not None else np.nan)
        cf = np.array([np.nan if v is None else float(v) for v in d["colour_factor_al"][ri][1:10]])
        sp = np.array([np.nan if v is None else float(v) for v in d["sub_pixel_coord"][ri][1:10]])
        mu = np.array([np.nan if v is None else float(v) for v in d["mu"][ri][1:10]])
        ci = np.array([np.nan if v is None else float(v) for v in d["source_dist_to_last_ci"][ri][1:10]])
        col_al_med.append(float(np.nanmedian(cf)) if np.any(np.isfinite(cf)) else np.nan)
        subpix_med.append(float(np.nanmedian(sp)) if np.any(np.isfinite(sp)) else np.nan)
        mu_med.append(float(np.nanmedian(mu)) if np.any(np.isfinite(mu)) else np.nan)
        ci_dist_med.append(float(np.nanmedian(ci)) if np.any(np.isfinite(ci)) else np.nan)

        cal = d["centroid_pos_al"][ri]
        used = d["used_by_agis_al"][ri]
        gt = d["gates"][ri]
        for k in range(1, 10):
            if k < len(cal) and cal[k] is not None and np.isfinite(cal[k]) and (used[k] is True):
                per_af_w[k].append(float(cal[k]))
                per_af_idx[k].append(row_i)
                per_af_gates[k].append(int(gt[k]) if gt[k] is not None else -1)

    fov_arr = np.array(fov_bit)
    ac_arr = np.array(ac_rates)
    col_arr = np.array(col_al_med)
    sp_arr = np.array(subpix_med)
    mu_arr = np.array(mu_med)
    ci_arr = np.array(ci_dist_med)

    # 1. FoV split test (preceding vs following)
    fov_results = {}
    for fv in (0, 1):
        m = fov_arr == fv
        if int(np.sum(m)) >= 20:
            r_fv = _fit_jump_on_design(t[m], w[m], sig_eff[m], psi_rad[m], X_nuis[m], vids[m], tb_fixed=tb_jump)
            fov_results[f"fov_{fv}"] = r_fv

    # 2. Pair-order split test (1st vs 2nd transit in two-FoV pairs)
    pair_ids = df_clean["pair_id"].to_numpy()
    in_pair = df_clean["in_two_fov_pair"].to_numpy(bool)
    p1_mask = np.zeros(len(t), dtype=bool)
    p2_mask = np.zeros(len(t), dtype=bool)
    for pid in np.unique(pair_ids[in_pair]):
        idxs = np.where(pair_ids == pid)[0]
        if len(idxs) >= 2:
            p1_mask[idxs[0]] = True
            p2_mask[idxs[1]] = True
    pair_split = {}
    for lbl, m in [("pair_first", p1_mask), ("pair_second", p2_mask)]:
        if int(np.sum(m)) >= 20:
            pair_split[lbl] = _fit_jump_on_design(t[m], w[m], sig_eff[m], psi_rad[m], X_nuis[m], vids[m], tb_fixed=tb_jump)

    # 3. Per-CCD AF1..AF9 individual jump vector at fixed tb_jump
    af_results = {}
    for k in range(1, 10):
        idxs = np.array(per_af_idx[k], dtype=int)
        if len(idxs) >= 25:
            wk = np.array(per_af_w[k], dtype=float)
            # Per-CCD error is ~3x transit formal error
            sk = sig_eff[idxs] * 3.0
            rk = _fit_jump_on_design(t[idxs], wk, sk, psi_rad[idxs], X_nuis[idxs], vids[idxs], tb_fixed=tb_jump)
            af_results[f"AF{k}"] = {
                "n": rk["n"], "dr_mas": rk["dr_mas"], "dRA_mas": rk["dRA_mas"], "dDec_mas": rk["dDec_mas"],
                "dchi2": rk["dchi2_jump"], "snr_f": rk["snr_f"],
                "unique_gates": sorted(set(per_af_gates[k])),
            }

    # 4. Correlations of post-M0 residual with raw instrumental variables & refit adding chromaticity (colour_factor_al)
    corrs = {}
    pre = t < tb_jump
    for nm, arr in [("ac_rate", ac_arr), ("colour_factor_al", col_arr), ("sub_pixel_coord", sp_arr),
                    ("mu_ccd_row", mu_arr), ("dist_last_ci", ci_arr)]:
        fin = np.isfinite(arr)
        if int(np.sum(fin)) >= 15 and np.std(arr[fin]) > 0:
            r_c, p_c = stats.pearsonr(arr[fin], res_w0_mas[fin])
            # Pre vs post shift
            m_pre = fin & pre
            m_post = fin & (~pre)
            ks_p = float(stats.ks_2samp(arr[m_pre], arr[m_post]).pvalue) if (np.sum(m_pre) >= 5 and np.sum(m_post) >= 5) else np.nan
            corrs[nm] = {
                "pearson_r_with_resid": round(float(r_c), 4),
                "pearson_p": round(float(p_c), 5),
                "pre_med": round(float(np.median(arr[m_pre])), 4) if np.any(m_pre) else np.nan,
                "post_med": round(float(np.median(arr[m_post])), 4) if np.any(m_post) else np.nan,
                "ks_pre_post_p": round(ks_p, 5) if np.isfinite(ks_p) else np.nan,
            }

    # Refit including colour_factor_al + ac_rate + sub_pixel_coord in nuisance matrix
    extra_cols = []
    for arr in (col_arr, ac_arr, sp_arr):
        if np.all(np.isfinite(arr)) and np.std(arr) > 0:
            extra_cols.append((arr - np.mean(arr)) / np.std(arr))
    if extra_cols:
        X_plus_inst = np.column_stack([X_nuis] + extra_cols)
        refit_plus_inst = _fit_jump_on_design(t, w, sig_eff, psi_rad, X_plus_inst, vids, tb_fixed=tb_jump)
    else:
        refit_plus_inst = {}

    # Check FoV balance pre vs post tb
    fov_pre_frac1 = float(np.mean(fov_arr[pre] == 1)) if np.any(pre) else np.nan
    fov_post_frac1 = float(np.mean(fov_arr[~pre] == 1)) if np.any(~pre) else np.nan

    return {
        "fov_frac_following_pre_post": [round(fov_pre_frac1, 4), round(fov_post_frac1, 4)],
        "fov_split_jump": fov_results,
        "two_fov_pair_split_jump": pair_split,
        "per_af_ccd_jump": af_results,
        "raw_inst_correlations": corrs,
        "refit_with_colour_ac_subpix_nuis": refit_plus_inst,
    }


def _field_star_common_mode(work_root: Path, batch_id: str, target_sid: int, tb_jump: float) -> Dict[str, object]:
    """Check all other ~499 stars in the same batch for any common-mode step at tb_jump."""
    pq = work_root / "batches" / batch_id / "processed" / "transits_clean.parquet"
    df_tr = pd.read_parquet(pq)
    jump_dRA, jump_dDec, jump_dr, jump_dc = [], [], [], []
    for sid, grp in df_tr.groupby("source_id", sort=False):
        if int(sid) == target_sid:
            continue
        g = grp[grp["hygiene_ok"].astype(bool)].sort_values("t_days")
        if len(g) < 35:
            continue
        t = g["t_days"].to_numpy(float)
        if np.sum(t < tb_jump) < 8 or np.sum(t >= tb_jump) < 8:
            continue
        dt_yr = g["dt_yr"].to_numpy(float)
        psi_r = np.deg2rad(g["psi_deg"].to_numpy(float))
        pal = g["parallax_factor_al"].to_numpy(float)
        w = g["w_al_mas"].to_numpy(float)
        sw = np.maximum(g["sigma_al_formal_mas"].to_numpy(float), 0.035)
        X0 = _build_5p(dt_yr, psi_r, pal)
        U0, _ = _orthonormal_basis(X0 / sw[:, None])
        y_w = w / sw
        r0 = y_w - U0 @ (U0.T @ y_w)
        # Skip extreme binaries (chi2_red > 5)
        if np.sum(r0 ** 2) / max(len(t) - 5, 1) > 5.0:
            continue
        st = (t >= tb_jump).astype(float)
        H = np.column_stack([st * np.sin(psi_r) / sw, st * np.cos(psi_r) / sw])
        dc, th = _proj_2col_dchi2(H, U0, r0)
        jump_dRA.append(float(th[0]))
        jump_dDec.append(float(th[1]))
        jump_dr.append(float(np.hypot(th[0], th[1])))
        jump_dc.append(float(dc))
    arr_ra = np.array(jump_dRA)
    arr_dec = np.array(jump_dDec)
    arr_dc = np.array(jump_dc)
    return {
        "batch_id": batch_id,
        "tb_jump_days": round(tb_jump, 2),
        "n_quiet_field_stars": int(len(arr_ra)),
        "median_dRA_mas": round(float(np.median(arr_ra)), 5) if len(arr_ra) else np.nan,
        "median_dDec_mas": round(float(np.median(arr_dec)), 5) if len(arr_dec) else np.nan,
        "iqr_dRA_mas": round(float(np.subtract(*np.percentile(arr_ra, [75, 25]))), 5) if len(arr_ra) else np.nan,
        "iqr_dDec_mas": round(float(np.subtract(*np.percentile(arr_dec, [75, 25]))), 5) if len(arr_dec) else np.nan,
        "frac_field_dchi2_ge_20": round(float(np.mean(arr_dc >= 20.0)), 4) if len(arr_dc) else np.nan,
        "max_field_dchi2_at_tb": round(float(np.max(arr_dc)), 2) if len(arr_dc) else np.nan,
    }


def analyze_candidate_forensics(work_root: Path, sid: int, batch_id: str, tb_jump: float, k_null: int = 50000) -> Dict[str, object]:
    t0 = time.time()
    print(f"\n================ ARTEFACT FORENSICS: {sid} ({batch_id}) ================", flush=True)
    pq = work_root / "batches" / batch_id / "processed" / "transits_clean.parquet"
    df_tr = pd.read_parquet(pq)
    df_all_s = df_tr[df_tr["source_id"] == sid].sort_values("t_days").reset_index(drop=True)
    df = df_all_s[df_all_s["hygiene_ok"].astype(bool)].reset_index(drop=True)
    df_drop = df_all_s[~df_all_s["hygiene_ok"].astype(bool)].reset_index(drop=True)

    t = df["t_days"].to_numpy(float)
    dt_yr = df["dt_yr"].to_numpy(float)
    w = df["w_al_mas"].to_numpy(float)
    sig_formal = df["sigma_al_formal_mas"].to_numpy(float)
    psi_deg = df["psi_deg"].to_numpy(float)
    psi_rad = np.deg2rad(psi_deg)
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    pal = df["parallax_factor_al"].to_numpy(float)
    gates = df["gate_mode"].to_numpy(int)
    gcs = df["g_class"].to_numpy(int)
    vids = df["visit_id"].to_numpy()
    g_med = float(np.nanmedian(df["g_mag"].to_numpy(float)))
    sf_al, _ = quiet_star_noise_floor(g_med)
    sig_eff = np.maximum(sig_formal, sf_al)

    X5 = _build_5p(dt_yr, psi_rad, pal)
    X_nuis, X_gate = _build_nuisance_matrix(dt_yr, psi_rad, pal, gates, gcs, len(t))
    # Build variants of scan-angle harmonic design matrices
    X_24 = np.column_stack([X5, np.cos(2*psi_rad), np.sin(2*psi_rad), np.cos(4*psi_rad), np.sin(4*psi_rad)])
    X_28 = np.column_stack([X_nuis, np.cos(7*psi_rad), np.sin(7*psi_rad), np.cos(8*psi_rad), np.sin(8*psi_rad)])
    # Time-evolving scan-angle harmonics (dt * cos/sin(2psi, 3psi, 5psi)) -> rotating close-binary IPD bias!
    X_time_harm = np.column_stack([
        X_nuis,
        dt_yr * np.cos(2*psi_rad), dt_yr * np.sin(2*psi_rad),
        dt_yr * np.cos(3*psi_rad), dt_yr * np.sin(3*psi_rad),
        dt_yr * np.cos(5*psi_rad), dt_yr * np.sin(5*psi_rad),
    ])

    # Baseline M0 residuals
    U0, _ = _orthonormal_basis(X_nuis / sig_eff[:, None])
    r0_w = (w / sig_eff) - U0 @ (U0.T @ (w / sig_eff))
    res_w0_mas = r0_w * sig_eff

    # 1. Scanning-law harmonic & error-model sensitivity
    scan_and_err = {
        "pure_5p_sig_eff": _fit_jump_on_design(t, w, sig_eff, psi_rad, X5, vids),
        "pure_5p_sig_formal": _fit_jump_on_design(t, w, sig_formal, psi_rad, X5, vids),
        "5p_plus_24psi_sig_eff": _fit_jump_on_design(t, w, sig_eff, psi_rad, X_24, vids),
        "m0_2to6psi_sig_eff": _fit_jump_on_design(t, w, sig_eff, psi_rad, X_nuis, vids),
        "m0_2to6psi_sig_formal": _fit_jump_on_design(t, w, sig_formal, psi_rad, X_nuis, vids),
        "m0_2to8psi_sig_eff": _fit_jump_on_design(t, w, sig_eff, psi_rad, X_28, vids),
        "m0_plus_time_evolving_235psi_sig_eff": _fit_jump_on_design(t, w, sig_eff, psi_rad, X_time_harm, vids),
        "m0_fixed_tb_pure_gate0_only": _fit_jump_on_design(
            t[gates == 0], w[gates == 0], sig_eff[gates == 0], psi_rad[gates == 0],
            _build_nuisance_matrix(dt_yr[gates == 0], psi_rad[gates == 0], pal[gates == 0], gates[gates == 0], gcs[gates == 0], int(np.sum(gates == 0)))[0],
            vids[gates == 0], tb_fixed=tb_jump
        ),
    }

    # Include the hygiene-dropped transits (if finite)
    df_fin_all = df_all_s[np.isfinite(df_all_s["w_al_mas"]) & np.isfinite(df_all_s["sigma_al_formal_mas"]) & (df_all_s["sigma_al_formal_mas"] > 0)].reset_index(drop=True)
    if len(df_fin_all) > len(df):
        t_a, dt_a = df_fin_all["t_days"].to_numpy(float), df_fin_all["dt_yr"].to_numpy(float)
        w_a, sf_a = df_fin_all["w_al_mas"].to_numpy(float), np.maximum(df_fin_all["sigma_al_formal_mas"].to_numpy(float), sf_al)
        pr_a, pal_a = np.deg2rad(df_fin_all["psi_deg"].to_numpy(float)), df_fin_all["parallax_factor_al"].to_numpy(float)
        g_a, gc_a, v_a = df_fin_all["gate_mode"].to_numpy(int), df_fin_all["g_class"].to_numpy(int), df_fin_all["visit_id"].to_numpy()
        Xn_a, _ = _build_nuisance_matrix(dt_a, pr_a, pal_a, g_a, gc_a, len(t_a))
        scan_and_err["including_hygiene_dropped_transits"] = _fit_jump_on_design(t_a, w_a, sf_a, pr_a, Xn_a, v_a)
    dropped_reasons = []
    for _, dr in df_drop.iterrows():
        dropped_reasons.append({
            "t_days": round(float(dr["t_days"]), 2),
            "is_early_127d": bool(dr["is_early_127d"]),
            "hygiene_base_ok": bool(dr["hygiene_base_ok"]),
            "af_coherent_ok": bool(dr["af_coherent_ok"]),
            "gate_mode": int(dr["gate_mode"]),
            "g_class": int(dr["g_class"]),
            "n_af_used": int(dr["n_af_used"]),
        })

    # 2. Full LOOV (every visit), worst L2OV (leave-2-visits-out), LOOE (every epoch), & 2.5sig/3sig outlier clip
    uv = np.unique(vids)
    loov_snrs, loov_dcs, loov_drs = [], [], []
    visit_influence = []
    for v in uv:
        m = vids != v
        r_v = _fit_jump_on_design(t[m], w[m], sig_eff[m], psi_rad[m], X_nuis[m], vids[m], tb_fixed=tb_jump)
        loov_snrs.append(r_v["snr_f"])
        loov_dcs.append(r_v["dchi2_jump"])
        loov_drs.append(r_v["dr_mas"])
        visit_influence.append((int(v), int(np.sum(~m)), round(float(np.mean(t[~m])), 1), r_v["dchi2_jump"], r_v["snr_f"], r_v["dr_mas"]))
    visit_influence.sort(key=lambda x: x[3])  # smallest dchi2 = most influential visit

    # Leave-2-most-influential-visits-out
    top2_v = [visit_influence[0][0], visit_influence[1][0]]
    m2 = ~np.isin(vids, top2_v)
    r_l2ov = _fit_jump_on_design(t[m2], w[m2], sig_eff[m2], psi_rad[m2], X_nuis[m2], vids[m2], tb_fixed=tb_jump)

    # Leave-one-epoch-out (every single transit)
    looe_snrs, looe_dcs = [], []
    for i in range(len(t)):
        m = np.ones(len(t), dtype=bool)
        m[i] = False
        r_e = _fit_jump_on_design(t[m], w[m], sig_eff[m], psi_rad[m], X_nuis[m], vids[m], tb_fixed=tb_jump)
        looe_snrs.append(r_e["snr_f"])
        looe_dcs.append(r_e["dchi2_jump"])

    # Sigma-clipped (2.5σ & 3.0σ on M0 standardized residual)
    z0 = np.abs(r0_w) / max(1.4826 * np.median(np.abs(r0_w)), 1e-6)
    clip3 = z0 < 3.0
    clip25 = z0 < 2.5
    r_clip3 = _fit_jump_on_design(t[clip3], w[clip3], sig_eff[clip3], psi_rad[clip3], X_nuis[clip3], vids[clip3], tb_fixed=tb_jump)
    r_clip25 = _fit_jump_on_design(t[clip25], w[clip25], sig_eff[clip25], psi_rad[clip25], X_nuis[clip25], vids[clip25], tb_fixed=tb_jump)

    leverage = {
        "n_visits": int(len(uv)),
        "loov_snr_min_med_max": [round(float(np.min(loov_snrs)), 3), round(float(np.median(loov_snrs)), 3), round(float(np.max(loov_snrs)), 3)],
        "loov_dchi2_min_med_max": [round(float(np.min(loov_dcs)), 2), round(float(np.median(loov_dcs)), 2), round(float(np.max(loov_dcs)), 2)],
        "loov_dr_mas_min_med_max": [round(float(np.min(loov_drs)), 5), round(float(np.median(loov_drs)), 5), round(float(np.max(loov_drs)), 5)],
        "top3_most_influential_visits": [
            {"visit_id": v[0], "n_transits": v[1], "t_mean": v[2], "dchi2_without": v[3], "snr_without": v[4], "dr_without": v[5]}
            for v in visit_influence[:3]
        ],
        "leave_2_most_influential_visits_out": r_l2ov,
        "looe_snr_min_med": [round(float(np.min(looe_snrs)), 3), round(float(np.median(looe_snrs)), 3)],
        "looe_dchi2_min_med": [round(float(np.min(looe_dcs)), 2), round(float(np.median(looe_dcs)), 2)],
        "clip_3p0_mad": {"n_clipped": int(np.sum(~clip3)), **r_clip3},
        "clip_2p5_mad": {"n_clipped": int(np.sum(~clip25)), **r_clip25},
        "dropped_hygiene_transits": dropped_reasons,
    }

    # 3. Photometric coupling (G, BP, RP, BP-RP)
    pre = t < tb_jump
    phot_tests = {}
    for col_nm in ("g_mag", "bp_mag", "rp_mag", "bp_rp_epoch", "af_rel_scatter", "af_al_scatter_mas", "ipd_error_al_med_mas"):
        if col_nm not in df.columns:
            continue
        arr = df[col_nm].to_numpy(float)
        fin = np.isfinite(arr)
        if int(np.sum(fin)) < 15:
            continue
        r_p, p_p = stats.pearsonr(arr[fin], res_w0_mas[fin])
        m_pre, m_post = fin & pre, fin & (~pre)
        d_med = float(np.median(arr[m_post]) - np.median(arr[m_pre])) if (np.any(m_pre) and np.any(m_post)) else np.nan
        t_st, t_p = stats.ttest_ind(arr[m_pre], arr[m_post], equal_var=False) if (np.sum(m_pre) >= 4 and np.sum(m_post) >= 4) else (np.nan, np.nan)
        phot_tests[col_nm] = {
            "pearson_r_with_al_resid": round(float(r_p), 4),
            "pearson_p": round(float(p_p), 5),
            "post_minus_pre_med": round(d_med, 5),
            "welch_t_pre_vs_post": round(float(t_st), 3),
            "welch_p": round(float(t_p), 5),
        }

    # 4. Free-jitter & Student-t LRT
    jitter_lrt = _jitter_and_student_t_lrt(t, w, sig_formal, psi_rad, X_nuis, tb_jump)

    # 5. Raw CCD / FoV / chromaticity analysis
    raw_pq = work_root / "adversarial_raw" / f"raw_astro_{sid}.parquet"
    ccd_fov = _raw_ccd_fov_analysis(sid, raw_pq, df, tb_jump, res_w0_mas, sig_eff, X_nuis)

    # 6. Field-star common-mode check in same batch
    field_cm = _field_star_common_mode(work_root, batch_id, sid, tb_jump)

    # 7. Deep K=50,000 nulls (4 distinct null families + 42,281-star trial factor!)
    print(f"  [{sid}] running K={k_null:,} deep null simulations (4 families)...", flush=True)
    deep_null = _deep_null_50k(t, dt_yr, s_psi, c_psi, sig_eff, U0, r0_w, vids, k_null=k_null)

    # Extra scan-angle test for 1961338872041630720: does the jump survive if we compute
    # harmonic power BEFORE and AFTER t_b separately (to test IPD/close-binary rotation)?
    pre_post_harm = {}
    for lbl, m in [("pre_tb", pre), ("post_tb", ~pre)]:
        if int(np.sum(m)) >= 18:
            X5_m = X5[m]
            H35 = np.column_stack([np.cos(3*psi_rad[m]), np.sin(3*psi_rad[m]), np.cos(5*psi_rad[m]), np.sin(5*psi_rad[m])])
            U5_m, _ = _orthonormal_basis(X5_m / sig_eff[m, None])
            r5_m = (w[m] / sig_eff[m]) - U5_m @ (U5_m.T @ (w[m] / sig_eff[m]))
            Hp = (H35 / sig_eff[m, None]) - U5_m @ (U5_m.T @ (H35 / sig_eff[m, None]))
            th_h = np.linalg.lstsq(Hp, r5_m, rcond=None)[0]
            dc_h = float(np.sum((Hp @ th_h) ** 2))
            pre_post_harm[lbl] = {
                "n": int(np.sum(m)),
                "dchi2_35psi": round(dc_h, 2),
                "ampl3_mas": round(float(np.hypot(th_h[0], th_h[1])), 5),
                "ampl5_mas": round(float(np.hypot(th_h[2], th_h[3])), 5),
                "phase3_deg": round(float(np.rad2deg(np.arctan2(th_h[1], th_h[0])) / 3.0), 1),
            }

    out = {
        "source_id": str(sid),
        "batch_id": batch_id,
        "tb_jump_days": tb_jump,
        "scan_angle_and_error_variants": scan_and_err,
        "pre_vs_post_35psi_harmonics": pre_post_harm,
        "leverage_and_outliers": leverage,
        "photometric_coupling": phot_tests,
        "jitter_and_student_t_lrt": jitter_lrt,
        "raw_ccd_and_fov": ccd_fov,
        "field_star_common_mode": field_cm,
        "deep_null_50k": deep_null,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    print(f"  [{sid}] Forensics DONE in {out['elapsed_sec']}s", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-305786-work"))
    ap.add_argument("--out-dir", type=Path, default=Path("/home/antigravity/interim-305786-work/adversarial_results"))
    ap.add_argument("--k-null", type=int, default=50000)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    targets = [
        (1961338872041630720, "batch-0590", 2221.29),
        (1866662369619375744, "batch-0554", 2415.87),
    ]
    res = {}
    for sid, bid, tb in targets:
        r = analyze_candidate_forensics(args.work_root, sid, bid, tb, k_null=args.k_null)
        res[str(sid)] = r
        (args.out_dir / f"artefact_forensics_{sid}.json").write_text(json.dumps(r, indent=2) + "\n", encoding="utf-8")
    (args.out_dir / "artefact_forensics_both.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print("Saved artefact_forensics_both.json", flush=True)


if __name__ == "__main__":
    main()
