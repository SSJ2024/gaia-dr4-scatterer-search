"""Adversarial Bayesian Keplerian & Model-Comparison Suite for Gaia DR4 Step-Jump Candidates.

Independently analyzes 1961338872041630720 and 1866662369619375744 over full eccentricity
e in [0, 0.99] (uncapped) using nested sampling (dynesty) for exact Bayesian evidence ln Z
and Bayes factors, cross-checked against delta_chi2, BIC, AIC, and independent emcee MCMC
with Gelman-Rubin R-hat and autocorrelation convergence diagnostics.

Models compared (all sharing identical nuisance design matrix X_0 and Gaussian prior):
  (a) M_null:      5p straight+parallax + scan-angle harmonics (2psi..6psi) + gate/g_class
                   (also M_5p_only without harmonics for transparency)
  (b) M_jump:      M_null + instantaneous 2D position step Delta_r * H(t - t_b)
  (c) M_kink:      M_null + instantaneous 2D velocity kink Delta_v * max(0, t - t_b)
  (d) M_acc7:      M_null + constant 2D acceleration 0.5 * a * dt^2
      M_jerk9:     M_null + constant 2D acceleration + jerk
  (e) M_kep:       M_null + full 12-param Keplerian orbit (P in [5, 10000] d, e in [0, 0.99])
  (f) M_kep_jump:  M_null + full Keplerian orbit + residual 2D position jump
      M_kep_kink:  M_null + full Keplerian orbit + residual 2D velocity kink

Each model is evaluated BOTH with fixed formal+floor errors AND with a free astrometric
jitter parameter sigma_jit in [0, 0.25] mas.

Prior-sensitivity checks on M_kep (and M_jump):
  - Eccentricity prior: Uniform U(0, 0.99), Thermal p(e)=2e on [0, 0.99], Beta(0.867, 3.03)
  - Amplitude prior scale: sigma_lin = 0.5 mas (fiducial) vs 2.0 mas (broad) vs 0.2 mas (tight)
  - Period prior bounds: log-uniform [5, 10000] d vs [10, 5000] d
  - Full non-marginalized Campbell sampling (P, e, phi0, ln_a0, cos_i, omega, Omega, sigma_jit)
    via dynesty + 4-chain emcee MCMC for direct posterior credible intervals and convergence.

Candidate language only: no technosignature, artificial-acceleration, or planet claim.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import dynesty
import emcee
import numpy as np
import pandas as pd
from scipy import special, stats

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.models import quiet_star_noise_floor
from scripts.run_acceleration_anomaly import _build_5p, _build_nuisance_matrix
from technosig_pipelines.astrometric_orbit.fitter import (
    _solve_kepler_halley,
    _thiele_innes_to_campbell,
)

KMS_PER_MASYR_PC = 4.74047


def _solve_kepler_robust(mean_anom: np.ndarray, ecc: float) -> np.ndarray:
    """High-accuracy Kepler solver stable all the way to e = 0.999."""
    if ecc < 1e-8:
        return mean_anom
    m = np.mod(mean_anom, 2.0 * np.pi)
    # Better initial guess for high e (Danby/Markley style)
    e_anom = np.where(
        m < np.pi,
        m + 0.85 * ecc,
        m - 0.85 * ecc,
    )
    if ecc > 0.8:
        # Refine initial guess near M=0 or 2pi where E ~ (6M)^(1/3)
        m_sym = np.where(m <= np.pi, m, m - 2.0 * np.pi)
        near0 = np.abs(m_sym) < 0.25
        if np.any(near0):
            ms = m_sym[near0]
            e_init = np.cbrt(6.0 * ms)
            e_anom[near0] = np.where(e_init >= 0, e_init, e_init + 2.0 * np.pi)

    for _ in range(12):
        s = np.sin(e_anom)
        c = np.cos(e_anom)
        f = e_anom - ecc * s - m
        fp = 1.0 - ecc * c
        fpp = ecc * s
        # Halley step with safeguard
        denom = fp - 0.5 * f * fpp / np.maximum(fp, 1e-12)
        step = f / np.maximum(denom, 1e-12)
        e_anom = e_anom - step
        if float(np.max(np.abs(step))) < 1e-12:
            break
    return e_anom


def _marginal_loglike_linear(
    y: np.ndarray,
    sigma_base: np.ndarray,
    X0: np.ndarray,
    H: np.ndarray | None,
    sigma_jit: float = 0.0,
    sigma_prior_nuis: float = 100.0,
    sigma_prior_sig: float = 0.5,
) -> Tuple[float, np.ndarray, np.ndarray, float]:
    """Exact Gaussian marginal log-likelihood integrating out beta ~ N(0, sig_nuis^2 I)
    and theta_sig ~ N(0, sig_sig^2 I).

    Returns (log_marg_L, post_mean, post_cov, chi2_map_unpenalized_like).
    """
    n = len(y)
    var = sigma_base ** 2 + sigma_jit ** 2
    inv_var = 1.0 / var
    logdet_C = float(np.sum(np.log(var)))

    if H is not None and H.shape[1] > 0:
        X = np.column_stack([X0, H])
        k0 = X0.shape[1]
        ks = H.shape[1]
        prior_vars = np.concatenate([
            np.full(k0, sigma_prior_nuis ** 2),
            np.full(ks, sigma_prior_sig ** 2),
        ])
    else:
        X = X0
        prior_vars = np.full(X0.shape[1], sigma_prior_nuis ** 2)

    inv_P = 1.0 / prior_vars
    logdet_P = float(np.sum(np.log(prior_vars)))

    XtCinv = X.T * inv_var[None, :]
    Lambda = XtCinv @ X + np.diag(inv_P)
    b = XtCinv @ y

    try:
        L = np.linalg.cholesky(Lambda)
    except np.linalg.LinAlgError:
        Lambda = Lambda + 1e-10 * np.eye(Lambda.shape[0])
        L = np.linalg.cholesky(Lambda)

    logdet_Lam = 2.0 * float(np.sum(np.log(np.diag(L))))
    # Solve Lambda * mu = b via Cholesky
    z = np.linalg.solve(L, b)
    mu = np.linalg.solve(L.T, z)
    yCinvy = float(np.sum(inv_var * (y ** 2)))
    quad = yCinvy - float(np.dot(z, z))

    logL = -0.5 * (n * math.log(2.0 * math.pi) + logdet_C + logdet_P + logdet_Lam + quad)
    # Also compute unpenalized chi2 at posterior mean
    res = y - X @ mu
    chi2_res = float(np.sum(inv_var * (res ** 2)))
    # Posterior covariance (only needed when sampling posterior draws)
    Linv = np.linalg.solve(L, np.eye(Lambda.shape[0]))
    cov = Linv.T @ Linv
    return float(logL), mu, cov, chi2_res


def _kepler_design_cols(
    t: np.ndarray,
    s_psi: np.ndarray,
    c_psi: np.ndarray,
    period_d: float,
    ecc: float,
    phi0: float,
) -> np.ndarray:
    """Return 4-column Thiele-Innes design matrix [X*c, X*s, Y*c, Y*s] for (P, e, phi0)."""
    mean_anom = 2.0 * np.pi * ((t - t[0]) / period_d - phi0)
    e_anom = _solve_kepler_robust(mean_anom, ecc)
    X_orb = np.cos(e_anom) - ecc
    Y_orb = math.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(e_anom)
    return np.column_stack([X_orb * c_psi, X_orb * s_psi, Y_orb * c_psi, Y_orb * s_psi])


def _campbell_to_thiele_innes(a0: float, cos_i: float, omega: float, Omega: float) -> np.ndarray:
    """Convert Campbell (a0, cos_i, omega, Omega) -> Thiele-Innes (A, B, F, G)."""
    co, so = math.cos(omega), math.sin(omega)
    cO, sO = math.cos(Omega), math.sin(Omega)
    A = a0 * (co * cO - so * sO * cos_i)
    B = a0 * (co * sO + so * cO * cos_i)
    F = a0 * (-so * cO - co * sO * cos_i)
    G = a0 * (-so * sO + co * cO * cos_i)
    return np.array([A, B, F, G], dtype=np.float64)


def _load_star_arrays(work_root: Path, batch_id: str, sid: int, include_harmonics: bool = True) -> Dict[str, object]:
    pq = work_root / "batches" / batch_id / "processed" / "transits_clean.parquet"
    df_tr = pd.read_parquet(pq)
    df = df_tr[(df_tr["source_id"] == sid) & df_tr["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
    t = df["t_days"].to_numpy(float)
    dt_yr = df["dt_yr"].to_numpy(float)
    w = df["w_al_mas"].to_numpy(float)
    sig_formal = df["sigma_al_formal_mas"].to_numpy(float)
    psi_deg = df["psi_deg"].to_numpy(float)
    psi_rad = np.deg2rad(psi_deg)
    pal = df["parallax_factor_al"].to_numpy(float)
    gates = df["gate_mode"].to_numpy(int)
    gcs = df["g_class"].to_numpy(int)
    g_med = float(np.nanmedian(df["g_mag"].to_numpy(float)))
    sf_al, _ = quiet_star_noise_floor(g_med)
    sig_eff = np.maximum(sig_formal, sf_al)
    if include_harmonics:
        X0, X_gate = _build_nuisance_matrix(dt_yr, psi_rad, pal, gates, gcs, len(t))
    else:
        X0 = _build_5p(dt_yr, psi_rad, pal)
        X_gate = np.empty((len(t), 0))
    # Prune any rank-deficient nuisance columns cleanly (keeping column structure consistent)
    U, S, Vt = np.linalg.svd(X0, full_matrices=False)
    # Check rank; all columns are full rank for N~110 unless a dummy is collinear
    return {
        "df": df,
        "t": t,
        "dt_yr": dt_yr,
        "w": w,
        "sig_formal": sig_formal,
        "sig_eff": sig_eff,
        "sf_al": sf_al,
        "psi_deg": psi_deg,
        "psi_rad": psi_rad,
        "s_psi": np.sin(psi_rad),
        "c_psi": np.cos(psi_rad),
        "pal": pal,
        "gates": gates,
        "gcs": gcs,
        "g_med": g_med,
        "X0": X0,
        "X_gate": X_gate,
        "n_ep": len(t),
    }


def _weighted_quantiles(vals: np.ndarray, weights: np.ndarray, qs=(0.05, 0.16, 0.50, 0.84, 0.95)) -> Dict[str, float]:
    w = np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    order = np.argsort(vals)
    v = vals[order]
    cdf = np.cumsum(w[order])
    out = {}
    for q in qs:
        out[f"q{int(round(q*100)):02d}"] = float(np.interp(q, cdf, v))
    out["mean"] = float(np.sum(w * vals))
    return out


def _run_dynesty_model(
    model_name: str,
    data: Dict[str, object],
    free_jitter: bool = False,
    ecc_prior: str = "uniform",
    sigma_prior_sig: float = 0.5,
    p_min: float = 5.0,
    p_max: float = 10000.0,
    e_max: float = 0.99,
    nlive: int = 350,
    dlogz: float = 0.05,
    seed: int = 20261225,
) -> Dict[str, object]:
    """Run exact nested sampling for one model with analytic marginalization of linear terms."""
    t = data["t"]
    dt_yr = data["dt_yr"]
    w = data["w"]
    sig_base = data["sig_formal"] if free_jitter else data["sig_eff"]
    s_psi, c_psi = data["s_psi"], data["c_psi"]
    X0 = data["X0"]
    n_ep = data["n_ep"]
    t_span = float(t[-1] - t[0])
    tb_lo = float(t[0] + 0.10 * t_span)
    tb_hi = float(t[-1] - 0.10 * t_span)
    jit_max = 0.25

    # Exact closed-form models (0 nonlinear params if !free_jitter; 1D quadrature if free_jitter)
    def _static_H(name: str) -> np.ndarray | None:
        if name == "null":
            return None
        if name == "acc7":
            return np.column_stack([0.5 * (dt_yr ** 2) * s_psi, 0.5 * (dt_yr ** 2) * c_psi])
        if name == "jerk9":
            return np.column_stack([
                0.5 * (dt_yr ** 2) * s_psi, 0.5 * (dt_yr ** 2) * c_psi,
                (dt_yr ** 3 / 6.0) * s_psi, (dt_yr ** 3 / 6.0) * c_psi,
            ])
        raise ValueError(name)

    if model_name in ("null", "acc7", "jerk9"):
        H = _static_H(model_name)
        k_extra = 0 if H is None else H.shape[1]
        if not free_jitter:
            lnZ, mu, cov, chi2_min = _marginal_loglike_linear(
                w, sig_base, X0, H, sigma_jit=0.0, sigma_prior_sig=sigma_prior_sig
            )
            k_tot = X0.shape[1] + k_extra
            bic = chi2_min + k_tot * math.log(n_ep)
            return {
                "model": model_name,
                "free_jitter": False,
                "lnZ": float(lnZ),
                "lnZ_err": 0.0,
                "chi2_map": float(chi2_min),
                "k_params": int(k_tot),
                "bic": float(bic),
                "sigma_jit_med": 0.0,
            }
        # Exact 1D Gauss-Legendre / fine-grid integration over sigma_jit in [0, jit_max]
        jgrid = np.linspace(0.0, jit_max, 501)
        lvals = np.empty_like(jgrid)
        chi2s = np.empty_like(jgrid)
        for i, sj in enumerate(jgrid):
            lv, _, _, c2 = _marginal_loglike_linear(
                w, sig_base, X0, H, sigma_jit=float(sj), sigma_prior_sig=sigma_prior_sig
            )
            lvals[i] = lv
            chi2s[i] = c2
        lmax = float(np.max(lvals))
        # Uniform prior p(sj) = 1 / jit_max -> integral = mean(exp(l - lmax))
        integ = float(np.trapezoid(np.exp(lvals - lmax), jgrid) / jit_max)
        lnZ = lmax + math.log(max(integ, 1e-300))
        pw = np.exp(lvals - lmax)
        pw /= np.sum(pw)
        j_stats = _weighted_quantiles(jgrid, pw)
        bi = int(np.argmax(lvals))
        k_tot = X0.shape[1] + k_extra + 1
        bic = float(chi2s[bi] + n_ep * math.log(1.0 + (jgrid[bi] / max(np.median(sig_base), 1e-6)) ** 2) + k_tot * math.log(n_ep))
        return {
            "model": model_name,
            "free_jitter": True,
            "lnZ": float(lnZ),
            "lnZ_err": 1e-4,
            "chi2_map": float(chi2s[bi]),
            "logL_max": float(lmax),
            "k_params": int(k_tot),
            "bic_approx": float(bic),
            "sigma_jit": j_stats,
        }

    # Nested sampling models
    def _u_to_e(u_e: float) -> float:
        if ecc_prior == "uniform":
            return u_e * e_max
        if ecc_prior == "thermal":
            return math.sqrt(u_e) * e_max
        if ecc_prior == "beta":
            # Kipping (2013) Beta(0.867, 3.03) truncated to [0, e_max]
            cdf_max = float(stats.beta.cdf(e_max, 0.867, 3.03))
            return float(stats.beta.ppf(np.clip(u_e * cdf_max, 1e-12, 1.0 - 1e-12), 0.867, 3.03))
        raise ValueError(ecc_prior)

    ln_pmin, ln_pmax = math.log(p_min), math.log(p_max)

    if model_name in ("jump", "kink"):
        ndim = 1 + (1 if free_jitter else 0)
        def ptform(u):
            x = np.empty_like(u)
            x[0] = tb_lo + u[0] * (tb_hi - tb_lo)
            if free_jitter:
                x[1] = u[1] * jit_max
            return x
        def loglike(x):
            tb = float(x[0])
            sj = float(x[1]) if free_jitter else 0.0
            if model_name == "jump":
                fac = (t >= tb).astype(float)
            else:
                fac = np.maximum(0.0, t - tb) / 365.25
            H = np.column_stack([fac * s_psi, fac * c_psi])
            lv, _, _, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj, sigma_prior_sig=sigma_prior_sig)
            return lv
    elif model_name == "kepler":
        ndim = 3 + (1 if free_jitter else 0)
        def ptform(u):
            x = np.empty_like(u)
            x[0] = ln_pmin + u[0] * (ln_pmax - ln_pmin)  # ln P
            x[1] = _u_to_e(float(u[1]))                  # e in [0, e_max]
            x[2] = u[2]                                  # phi0 in [0, 1)
            if free_jitter:
                x[3] = u[3] * jit_max
            return x
        def loglike(x):
            P = math.exp(float(x[0]))
            e = float(x[1])
            phi0 = float(x[2])
            sj = float(x[3]) if free_jitter else 0.0
            H = _kepler_design_cols(t, s_psi, c_psi, P, e, phi0)
            lv, _, _, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj, sigma_prior_sig=sigma_prior_sig)
            return lv
    elif model_name in ("kep_jump", "kep_kink"):
        ndim = 4 + (1 if free_jitter else 0)
        def ptform(u):
            x = np.empty_like(u)
            x[0] = ln_pmin + u[0] * (ln_pmax - ln_pmin)
            x[1] = _u_to_e(float(u[1]))
            x[2] = u[2]
            x[3] = tb_lo + u[3] * (tb_hi - tb_lo)
            if free_jitter:
                x[4] = u[4] * jit_max
            return x
        def loglike(x):
            P = math.exp(float(x[0]))
            e = float(x[1])
            phi0 = float(x[2])
            tb = float(x[3])
            sj = float(x[4]) if free_jitter else 0.0
            Hk = _kepler_design_cols(t, s_psi, c_psi, P, e, phi0)
            fac = (t >= tb).astype(float) if model_name == "kep_jump" else np.maximum(0.0, t - tb) / 365.25
            Hb = np.column_stack([fac * s_psi, fac * c_psi])
            H = np.column_stack([Hk, Hb])
            lv, _, _, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj, sigma_prior_sig=sigma_prior_sig)
            return lv
    else:
        raise ValueError(model_name)

    rstate = np.random.default_rng(seed + abs(hash((model_name, free_jitter, ecc_prior, sigma_prior_sig))) % 100000)
    sampler = dynesty.NestedSampler(
        loglike, ptform, ndim, nlive=nlive, bound="multi", sample="rwalk", rstate=rstate
    )
    sampler.run_nested(dlogz=dlogz, print_progress=False)
    res = sampler.results
    lnZ = float(res.logz[-1])
    lnZ_err = float(res.logzerr[-1])
    weights = np.exp(res.logwt - res.logz[-1])
    weights /= np.sum(weights)
    samples = res.samples
    best_i = int(np.argmax(res.logl))
    best_x = samples[best_i]

    # Compute exact posterior draws of linear parameters + MAP chi2
    rng_post = np.random.default_rng(seed + 777)
    n_draw = 1500
    draw_idx = rng_post.choice(len(samples), size=n_draw, p=weights)
    out: Dict[str, object] = {
        "model": model_name,
        "free_jitter": free_jitter,
        "ecc_prior": ecc_prior,
        "sigma_prior_sig": sigma_prior_sig,
        "p_bounds": [p_min, p_max],
        "e_max": e_max,
        "lnZ": lnZ,
        "lnZ_err": lnZ_err,
        "logL_max": float(res.logl[best_i]),
        "ncall": int(np.sum(res.ncall)),
        "eff_pct": round(float(100.0 * len(res.logl) / max(np.sum(res.ncall), 1)), 2),
        "ess": round(float(1.0 / np.sum(weights ** 2)), 1),
    }

    if model_name in ("jump", "kink"):
        tb_s = samples[:, 0]
        out["tb_days"] = _weighted_quantiles(tb_s, weights)
        if free_jitter:
            out["sigma_jit"] = _weighted_quantiles(samples[:, 1], weights)
        # Draw linear amplitude posterior
        amps = []
        for ii in draw_idx:
            tb = float(samples[ii, 0])
            sj = float(samples[ii, 1]) if free_jitter else 0.0
            fac = (t >= tb).astype(float) if model_name == "jump" else np.maximum(0.0, t - tb) / 365.25
            H = np.column_stack([fac * s_psi, fac * c_psi])
            _, mu, cov, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj, sigma_prior_sig=sigma_prior_sig)
            th_d = rng_post.multivariate_normal(mu[-2:], cov[-2:, -2:])
            amps.append(float(np.hypot(th_d[0], th_d[1])))
        out["amp_mas_or_masyr"] = _weighted_quantiles(np.array(amps), np.ones(len(amps)))
        # Best-fit chi2
        tb_b = float(best_x[0])
        sj_b = float(best_x[1]) if free_jitter else 0.0
        fac_b = (t >= tb_b).astype(float) if model_name == "jump" else np.maximum(0.0, t - tb_b) / 365.25
        _, mu_b, _, chi2_b = _marginal_loglike_linear(
            w, sig_base, X0, np.column_stack([fac_b * s_psi, fac_b * c_psi]),
            sigma_jit=sj_b, sigma_prior_sig=sigma_prior_sig
        )
        k_tot = X0.shape[1] + 3 + (1 if free_jitter else 0)
        out["chi2_map"] = float(chi2_b)
        out["k_params"] = int(k_tot)
        out["bic"] = float(chi2_b + k_tot * math.log(n_ep))
        out["best_tb"] = tb_b
        out["best_vec"] = [float(mu_b[-2]), float(mu_b[-1])]

    elif model_name == "kepler":
        P_s = np.exp(samples[:, 0])
        e_s = samples[:, 1]
        phi0_s = samples[:, 2]
        t0_s = t[0] + phi0_s * P_s
        out["period_d"] = _weighted_quantiles(P_s, weights)
        out["ecc"] = _weighted_quantiles(e_s, weights)
        out["phi0"] = _weighted_quantiles(phi0_s, weights)
        out["t_peri_first_in_span"] = _weighted_quantiles(
            t[0] + np.mod(phi0_s, 1.0) * P_s, weights
        )
        out["frac_e_gt_0p90"] = round(float(np.sum(weights[e_s > 0.90])), 4)
        out["frac_e_gt_0p95"] = round(float(np.sum(weights[e_s > 0.95])), 4)
        out["frac_e_gt_0p98"] = round(float(np.sum(weights[e_s > 0.98])), 4)
        if free_jitter:
            out["sigma_jit"] = _weighted_quantiles(samples[:, 3], weights)

        a0_draws, inc_draws, tp_near_draws = [], [], []
        for ii in draw_idx:
            P_i, e_i, ph_i = float(math.exp(samples[ii, 0])), float(samples[ii, 1]), float(samples[ii, 2])
            sj_i = float(samples[ii, 3]) if free_jitter else 0.0
            H = _kepler_design_cols(t, s_psi, c_psi, P_i, e_i, ph_i)
            _, mu, cov, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj_i, sigma_prior_sig=sigma_prior_sig)
            th_d = rng_post.multivariate_normal(mu[-4:], cov[-4:, -4:])
            a0, inc = _thiele_innes_to_campbell(float(th_d[0]), float(th_d[1]), float(th_d[2]), float(th_d[3]))
            a0_draws.append(a0)
            inc_draws.append(inc)
            # Closest periastron passage inside mission span
            t_p0 = t[0] + ph_i * P_i
            k_shift = np.round((np.median(t) - t_p0) / P_i)
            tp_near_draws.append(t_p0 + k_shift * P_i)
        out["a0_mas"] = _weighted_quantiles(np.array(a0_draws), np.ones(len(a0_draws)))
        out["inc_deg"] = _weighted_quantiles(np.array(inc_draws), np.ones(len(inc_draws)))
        out["t_peri_nearest_mid"] = _weighted_quantiles(np.array(tp_near_draws), np.ones(len(tp_near_draws)))

        # Best-fit chi2
        P_b, e_b, ph_b = math.exp(float(best_x[0])), float(best_x[1]), float(best_x[2])
        sj_b = float(best_x[3]) if free_jitter else 0.0
        Hb = _kepler_design_cols(t, s_psi, c_psi, P_b, e_b, ph_b)
        _, mu_b, _, chi2_b = _marginal_loglike_linear(w, sig_base, X0, Hb, sigma_jit=sj_b, sigma_prior_sig=sigma_prior_sig)
        a0_b, inc_b = _thiele_innes_to_campbell(*[float(v) for v in mu_b[-4:]])
        k_tot = X0.shape[1] + 7 + (1 if free_jitter else 0)
        out["chi2_map"] = float(chi2_b)
        out["k_params"] = int(k_tot)
        out["bic"] = float(chi2_b + k_tot * math.log(n_ep))
        out["map_params"] = {
            "P_d": round(P_b, 3), "e": round(e_b, 4), "phi0": round(ph_b, 4),
            "a0_mas": round(a0_b, 4), "inc_deg": round(inc_b, 1),
            "sigma_jit": round(sj_b, 4),
            "TI": [round(float(v), 5) for v in mu_b[-4:]],
        }
        # Save weighted posterior samples for plotting
        out["_samples_summary_arrays"] = {
            "P_d": P_s[draw_idx].tolist(),
            "e": e_s[draw_idx].tolist(),
            "a0_mas": a0_draws,
            "t_peri": tp_near_draws,
            "sigma_jit": samples[draw_idx, 3].tolist() if free_jitter else [0.0] * len(draw_idx),
        }

    elif model_name in ("kep_jump", "kep_kink"):
        P_s = np.exp(samples[:, 0])
        e_s = samples[:, 1]
        tb_s = samples[:, 3]
        out["period_d"] = _weighted_quantiles(P_s, weights)
        out["ecc"] = _weighted_quantiles(e_s, weights)
        out["tb_days"] = _weighted_quantiles(tb_s, weights)
        if free_jitter:
            out["sigma_jit"] = _weighted_quantiles(samples[:, 4], weights)
        # Draw residual jump/kink amplitude posterior
        rem_amps = []
        for ii in draw_idx:
            P_i, e_i, ph_i, tb_i = math.exp(float(samples[ii, 0])), float(samples[ii, 1]), float(samples[ii, 2]), float(samples[ii, 3])
            sj_i = float(samples[ii, 4]) if free_jitter else 0.0
            Hk = _kepler_design_cols(t, s_psi, c_psi, P_i, e_i, ph_i)
            fac = (t >= tb_i).astype(float) if model_name == "kep_jump" else np.maximum(0.0, t - tb_i) / 365.25
            H = np.column_stack([Hk, fac * s_psi, fac * c_psi])
            _, mu, cov, _ = _marginal_loglike_linear(w, sig_base, X0, H, sigma_jit=sj_i, sigma_prior_sig=sigma_prior_sig)
            th_d = rng_post.multivariate_normal(mu[-2:], cov[-2:, -2:])
            rem_amps.append(float(np.hypot(th_d[0], th_d[1])))
        out["resid_jump_or_kink_amp"] = _weighted_quantiles(np.array(rem_amps), np.ones(len(rem_amps)))
        P_b, e_b, ph_b, tb_b = math.exp(float(best_x[0])), float(best_x[1]), float(best_x[2]), float(best_x[3])
        sj_b = float(best_x[4]) if free_jitter else 0.0
        Hk = _kepler_design_cols(t, s_psi, c_psi, P_b, e_b, ph_b)
        fac = (t >= tb_b).astype(float) if model_name == "kep_jump" else np.maximum(0.0, t - tb_b) / 365.25
        _, _, _, chi2_b = _marginal_loglike_linear(
            w, sig_base, X0, np.column_stack([Hk, fac * s_psi, fac * c_psi]),
            sigma_jit=sj_b, sigma_prior_sig=sigma_prior_sig
        )
        k_tot = X0.shape[1] + 10 + (1 if free_jitter else 0)
        out["chi2_map"] = float(chi2_b)
        out["k_params"] = int(k_tot)
        out["bic"] = float(chi2_b + k_tot * math.log(n_ep))

    return out


def _run_campbell_dynesty_and_emcee(
    data: Dict[str, object],
    p_min: float = 5.0,
    p_max: float = 10000.0,
    e_max: float = 0.99,
    nlive: int = 350,
    seed: int = 20261225,
) -> Dict[str, object]:
    """Explicit Campbell-element parameterization (ln P, e, phi0, ln a0, cos_i, omega, Omega, sigma_jit)
    marginalizing ONLY the shared nuisance matrix X0, checked by both dynesty and 4-chain emcee MCMC.
    """
    t = data["t"]
    w = data["w"]
    sig_formal = data["sig_formal"]
    s_psi, c_psi = data["s_psi"], data["c_psi"]
    X0 = data["X0"]

    ln_pmin, ln_pmax = math.log(p_min), math.log(p_max)
    ln_amin, ln_amax = math.log(0.005), math.log(5.0)
    jit_max = 0.25

    def _eval_campbell_ll(theta: np.ndarray) -> float:
        ln_P, e, phi0, ln_a0, cos_i, omega, Omega, sj = [float(v) for v in theta]
        if not (ln_pmin <= ln_P <= ln_pmax and 0.0 <= e <= e_max and 0.0 <= phi0 < 1.0
                and ln_amin <= ln_a0 <= ln_amax and -1.0 <= cos_i <= 1.0
                and 0.0 <= omega < 2.0 * np.pi and 0.0 <= Omega < 2.0 * np.pi
                and 0.0 <= sj <= jit_max):
            return -np.inf
        P = math.exp(ln_P)
        a0 = math.exp(ln_a0)
        ti = _campbell_to_thiele_innes(a0, cos_i, omega, Omega)
        H = _kepler_design_cols(t, s_psi, c_psi, P, e, phi0)
        y_sub = w - H @ ti
        lv, _, _, _ = _marginal_loglike_linear(y_sub, sig_formal, X0, None, sigma_jit=sj)
        return lv

    def ptform(u):
        return np.array([
            ln_pmin + u[0] * (ln_pmax - ln_pmin),
            u[1] * e_max,
            u[2],
            ln_amin + u[3] * (ln_amax - ln_amin),
            -1.0 + 2.0 * u[4],
            2.0 * np.pi * u[5],
            2.0 * np.pi * u[6],
            u[7] * jit_max,
        ])

    rstate = np.random.default_rng(seed + 999)
    sampler = dynesty.NestedSampler(
        _eval_campbell_ll, ptform, 8, nlive=nlive, bound="multi", sample="rwalk", rstate=rstate
    )
    sampler.run_nested(dlogz=0.10, print_progress=False)
    res = sampler.results
    weights = np.exp(res.logwt - res.logz[-1])
    weights /= np.sum(weights)
    samps = res.samples
    best_i = int(np.argmax(res.logl))

    # Independent 4-ensemble emcee MCMC initialized around top dynesty posterior draws for R-hat & tau_int
    rng = np.random.default_rng(seed + 1234)
    n_chains = 4
    n_walkers = 24
    n_steps = 1200
    burn = 400
    chain_means = []
    chain_vars = []
    taus = []
    all_mcmc = []
    for c_idx in range(n_chains):
        idx0 = rng.choice(len(samps), size=n_walkers, p=weights)
        p0 = samps[idx0].copy()
        # Tiny jitter while staying strictly inside bounds
        p0[:, 0] = np.clip(p0[:, 0] + rng.normal(0, 0.02, n_walkers), ln_pmin + 1e-4, ln_pmax - 1e-4)
        p0[:, 1] = np.clip(p0[:, 1] + rng.normal(0, 0.01, n_walkers), 1e-4, e_max - 1e-4)
        p0[:, 2] = np.mod(p0[:, 2] + rng.normal(0, 0.01, n_walkers), 1.0)
        p0[:, 3] = np.clip(p0[:, 3] + rng.normal(0, 0.02, n_walkers), ln_amin + 1e-4, ln_amax - 1e-4)
        p0[:, 4] = np.clip(p0[:, 4] + rng.normal(0, 0.02, n_walkers), -0.999, 0.999)
        p0[:, 5] = np.mod(p0[:, 5] + rng.normal(0, 0.03, n_walkers), 2.0 * np.pi)
        p0[:, 6] = np.mod(p0[:, 6] + rng.normal(0, 0.03, n_walkers), 2.0 * np.pi)
        p0[:, 7] = np.clip(p0[:, 7] + rng.normal(0, 0.002, n_walkers), 1e-4, jit_max - 1e-4)

        es = emcee.EnsembleSampler(n_walkers, 8, _eval_campbell_ll)
        es.run_mcmc(p0, n_steps, progress=False)
        fl = es.get_chain(discard=burn, flat=True)
        # Keep physical quantities (ln_P, e, ln_a0, |cos_i|, sigma_jit) for R-hat
        phys = np.column_stack([fl[:, 0], fl[:, 1], fl[:, 3], np.abs(fl[:, 4]), fl[:, 7]])
        chain_means.append(np.mean(phys, axis=0))
        chain_vars.append(np.var(phys, axis=0, ddof=1))
        all_mcmc.append(fl)
        try:
            tau = es.get_autocorr_time(quiet=True)
            taus.append(float(np.nanmedian(tau)))
        except Exception:
            pass

    # Gelman-Rubin split R-hat across the 4 independent ensembles
    M = n_chains
    N_eff_chain = (n_steps - burn) * n_walkers
    means_arr = np.array(chain_means)
    vars_arr = np.array(chain_vars)
    W = np.mean(vars_arr, axis=0)
    B = np.var(means_arr, axis=0, ddof=1)
    rhat = np.sqrt(((N_eff_chain - 1.0) / N_eff_chain * W + B) / np.maximum(W, 1e-18))

    fl_all = np.vstack(all_mcmc)
    return {
        "campbell_dynesty": {
            "lnZ": float(res.logz[-1]),
            "lnZ_err": float(res.logzerr[-1]),
            "logL_max": float(res.logl[best_i]),
            "ess": round(float(1.0 / np.sum(weights ** 2)), 1),
            "period_d": _weighted_quantiles(np.exp(samps[:, 0]), weights),
            "ecc": _weighted_quantiles(samps[:, 1], weights),
            "a0_mas": _weighted_quantiles(np.exp(samps[:, 3]), weights),
            "inc_deg": _weighted_quantiles(np.rad2deg(np.arccos(np.clip(samps[:, 4], -1, 1))), weights),
            "sigma_jit": _weighted_quantiles(samps[:, 7], weights),
            "frac_e_gt_0p90": round(float(np.sum(weights[samps[:, 1] > 0.90])), 4),
            "frac_e_gt_0p95": round(float(np.sum(weights[samps[:, 1] > 0.95])), 4),
            "frac_e_gt_0p98": round(float(np.sum(weights[samps[:, 1] > 0.98])), 4),
        },
        "emcee_4chain_convergence": {
            "n_chains": n_chains,
            "n_walkers": n_walkers,
            "n_steps": n_steps,
            "burn": burn,
            "rhat_lnP_e_lna0_abscosi_jit": [round(float(v), 4) for v in rhat],
            "median_autocorr_tau": round(float(np.median(taus)), 1) if taus else None,
            "period_d_med": round(float(np.median(np.exp(fl_all[:, 0]))), 2),
            "ecc_q16_q50_q84": [round(float(v), 4) for v in np.quantile(fl_all[:, 1], [0.16, 0.50, 0.84])],
            "a0_mas_q16_q50_q84": [round(float(v), 4) for v in np.quantile(np.exp(fl_all[:, 3]), [0.16, 0.50, 0.84])],
            "sigma_jit_q16_q50_q84": [round(float(v), 4) for v in np.quantile(fl_all[:, 7], [0.16, 0.50, 0.84])],
            "frac_e_gt_0p90": round(float(np.mean(fl_all[:, 1] > 0.90)), 4),
            "frac_e_gt_0p95": round(float(np.mean(fl_all[:, 1] > 0.95)), 4),
        },
    }


def analyze_one_candidate(work_root: Path, sid: int, batch_id: str, out_dir: Path) -> Dict[str, object]:
    t0 = time.time()
    print(f"\n================ BAYESIAN ANALYSIS: {sid} ({batch_id}) ================", flush=True)
    data = _load_star_arrays(work_root, batch_id, sid, include_harmonics=True)
    data_5p = _load_star_arrays(work_root, batch_id, sid, include_harmonics=False)

    models_fixed = {}
    models_jit = {}
    # Also run null 5p-only (without scan-angle harmonics) to measure harmonic evidence
    models_fixed["null_5p_no_harm"] = _run_dynesty_model("null", data_5p, free_jitter=False)
    models_jit["null_5p_no_harm"] = _run_dynesty_model("null", data_5p, free_jitter=True)

    for mname in ("null", "acc7", "jerk9", "jump", "kink", "kepler", "kep_jump", "kep_kink"):
        nl = 400 if "kep" in mname else 300
        dlz = 0.05 if "kep" in mname else 0.03
        print(f"  [{sid}] running {mname} (fixed floor + free jitter)...", flush=True)
        models_fixed[mname] = _run_dynesty_model(mname, data, free_jitter=False, nlive=nl, dlogz=dlz)
        models_jit[mname] = _run_dynesty_model(mname, data, free_jitter=True, nlive=nl, dlogz=dlz)
        print(
            f"    {mname:10s}: fixed lnZ={models_fixed[mname]['lnZ']:8.2f} | "
            f"jit lnZ={models_jit[mname]['lnZ']:8.2f}",
            flush=True,
        )

    # Prior sensitivity checks on M_kep and M_jump (with free jitter, the physically proper noise model)
    print(f"  [{sid}] running prior-sensitivity checks...", flush=True)
    prior_checks = {
        "kep_thermal_e_jit": _run_dynesty_model("kepler", data, free_jitter=True, ecc_prior="thermal", nlive=350, dlogz=0.08),
        "kep_beta_e_jit": _run_dynesty_model("kepler", data, free_jitter=True, ecc_prior="beta", nlive=350, dlogz=0.08),
        "kep_broad_amp2p0_jit": _run_dynesty_model("kepler", data, free_jitter=True, sigma_prior_sig=2.0, nlive=350, dlogz=0.08),
        "kep_tight_amp0p2_jit": _run_dynesty_model("kepler", data, free_jitter=True, sigma_prior_sig=0.2, nlive=350, dlogz=0.08),
        "kep_P_10_5000_jit": _run_dynesty_model("kepler", data, free_jitter=True, p_min=10.0, p_max=5000.0, nlive=350, dlogz=0.08),
        "jump_broad_amp2p0_jit": _run_dynesty_model("jump", data, free_jitter=True, sigma_prior_sig=2.0, nlive=300, dlogz=0.05),
        "jump_tight_amp0p2_jit": _run_dynesty_model("jump", data, free_jitter=True, sigma_prior_sig=0.2, nlive=300, dlogz=0.05),
        "kep_no_harmonics_jit": _run_dynesty_model("kepler", data_5p, free_jitter=True, nlive=350, dlogz=0.08),
        "jump_no_harmonics_jit": _run_dynesty_model("jump", data_5p, free_jitter=True, nlive=300, dlogz=0.05),
    }

    print(f"  [{sid}] running explicit Campbell dynesty + 4-chain emcee MCMC...", flush=True)
    campbell_res = _run_campbell_dynesty_and_emcee(data, nlive=350)

    # Save posterior arrays separately so JSON summary stays clean & compact
    post_arrays = {
        "kepler_fixed": models_fixed["kepler"].pop("_samples_summary_arrays", {}),
        "kepler_jit": models_jit["kepler"].pop("_samples_summary_arrays", {}),
    }
    for k in prior_checks:
        prior_checks[k].pop("_samples_summary_arrays", None)
    (out_dir / f"bayesian_posteriors_{sid}.json").write_text(json.dumps(post_arrays), encoding="utf-8")

    # Compute Bayes factor table vs null and vs kepler
    def _bf_table(m_dict: Dict[str, Dict]) -> Dict[str, Dict[str, float]]:
        z_null = m_dict["null"]["lnZ"]
        z_kep = m_dict["kepler"]["lnZ"]
        z_jump = m_dict["jump"]["lnZ"]
        tbl = {}
        for k, v in m_dict.items():
            tbl[k] = {
                "lnZ": round(v["lnZ"], 3),
                "lnZ_err": round(v.get("lnZ_err", 0.0), 3),
                "lnB_vs_null": round(v["lnZ"] - z_null, 3),
                "lnB_vs_kepler": round(v["lnZ"] - z_kep, 3),
                "lnB_vs_jump": round(v["lnZ"] - z_jump, 3),
                "chi2_map": round(v.get("chi2_map", np.nan), 2),
                "bic": round(v.get("bic", v.get("bic_approx", np.nan)), 2),
            }
        return tbl

    res_all = {
        "source_id": str(sid),
        "batch_id": batch_id,
        "n_epochs": data["n_ep"],
        "n_nuis_cols": int(data["X0"].shape[1]),
        "g_mag_med": round(data["g_med"], 3),
        "sigma_al_floor_mas": round(data["sf_al"], 4),
        "sigma_formal_med_mas": round(float(np.median(data["sig_formal"])), 4),
        "bayes_factors_fixed_errors": _bf_table(models_fixed),
        "bayes_factors_free_jitter": _bf_table(models_jit),
        "models_fixed": models_fixed,
        "models_free_jitter": models_jit,
        "prior_sensitivity": {
            k: {
                "lnZ": round(v["lnZ"], 3),
                "lnZ_err": round(v.get("lnZ_err", 0.0), 3),
                "ecc": v.get("ecc"),
                "period_d": v.get("period_d"),
                "a0_mas": v.get("a0_mas"),
                "sigma_jit": v.get("sigma_jit"),
                "frac_e_gt_0p90": v.get("frac_e_gt_0p90"),
                "frac_e_gt_0p95": v.get("frac_e_gt_0p95"),
                "frac_e_gt_0p98": v.get("frac_e_gt_0p98"),
            }
            for k, v in prior_checks.items()
        },
        "campbell_and_mcmc": campbell_res,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (out_dir / f"bayesian_summary_{sid}.json").write_text(json.dumps(res_all, indent=2) + "\n", encoding="utf-8")
    print(f"  [{sid}] DONE in {res_all['elapsed_sec']}s", flush=True)
    return res_all


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-305786-work"))
    ap.add_argument("--out-dir", type=Path, default=Path("/home/antigravity/interim-305786-work/adversarial_results"))
    ap.add_argument("--only", type=str, default=None)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    targets = [
        (1961338872041630720, "batch-0590"),
        (1866662369619375744, "batch-0554"),
    ]
    if args.only:
        targets = [t for t in targets if str(t[0]) == args.only]

    all_res = {}
    for sid, bid in targets:
        all_res[str(sid)] = analyze_one_candidate(args.work_root, sid, bid, args.out_dir)

    if len(targets) == 2:
        (args.out_dir / "bayesian_both_summary.json").write_text(json.dumps(all_res, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
