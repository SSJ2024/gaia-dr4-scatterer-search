"""AllWISE Dyson Sphere & Mid-Infrared Waste-Heat Excess Pipeline.

Implements the published WISE/AllWISE + Gaia Dyson sphere search methodology:

1. Wright, J. T., Griffith, R. L., Sigurdsson, S., Povich, M. S., & Mullan, B.
   (2014), ApJ, 792, 26 ("The G Infrared Search for Extraterrestrial
   Civilizations with Large Energy Supplies. I. Background and Justification")
   and Griffith, R. L., Wright, J. T., Maldonado, J., et al. (2015), ApJS,
   217, 25: mid-infrared waste-heat parameterization (covering factor gamma,
   effective Dyson temperature T_D) in WISE W1-W4 after strict artifact,
   confusion, and upper-limit vetting (``cc_flags``, ``ph_qual``).

2. Suazo, M., Zackrisson, E., Maurya, P. K., et al. (2024), MNRAS, 531, 695
   ("Project Hephaistos - II. Dyson sphere candidates from Gaia DR3, 2MASS,
   and WISE"): empirical stellar photospheric color-locus calibration as a
   function of reddening-corrected Gaia color ``(BP - RP)_0`` to measure
   standardized mid-IR color excesses Z_13 (W1 - W3) and Z_14 (W1 - W4),
   plus blackbody waste-heat fitting for T_D in [100, 600] K.
"""

from __future__ import annotations

import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ..common import finalize_candidate_table


# WISE effective wavelengths (micron) and Vega zero-magnitude flux densities (Jy)
# Wright et al. (2010), AJ, 140, 1868
WISE_LAMBDA_UM = {"W1": 3.3526, "W2": 4.6028, "W3": 11.5608, "W4": 22.0883}
WISE_F0_JY = {"W1": 309.540, "W2": 171.787, "W3": 31.674, "W4": 8.363}


def _planck_fnu_rel(lam_um: np.ndarray, temp_k: float) -> np.ndarray:
    """Relative Planck B_nu(lambda, T) in arbitrary flux-density units."""
    # hc / (k_B * lambda * T) with lam in um -> 14387.77 / (lam_um * T)
    x = np.clip(14387.77 / (lam_um * max(temp_k, 1.0)), 1e-4, 500.0)
    return (1.0 / (lam_um ** 3)) / np.expm1(x)


def _fit_photospheric_locus(
    color_0: np.ndarray,
    wise_color: np.ndarray,
    valid_mask: np.ndarray,
) -> Tuple[np.ndarray, float]:
    """Fit robust quadratic photospheric locus ``wise_color(BP-RP_0)`` + intrinsic MAD scatter."""
    m = valid_mask & np.isfinite(color_0) & np.isfinite(wise_color)
    if np.sum(m) < 20:
        med = float(np.nanmedian(wise_color[m])) if np.any(m) else 0.0
        return np.full(len(color_0), med), 0.15

    x = color_0[m]
    y = wise_color[m]
    keep = np.ones(len(x), dtype=bool)
    coeffs = np.array([0.0, 0.0, float(np.median(y))])
    for _ in range(3):
        if np.sum(keep) < 15:
            break
        coeffs = np.polyfit(x[keep], y[keep], deg=2)
        res = y - np.polyval(coeffs, x)
        mad = max(0.02, float(1.4826 * np.median(np.abs(res - np.median(res)))))
        new_keep = np.abs(res) < 3.0 * mad
        if np.sum(new_keep) >= 15:
            keep = new_keep

    pred = np.polyval(coeffs, np.where(np.isfinite(color_0), color_0, np.nanmedian(x)))
    res_final = y[keep] - np.polyval(coeffs, x[keep])
    sigma_locus = max(0.03, float(1.4826 * np.median(np.abs(res_final - np.median(res_final)))))
    return pred, sigma_locus


def _fit_dyson_blackbody_gamma(
    d_w13_mag: float,
    err_w13: float,
    d_w14_mag: Optional[float],
    err_w14: Optional[float],
    t_star: float,
) -> Tuple[float, float]:
    """Estimate Dyson covering factor gamma = L_IR / L_* and T_D (K) from W3/W4 excess (Wright+2014)."""
    # Convert excess magnitude Delta_m = (W1 - Wk) - (W1 - Wk)_phot into fractional flux ratio R_k = F_IR / F_*
    # Excess in Wk relative to W1 (assuming negligible Dyson emission at 3.4 um for T_D <= 600 K):
    lam_13 = np.array([WISE_LAMBDA_UM["W1"], WISE_LAMBDA_UM["W3"]])
    b_star_1 = float(_planck_fnu_rel(np.array([WISE_LAMBDA_UM["W1"]]), t_star)[0])
    b_star_3 = float(_planck_fnu_rel(np.array([WISE_LAMBDA_UM["W3"]]), t_star)[0])
    b_star_4 = float(_planck_fnu_rel(np.array([WISE_LAMBDA_UM["W4"]]), t_star)[0])

    r3_obs = max(0.0, 10.0 ** (0.4 * d_w13_mag) - 1.0)
    sig_r3 = max(0.05, 0.92103 * (10.0 ** (0.4 * d_w13_mag)) * err_w13)

    has_w4 = d_w14_mag is not None and np.isfinite(d_w14_mag) and err_w14 is not None and np.isfinite(err_w14)
    if has_w4:
        r4_obs = max(0.0, 10.0 ** (0.4 * float(d_w14_mag)) - 1.0)
        sig_r4 = max(0.05, 0.92103 * (10.0 ** (0.4 * float(d_w14_mag))) * float(err_w14))

    if r3_obs <= 0.0 and (not has_w4 or r4_obs <= 0.0):
        return 0.0, np.nan

    best_td = 300.0
    best_gamma = 0.0
    best_chi2 = np.inf
    for td in np.linspace(100.0, 600.0, 51):
        # Bolometric-weighted blackbody ratio: F_IR(lam) / F_*(lam) = [gamma/(1-gamma)] * (T_star/T_D)^4 * B_nu(T_D)/B_nu(T_star)
        b_d_3 = float(_planck_fnu_rel(np.array([WISE_LAMBDA_UM["W3"]]), td)[0])
        b_d_4 = float(_planck_fnu_rel(np.array([WISE_LAMBDA_UM["W4"]]), td)[0])
        c3 = ((t_star / td) ** 4) * (b_d_3 / max(b_star_3, 1e-30))
        c4 = ((t_star / td) ** 4) * (b_d_4 / max(b_star_4, 1e-30))
        # Solve weighted least squares for alpha = gamma / (1 - gamma) >= 0
        num = (c3 * r3_obs) / (sig_r3 ** 2)
        den = (c3 ** 2) / (sig_r3 ** 2)
        if has_w4:
            num += (c4 * r4_obs) / (sig_r4 ** 2)
            den += (c4 ** 2) / (sig_r4 ** 2)
        alpha = max(0.0, num / max(den, 1e-30))
        chi2 = ((r3_obs - alpha * c3) / sig_r3) ** 2
        if has_w4:
            chi2 += ((r4_obs - alpha * c4) / sig_r4) ** 2
        if chi2 < best_chi2:
            best_chi2 = chi2
            best_td = float(td)
            best_gamma = float(alpha / (1.0 + alpha))

    return best_gamma, best_td


def run_dyson_ir_excess_pipeline(
    df_sample: pd.DataFrame,
    df_wise: pd.DataFrame,
    max_sep_arcsec: float = 3.0,
    fdr_q: float = 0.01,
    min_significance: float = 5.0,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float | int]]:
    """Run Wright+2014 / Suazo+2024 AllWISE IR-excess Dyson sphere search."""
    t0 = time.time()
    s = df_sample.copy()
    s["source_id"] = s["source_id"].astype(np.int64)
    w = df_wise.copy()
    w["source_id"] = w["source_id"].astype(np.int64)

    merged = s.merge(w, on="source_id", how="left", suffixes=("", "_wise"))

    # Reddening-corrected Gaia color (BP - RP)_0
    bp_rp = merged["bp_rp"].to_numpy(dtype=float)
    ebprp = merged["ebpminrp"].fillna(0.0).to_numpy(dtype=float) if "ebpminrp" in merged.columns else np.zeros(len(merged))
    color_0 = bp_rp - ebprp

    w1 = merged["w1mpro"].to_numpy(dtype=float)
    w1e = merged["w1mpro_error"].to_numpy(dtype=float)
    w2 = merged["w2mpro"].to_numpy(dtype=float)
    w2e = merged["w2mpro_error"].to_numpy(dtype=float)
    w3 = merged["w3mpro"].to_numpy(dtype=float)
    w3e = merged["w3mpro_error"].to_numpy(dtype=float)
    w4 = merged["w4mpro"].to_numpy(dtype=float)
    w4e = merged["w4mpro_error"].to_numpy(dtype=float)
    sep = merged["wise_sep_arcsec"].to_numpy(dtype=float)
    ph_qual = merged["ph_qual"].fillna("UUUU").astype(str)
    cc_flags = merged["cc_flags"].fillna("XXXX").astype(str)

    # Strict Wright et al. (2014) / Suazo et al. (2024) quality gates
    has_match = np.isfinite(sep) & (sep <= max_sep_arcsec) & np.isfinite(w1) & np.isfinite(w1e)
    cc_clean = cc_flags.eq("0000").to_numpy()
    q1_ok = ph_qual.str[0].isin(["A", "B"]).to_numpy() & np.isfinite(w1e)
    q2_ok = ph_qual.str[1].isin(["A", "B"]).to_numpy() & np.isfinite(w2e)
    q3_ok = ph_qual.str[2].isin(["A", "B", "C"]).to_numpy() & np.isfinite(w3) & np.isfinite(w3e)
    q4_ok = ph_qual.str[3].isin(["A", "B", "C"]).to_numpy() & np.isfinite(w4) & np.isfinite(w4e)

    valid_w3 = has_match & cc_clean & q1_ok & q3_ok
    valid_w4 = has_match & cc_clean & q1_ok & q4_ok
    valid_w2 = has_match & cc_clean & q1_ok & q2_ok

    w1_w2 = w1 - w2
    w1_w3 = w1 - w3
    w1_w4 = w1 - w4

    mu_12, sig_loc_12 = _fit_photospheric_locus(color_0, w1_w2, valid_w2)
    mu_13, sig_loc_13 = _fit_photospheric_locus(color_0, w1_w3, valid_w3)
    mu_14, sig_loc_14 = _fit_photospheric_locus(color_0, w1_w4, valid_w4)

    d_12 = w1_w2 - mu_12
    d_13 = w1_w3 - mu_13
    d_14 = w1_w4 - mu_14

    z_12 = np.where(valid_w2, d_12 / np.sqrt(w1e ** 2 + w2e ** 2 + sig_loc_12 ** 2), np.nan)
    z_13 = np.where(valid_w3, d_13 / np.sqrt(w1e ** 2 + w3e ** 2 + sig_loc_13 ** 2), np.nan)
    z_14 = np.where(valid_w4, d_14 / np.sqrt(w1e ** 2 + w4e ** 2 + sig_loc_14 ** 2), np.nan)

    teff_arr = merged["teff"].fillna(5500.0).to_numpy(dtype=float) if "teff" in merged.columns else np.full(len(merged), 5500.0)

    rows: List[Dict[str, object]] = []
    for i in range(len(merged)):
        sid = int(merged["source_id"].iloc[i])
        bid = str(merged["batch_id"].iloc[i])
        role = str(merged["role"].iloc[i])

        if not valid_w3[i]:
            rows.append({
                "source_id": sid,
                "batch_id": bid,
                "role": role,
                "status": "wise_vetoed_or_missing",
                "significance": 0.0,
                "p_value": 1.0,
                "allwise_designation": str(merged["allwise_designation"].iloc[i]) if pd.notna(merged["allwise_designation"].iloc[i]) else "",
                "wise_sep_arcsec": float(sep[i]) if np.isfinite(sep[i]) else np.nan,
                "ph_qual": ph_qual.iloc[i],
                "cc_flags": cc_flags.iloc[i],
                "w1_w3": np.nan,
                "w1_w4": np.nan,
                "excess_w1_w3": np.nan,
                "excess_w1_w4": np.nan,
                "z_w1_w2": np.nan,
                "z_w1_w3": np.nan,
                "z_w1_w4": np.nan,
                "gamma_ir": 0.0,
                "t_dyson_k": np.nan,
            })
            continue

        # Positive IR-excess test in W3 and (when detected) W4
        z3 = float(z_13[i])
        z4 = float(z_14[i]) if valid_w4[i] else np.nan
        pos_z3 = max(0.0, z3)
        pos_z4 = max(0.0, z4) if np.isfinite(z4) else 0.0
        if valid_w4[i]:
            chi2_pos = pos_z3 ** 2 + pos_z4 ** 2
            # Combined positive excess significance (Stouffer / quadrature)
            sig = float(np.sqrt(chi2_pos))
            # 1-sided two-band positive excess p-value (only positive quadrant = 1/4 of 2D chi2)
            p_val = float(0.25 * stats.chi2.sf(chi2_pos, df=2)) if chi2_pos > 0 else 1.0
        else:
            sig = pos_z3
            p_val = float(stats.norm.sf(sig)) if sig > 0 else 1.0

        p_val = max(p_val, 1e-300)

        err_13 = float(np.sqrt(w1e[i] ** 2 + w3e[i] ** 2 + sig_loc_13 ** 2))
        err_14 = float(np.sqrt(w1e[i] ** 2 + w4e[i] ** 2 + sig_loc_14 ** 2)) if valid_w4[i] else None
        if sig >= 2.0:
            gamma_ir, t_dyson = _fit_dyson_blackbody_gamma(
                float(d_13[i]), err_13, float(d_14[i]) if valid_w4[i] else None, err_14, float(teff_arr[i])
            )
        else:
            gamma_ir, t_dyson = 0.0, np.nan

        rows.append({
            "source_id": sid,
            "batch_id": bid,
            "role": role,
            "status": "ok",
            "significance": float(sig),
            "p_value": float(p_val),
            "allwise_designation": str(merged["allwise_designation"].iloc[i]),
            "wise_sep_arcsec": float(sep[i]),
            "ph_qual": ph_qual.iloc[i],
            "cc_flags": cc_flags.iloc[i],
            "w1_w3": float(w1_w3[i]),
            "w1_w4": float(w1_w4[i]) if valid_w4[i] else np.nan,
            "excess_w1_w3": float(d_13[i]),
            "excess_w1_w4": float(d_14[i]) if valid_w4[i] else np.nan,
            "z_w1_w2": float(z_12[i]) if np.isfinite(z_12[i]) else np.nan,
            "z_w1_w3": z3,
            "z_w1_w4": z4,
            "gamma_ir": float(gamma_ir),
            "t_dyson_k": float(t_dyson) if np.isfinite(t_dyson) else np.nan,
        })

    df_raw = pd.DataFrame(rows)
    df_all, df_cands = finalize_candidate_table(
        df_raw,
        method="dyson_ir_excess",
        fdr_q=fdr_q,
        min_significance=min_significance,
    )
    elapsed = time.time() - t0
    stats_out = {
        "method": "dyson_ir_excess",
        "n_stars_total": int(len(df_all)),
        "n_stars_ok_wise": int((df_all["status"] == "ok").sum()),
        "n_candidates_fdr": int(len(df_cands)),
        "sigma_locus_w1_w3": round(sig_loc_13, 4),
        "sigma_locus_w1_w4": round(sig_loc_14, 4),
        "elapsed_sec": round(elapsed, 2),
    }
    return df_all, df_cands, stats_out
