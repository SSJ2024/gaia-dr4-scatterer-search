"""Phase II empirical calibration deliverables (manuscript Table 5 & Section 9).

Computes:
1. Empirical sigma_AL(G, C, gate) and sigma_G(G) curves from quiet/clean stars.
2. Flux-centroid correlation rho_wF per (G, gate) bin.
3. Intra-pair (Delta t = 106.5 min) correlation, row-4 AF8 rate, TDI gate-switch rate,
   g_class switch rate, multipeak/blended rate, and pre- vs post-127-day RMS comparison.
4. Synthetic two-point LSF core-weighting attenuation curve gamma(Delta theta_AL) (eq. 3)
   using Gaia's ~110 mas AL LSF FWHM and 58.9 mas/pix readout window.
5. Outputs calibration/noise-model.json and calibration/diagnostics-summary.md.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import optimize

from .config import GAIA_AL_LSF_FWHM_MAS, GAIA_AL_PIXEL_MAS


def calibrate_lsf_attenuation_curve(
    fwhm_mas: float = GAIA_AL_LSF_FWHM_MAS,
    pixel_mas: float = GAIA_AL_PIXEL_MAS,
    window_pix: int = 12,
    flux_ratios: Tuple[float, ...] = (0.01, 0.05, 0.10, 0.25),
    offsets_mas: np.ndarray | None = None,
) -> Dict:
    """Compute dimensionless LSF core-weighting attenuation gamma(Delta theta_AL) (Sec. 4.1, eq. 3).

    Simulates Gaia IPD maximum-likelihood single-star LSF template fitting to synthetic
    two-point scenes across offset Delta theta_AL and flux ratio f, over a 12-pixel
    (0.71 arcsec) AL readout window. Returns gamma(Delta theta_AL) <= 1.
    """
    if offsets_mas is None:
        offsets_mas = np.array([5, 10, 20, 35, 50, 75, 100, 125, 150, 200, 300, 400], dtype=np.float64)

    sigma_lsf = fwhm_mas / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    # Pixel centers across 12-pixel readout window (sub-pixel sampled at 10x then binned)
    pix_centers = (np.arange(window_pix) - (window_pix - 1) / 2.0) * pixel_mas

    def lsf_profile(x: np.ndarray, mu: float) -> np.ndarray:
        # Core Gaussian + slight diffraction wing (Voigt-like proxy for Gaia 1.45m AL LSF)
        z = (x - mu) / sigma_lsf
        core = 0.88 * np.exp(-0.5 * z ** 2)
        wing = 0.12 / (1.0 + 0.35 * z ** 2)
        p = core + wing
        return p / np.sum(p)

    curves: Dict[str, List[float]] = {}
    for f in flux_ratios:
        gammas: List[float] = []
        for dtheta in offsets_mas:
            scene = lsf_profile(pix_centers, 0.0) + f * lsf_profile(pix_centers, float(dtheta))
            ideal_shift = (f / (1.0 + f)) * float(dtheta)

            def loss(params: np.ndarray) -> float:
                mu, amp = params
                model = amp * lsf_profile(pix_centers, mu)
                return float(np.sum((scene - model) ** 2))

            res = optimize.minimize(
                loss,
                x0=np.array([ideal_shift, 1.0 + f]),
                method="Nelder-Mead",
                options={"xatol": 1e-4, "fatol": 1e-9, "maxiter": 400},
            )
            fitted_mu = float(res.x[0])
            gamma = float(np.clip(fitted_mu / max(ideal_shift, 1e-9), 0.0, 1.0))
            gammas.append(round(gamma, 4))
        curves[f"f_{f:.2f}"] = gammas

    return {
        "fwhm_mas": fwhm_mas,
        "pixel_mas": pixel_mas,
        "window_pix": window_pix,
        "offsets_mas": [float(x) for x in offsets_mas],
        "gamma_by_flux_ratio": curves,
    }


def compute_calibration_summary(
    df_results: pd.DataFrame,
    df_transits: pd.DataFrame,
    df_sample: pd.DataFrame,
    hygiene_stats: Dict,
    throughput_stats: Dict,
) -> Dict:
    """Aggregate empirical Phase II calibration curves and diagnostics."""
    m = df_results.merge(
        df_sample[["source_id", "phot_g_mean_mag", "bp_rp", "distance_pc", "ruwe", "role"]],
        on="source_id",
        how="left",
        suffixes=("", "_sample"),
    )
    if "role" not in m.columns and "role_sample" in m.columns:
        m["role"] = m["role_sample"]
    ok = m[m["status"] == "ok"].copy()

    # Bin by G magnitude (9-10.5, 10.5-12, 12-13, 13-14, 14-15)
    g_edges = [9.0, 10.5, 12.0, 13.0, 14.0, 15.0]
    ok["g_bin"] = pd.cut(ok["phot_g_mean_mag"], bins=g_edges, include_lowest=True).astype(str)

    sigma_al_by_g = {}
    sigma_g_by_g = {}
    rho_wf_by_g = {}
    intra_pair_by_g = {}

    # Prefer quiet/low-RUWE subset for baseline noise floor, plus all-star medians
    quiet = ok[ok["ruwe"].fillna(99) < 1.4]
    ref = quiet if len(quiet) >= 10 else ok

    for gbin, grp in ref.groupby("g_bin", observed=False):
        if len(grp) == 0:
            continue
        sigma_al_by_g[gbin] = {
            "n_stars": int(len(grp)),
            "median_al_rms_m0_mas": round(float(grp["al_rms_m0_mas"].median()), 4),
            "median_al_rms_m1_mas": round(float(grp["al_rms_m1_mas"].median()), 4),
            "p90_al_rms_m1_mas": round(float(grp["al_rms_m1_mas"].quantile(0.90)), 4),
        }
        sigma_g_by_g[gbin] = {
            "n_stars": int(len(grp)),
            "median_g_mmag_rms": round(float(grp["g_mmag_rms"].median()), 3),
            "p90_g_mmag_rms": round(float(grp["g_mmag_rms"].quantile(0.90)), 3),
        }
        rho_wf_by_g[gbin] = {
            "n_stars": int(len(grp)),
            "median_rho_wf": round(float(grp["rho_wf_star"].median()), 4),
            "mean_rho_wf": round(float(grp["rho_wf_star"].mean()), 4),
            "iqr_rho_wf": [
                round(float(grp["rho_wf_star"].quantile(0.25)), 4),
                round(float(grp["rho_wf_star"].quantile(0.75)), 4),
            ],
        }
        ip = grp["intra_pair_corr"].dropna()
        intra_pair_by_g[gbin] = {
            "n_stars": int(len(ip)),
            "median_intra_pair_corr": round(float(ip.median()), 4) if len(ip) else None,
        }

    # Gate-stratified noise from transit table
    gate_stats = {}
    if len(df_transits) > 0:
        for gate_val, grp in df_transits.groupby("gate_mode"):
            gate_stats[str(int(gate_val))] = {
                "n_transits": int(len(grp)),
                "median_sigma_al_formal_mas": round(float(grp["sigma_al_formal_mas"].median()), 4),
                "median_af_al_scatter_mas": round(float(grp["af_al_scatter_mas"].dropna().median()), 4)
                if grp["af_al_scatter_mas"].notna().any()
                else None,
            }

    # Control-family performance (positive vs negative vs instrumental + dimming mirror)
    control_summary = {}
    for role, grp in ok.groupby("role"):
        control_summary[str(role)] = {
            "n_stars": int(len(grp)),
            "median_al_rms_m1_mas": round(float(grp["al_rms_m1_mas"].median()), 4),
            "n_track_a_snr_gt_4": int((grp["track_a_astrom_snr"] > 4.0).sum()),
            "n_track_a_snr_gt_5": int((grp["track_a_astrom_snr"] > 5.0).sum()),
            "n_mirror_dim_snr_gt_4": int((grp["mirror_dim_astrom_snr"] > 4.0).sum()),
            "n_mirror_dim_snr_gt_5": int((grp["mirror_dim_astrom_snr"] > 5.0).sum()),
            "n_m2_fixed_gain_gt_25": int((grp["m2_fixed_chi2_gain"] > 25.0).sum()),
            "n_track_b_eligible": int(grp["stage_3b_eligible"].sum()),
        }

    # Pre- vs post-127-day empirical scatter comparison
    early_comp = {}
    if len(df_transits) > 0 and "is_early_127d" in df_transits:
        for flag, label in [(True, "pre_29Nov2014_127d"), (False, "post_29Nov2014")]:
            sub = df_transits[df_transits["is_early_127d"] == flag]
            early_comp[label] = {
                "n_transits": int(len(sub)),
                "median_sigma_al_formal_mas": round(float(sub["sigma_al_formal_mas"].median()), 4) if len(sub) else None,
                "median_af_al_scatter_mas": round(float(sub["af_al_scatter_mas"].dropna().median()), 4)
                if len(sub) and sub["af_al_scatter_mas"].notna().any()
                else None,
            }

    noise_model = {
        "n_stars_analyzed": int(len(ok)),
        "n_stars_total_in_batch": int(len(m)),
        "global_median_al_rms_m1_mas": round(float(ref["al_rms_m1_mas"].median()), 4) if len(ref) else None,
        "global_median_g_mmag_rms": round(float(ref["g_mmag_rms"].median()), 3) if len(ref) else None,
        "global_median_rho_wf": round(float(ref["rho_wf_star"].median()), 4) if len(ref) else None,
        "global_median_intra_pair_corr": round(float(ref["intra_pair_corr"].dropna().median()), 4)
        if ref["intra_pair_corr"].notna().any()
        else None,
        "sigma_al_by_g": sigma_al_by_g,
        "sigma_g_by_g": sigma_g_by_g,
        "rho_wf_by_g": rho_wf_by_g,
        "intra_pair_corr_by_g": intra_pair_by_g,
        "gate_stats": gate_stats,
        "early_127d_comparison": early_comp,
        "hygiene_stats": hygiene_stats,
        "control_summary": control_summary,
        "throughput_stats": throughput_stats,
        "lsf_attenuation_gamma": calibrate_lsf_attenuation_curve(),
    }
    return noise_model


def write_diagnostics_markdown(noise_model: Dict, out_path: Path, title: str = "Phase II Calibration Diagnostics") -> None:
    """Render concise human-readable diagnostics-summary.md for GitHub."""
    lines = [
        f"# {title}",
        "",
        f"- **Stars analyzed (`status == ok`):** {noise_model['n_stars_analyzed']} / {noise_model['n_stars_total_in_batch']}",
        f"- **Global quiet median $\\sigma_{{\\mathrm{{AL}}}}$ (M1):** `{noise_model['global_median_al_rms_m1_mas']}` mas/FoV",
        f"- **Global quiet median $\\sigma_G$:** `{noise_model['global_median_g_mmag_rms']}` mmag",
        f"- **Global median $\\rho_{{wF}}$:** `{noise_model['global_median_rho_wf']}`",
        f"- **Global median intra-pair (106.5 min) AL corr:** `{noise_model['global_median_intra_pair_corr']}`",
        "",
        "## Empirical Noise & Flux–Centroid Correlation by $G$ Bin",
        "",
        "| $G$ Bin | $N$ | Median $\\sigma_{\\mathrm{AL}}$ (M0) [mas] | Median $\\sigma_{\\mathrm{AL}}$ (M1) [mas] | Median $\\sigma_G$ [mmag] | Median $\\rho_{wF}$ |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for gbin, sal in noise_model["sigma_al_by_g"].items():
        sg = noise_model["sigma_g_by_g"].get(gbin, {})
        rw = noise_model["rho_wf_by_g"].get(gbin, {})
        lines.append(
            f"| `{gbin}` | {sal['n_stars']} | {sal['median_al_rms_m0_mas']} | "
            f"{sal['median_al_rms_m1_mas']} | {sg.get('median_g_mmag_rms')} | {rw.get('median_rho_wf')} |"
        )

    lines.extend(
        [
            "",
            "## Hygiene & Focal-Plane Rates",
            "",
            f"```json\n{json.dumps(noise_model['hygiene_stats'], indent=2)}\n```",
            "",
            "## Control Family & Dimming-Mirror Audit",
            "",
            "| Role | $N$ | Med $\\sigma_{\\mathrm{AL}}$ [mas] | Track A $>4\\sigma$ | Track A $>5\\sigma$ | Dim Mirror $>4\\sigma$ | Dim Mirror $>5\\sigma$ | M2 Fixed $\\Delta\\chi^2>25$ | Track B Eligible |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for role, cs in noise_model["control_summary"].items():
        lines.append(
            f"| `{role}` | {cs['n_stars']} | {cs['median_al_rms_m1_mas']} | "
            f"{cs['n_track_a_snr_gt_4']} | {cs['n_track_a_snr_gt_5']} | "
            f"{cs['n_mirror_dim_snr_gt_4']} | {cs['n_mirror_dim_snr_gt_5']} | "
            f"{cs['n_m2_fixed_gain_gt_25']} | {cs['n_track_b_eligible']} |"
        )

    lines.extend(
        [
            "",
            "## DataLink & Compute Throughput",
            "",
            f"```json\n{json.dumps(noise_model['throughput_stats'], indent=2)}\n```",
            "",
        ]
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines), encoding="utf-8")
