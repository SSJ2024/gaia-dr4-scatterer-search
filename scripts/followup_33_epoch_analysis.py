"""Deep epoch-level inspection, chromaticity, aliasing, scan-angle, orbit, SED/blend analysis,
and diagnostic plotting for all 33 clean unexplained candidates from interim-33500.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from technosig_pipelines.astrometric_orbit.fitter import (
    SCAN_HARMONIC_PERIODS_D as AO_HARM_P,
    _build_5p_plus_harmonics,
    _circular_periodogram_fast,
    _eval_eccentric_orbit,
    _solve_kepler_halley,
    analyze_star_astrometric_orbit,
)
from technosig_pipelines.transit_dimming.detector import (
    QUIET_G_FLUX_FLOOR,
    SCAN_HARMONIC_PERIODS_D as TR_HARM_P,
    _cluster_visits,
    _prewhiten_phot_scan_harmonics,
)

WORK_ROOT = Path("/home/antigravity/interim-33500-work")
FUP_DIR = WORK_ROOT / "followup-33"
PLOT_DIR = FUP_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)


def _circ_r(deg: np.ndarray) -> float:
    if len(deg) == 0:
        return np.nan
    rad = np.deg2rad(deg)
    return float(np.hypot(np.mean(np.cos(rad)), np.mean(np.sin(rad))))


def _check_period_alias(p_d: float) -> str:
    if not np.isfinite(p_d) or p_d <= 0:
        return "none"
    flags = []
    # Check integer/half-integer day aliases (within 2%)
    for k in (0.25, 0.5, 1.0, 2.0, 3.0):
        if abs(p_d - k) / k < 0.025:
            flags.append(f"near_{k}d")
    # Check 1/n day beat aliases (1/P close to integer or 4/d Gaia spin)
    freq = 1.0 / p_d
    if abs(freq - round(freq)) < 0.03 and round(freq) >= 1:
        flags.append(f"1/{int(round(freq))}d_alias")
    for hp in (31.485, 62.97, 121.75, 182.625, 365.25):
        for mult in (0.5, 1.0, 2.0):
            target = hp * mult
            if abs(p_d - target) / target < 0.06:
                flags.append(f"near_{mult:g}x_{hp}d")
    return ",".join(flags) if flags else "none"


def _analyze_transit_star(
    row: pd.Series,
    g: pd.DataFrame,
    cat_info: Dict,
    gaia_extra: Dict,
) -> Dict:
    sid = int(row["source_id"])
    t = g["t_days"].to_numpy(dtype=float)
    flux = g["af_flux_clean"].to_numpy(dtype=float) if "af_flux_clean" in g.columns else g["g_flux"].to_numpy(dtype=float)
    ferr = g["af_flux_err_clean"].to_numpy(dtype=float) if "af_flux_err_clean" in g.columns else g["g_flux_error"].to_numpy(dtype=float)
    psi = g["psi_deg"].to_numpy(dtype=float)
    gates = g["gate_mode"].to_numpy(dtype=int)
    gcls = g["g_class"].to_numpy(dtype=int)
    pair_ids = g["pair_id"].to_numpy(dtype=int)
    visit_ids = g["visit_id"].to_numpy(dtype=int)

    f_clean, f0, r2_harm = _prewhiten_phot_scan_harmonics(flux, ferr, psi)
    rel_f = f_clean / f0
    rel_fe = np.sqrt((ferr / f0) ** 2 + QUIET_G_FLUX_FLOOR ** 2)
    med_f = float(np.median(rel_f))
    mad_f = max(QUIET_G_FLUX_FLOOR, float(1.4826 * np.median(np.abs(rel_f - med_f))))
    z = (rel_f - med_f) / np.maximum(rel_fe, mad_f)
    dip_frac = med_f - rel_f  # positive = dimming

    # Identify dip epochs (either in-BLS-transit or z <= -3.0)
    mode = str(row["dimming_mode"])
    bls_p = float(row["bls_period_d"]) if pd.notna(row["bls_period_d"]) else np.nan
    bls_dur = float(row.get("bls_duration_d", np.nan)) if pd.notna(row.get("bls_duration_d", np.nan)) else np.nan
    bls_depth = float(row["bls_depth_frac"]) if pd.notna(row["bls_depth_frac"]) else np.nan

    # Re-evaluate BLS best t0 & leave-one-visit-out check for periodic_bls
    in_tr = np.zeros(len(t), dtype=bool)
    bls_t0 = np.nan
    lov_snr = np.nan
    if mode == "periodic_bls" and np.isfinite(bls_p):
        bls = BoxLeastSquares(t, rel_f, dy=rel_fe)
        durs = np.array([min(0.45 * bls_p, d) for d in (0.04, 0.08, 0.15, 0.25, 0.40)])
        durs = np.unique(durs[durs >= 0.02])
        res = bls.power(np.array([bls_p]), durs, objective="snr")
        best_j = int(np.nanargmax(res.power))
        bls_t0 = float(res.transit_time[best_j])
        bls_dur = float(res.duration[best_j])
        bls_depth = float(res.depth[best_j])
        phase = ((t - bls_t0 + 0.5 * bls_p) % bls_p) - 0.5 * bls_p
        in_tr = np.abs(phase) <= 0.5 * bls_dur
        # Leave-one-visit-out check: drop the single deepest visit and re-evaluate depth/SNR at same (P, t0, dur)
        tr_visits = np.unique(visit_ids[in_tr])
        if len(tr_visits) >= 2:
            deepest_vis = max(tr_visits, key=lambda v: float(np.max(dip_frac[in_tr & (visit_ids == v)])))
            keep = visit_ids != deepest_vis
            in_tr_k = in_tr[keep]
            if np.sum(in_tr_k) >= 1 and np.sum(~in_tr_k) >= 5:
                oot = rel_f[keep][~in_tr_k]
                sig_oot = max(QUIET_G_FLUX_FLOOR, float(1.4826 * np.median(np.abs(oot - np.median(oot)))))
                dep_k = float(np.median(oot) - np.mean(rel_f[keep][in_tr_k]))
                lov_snr = float(dep_k / (sig_oot * np.sqrt(1.0 / np.sum(in_tr_k) + 1.0 / np.sum(~in_tr_k))))
        else:
            lov_snr = 0.0

    dip_mask = in_tr if (mode == "periodic_bls" and np.any(in_tr)) else (z <= -3.0)
    if not np.any(dip_mask):
        dip_mask = np.zeros(len(t), dtype=bool)
        dip_mask[np.argmax(dip_frac)] = True

    n_ep_dip = int(np.sum(dip_mask))
    n_vis_025d = int(len(_cluster_visits(t[dip_mask], z[dip_mask], gap_days=0.25)[0]))
    n_vis_2d = int(len(np.unique(visit_ids[dip_mask])))
    # Coherent 106.5-min two-FoV pair dips
    n_pair_dips = 0
    for pid in np.unique(pair_ids[dip_mask]):
        pm = pair_ids == pid
        if np.sum(pm) >= 2 and np.sum(dip_mask & pm) >= 2:
            n_pair_dips += 1

    # Dip shape: flat-bottomed vs V-shaped / single-epoch
    dip_depths = np.sort(dip_frac[dip_mask])[::-1]
    max_dip = float(dip_depths[0])
    med_dip = float(np.median(dip_depths))
    second_dip = float(dip_depths[1]) if len(dip_depths) >= 2 else 0.0
    depth_ratio_2_to_1 = second_dip / max(max_dip, 1e-6)
    if n_ep_dip <= 2 and n_vis_025d <= 2 and depth_ratio_2_to_1 < 0.6:
        shape_lbl = "single_or_unequal_v_dips"
    elif depth_ratio_2_to_1 >= 0.75 and n_ep_dip >= 3:
        shape_lbl = "flat_or_consistent_depth"
    elif n_ep_dip >= 3 and depth_ratio_2_to_1 < 0.65:
        shape_lbl = "v_shaped_or_variable_depth"
    else:
        shape_lbl = "sparse_moderate_dips"

    # Chromaticity check: BP and RP flux drop during G dip epochs!
    bp_f = g["bp_flux"].to_numpy(dtype=float) if "bp_flux" in g.columns else np.full(len(t), np.nan)
    rp_f = g["rp_flux"].to_numpy(dtype=float) if "rp_flux" in g.columns else np.full(len(t), np.nan)
    oot_mask = ~dip_mask
    bp_oot = np.nanmedian(bp_f[oot_mask]) if np.any(np.isfinite(bp_f[oot_mask])) else np.nan
    rp_oot = np.nanmedian(rp_f[oot_mask]) if np.any(np.isfinite(rp_f[oot_mask])) else np.nan
    bp_dip_med = np.nanmedian(bp_f[dip_mask]) if np.any(np.isfinite(bp_f[dip_mask])) else np.nan
    rp_dip_med = np.nanmedian(rp_f[dip_mask]) if np.any(np.isfinite(rp_f[dip_mask])) else np.nan
    bp_drop_frac = float((bp_oot - bp_dip_med) / bp_oot) if (np.isfinite(bp_oot) and bp_oot > 0 and np.isfinite(bp_dip_med)) else np.nan
    rp_drop_frac = float((rp_oot - rp_dip_med) / rp_oot) if (np.isfinite(rp_oot) and rp_oot > 0 and np.isfinite(rp_dip_med)) else np.nan
    g_dip_med = float(np.median(dip_frac[dip_mask]))
    bp_max_drop = float((bp_oot - np.nanmin(bp_f[dip_mask])) / bp_oot) if (np.isfinite(bp_oot) and bp_oot > 0 and np.any(np.isfinite(bp_f[dip_mask]))) else np.nan
    rp_max_drop = float((rp_oot - np.nanmin(rp_f[dip_mask])) / rp_oot) if (np.isfinite(rp_oot) and rp_oot > 0 and np.any(np.isfinite(rp_f[dip_mask]))) else np.nan

    # Chromatic verdict: confirmed in BP/RP if both drop >= 40% of G drop
    chrom_confirmed = bool(
        np.isfinite(bp_drop_frac) and np.isfinite(rp_drop_frac)
        and (bp_drop_frac >= 0.4 * g_dip_med) and (rp_drop_frac >= 0.4 * g_dip_med)
    )

    # Scan-angle concentration in dips vs all epochs (both 360° vector R and mod-180° axial R)
    r_psi_all = _circ_r(psi)
    r_psi_dip = _circ_r(psi[dip_mask])
    r_axial_all = _circ_r(2.0 * psi)
    r_axial_dip = _circ_r(2.0 * psi[dip_mask])
    psi180_dip = np.mod(psi[dip_mask], 180.0)
    if len(psi180_dip) > 1:
        s_ang = np.sort(psi180_dip)
        gaps = np.diff(np.append(s_ang, s_ang[0] + 180.0))
        psi_dip_span = float(180.0 - np.max(gaps))
    else:
        psi_dip_span = 0.0

    # Dip vs brightening asymmetry and Lomb-Scargle sinusoidal power
    max_brt = float(np.max(rel_f - med_f))
    dip_to_brt = float(max_dip / max(max_brt, 1e-6))
    from astropy.timeseries import LombScargle
    ls_freqs = np.linspace(1.0 / 100.0, 1.0 / 0.3, 6000)
    ls_pow = LombScargle(t, rel_f, rel_fe).power(ls_freqs)
    ls_best_idx = int(np.nanargmax(ls_pow))
    ls_max_power = float(ls_pow[ls_best_idx])
    ls_best_p = float(1.0 / ls_freqs[ls_best_idx])

    # Gate / window-class switch in dip
    gate_sw_dip = int(g["gate_switched"].to_numpy(dtype=bool)[dip_mask].sum())
    gcls_sw_dip = int(g["gclass_switched"].to_numpy(dtype=bool)[dip_mask].sum())
    n_gates_tot = int(g["gate_mode"].nunique())
    n_gcls_tot = int(g["g_class"].nunique())

    # Implied radius ratio R_p / R_* and R_p (R_Jup)
    tic_recs = cat_info.get("vizier", {}).get("tic82", [])
    r_star = None
    if tic_recs and isinstance(tic_recs[0], dict) and tic_recs[0].get("Rad") is not None:
        try:
            r_star = float(tic_recs[0]["Rad"])
        except Exception:
            r_star = None
    if r_star is None or not np.isfinite(r_star):
        # Rough MS estimate from BP-RP
        bprp = float(row["bp_rp"])
        r_star = float(np.clip(1.45 - 0.55 * bprp, 0.55, 1.4))
    rep_depth = bls_depth if (mode == "periodic_bls" and np.isfinite(bls_depth) and bls_depth > 0) else max_dip
    rp_over_rs = float(np.sqrt(max(rep_depth, 0.0)))
    rp_rjup = float(rp_over_rs * r_star * 9.955)  # 1 R_sun = 9.955 R_Jup

    # Plot 4-panel diagnostic figure
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), dpi=130)
    fig.suptitle(
        f"Gaia DR4 {sid} | transit_dimming ({mode}, {row['max_significance']:.2f}σ) | "
        f"G={row['phot_g_mean_mag']:.2f}, BP-RP={row['bp_rp']:.2f}, d={row['distance_pc']:.1f} pc, RUWE={row['ruwe']:.2f}",
        fontsize=10, fontweight="bold",
    )

    # Panel 1: Full pre-whitened lightcurve
    ax = axes[0, 0]
    ax.errorbar(t, rel_f, yerr=rel_fe, fmt=".", ms=4, color="#336699", alpha=0.75, elinewidth=0.6, label="OOT")
    ax.errorbar(t[dip_mask], rel_f[dip_mask], yerr=rel_fe[dip_mask], fmt="o", ms=5.5, color="#d62728", label=f"Dip (n={n_ep_dip})")
    ax.axhline(med_f, color="k", ls="--", lw=0.8)
    ax.set_xlabel("Time (days since J2010.0 TCB)")
    ax.set_ylabel("Pre-whitened Rel. G Flux")
    ax.set_title(f"Full Lightcurve (n={len(t)}, gates={n_gates_tot}, R²_24={r2_harm:.2f}, dip/brt={dip_to_brt:.2f})")
    ax.legend(fontsize=8, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel 2: Phase-folded (BLS) OR multi-band dip zoom (aperiodic)
    ax = axes[0, 1]
    if mode == "periodic_bls" and np.isfinite(bls_p) and np.isfinite(bls_t0):
        ph = ((t - bls_t0 + 0.5 * bls_p) % bls_p) / bls_p - 0.5
        ax.errorbar(ph, rel_f, yerr=rel_fe, fmt=".", ms=4, color="#336699", alpha=0.65)
        ax.errorbar(ph[dip_mask], rel_f[dip_mask], yerr=rel_fe[dip_mask], fmt="o", ms=5.5, color="#d62728")
        # Overlay BP & RP relative fluxes in dip (keep y-limits anchored to G lightcurve)
        if np.isfinite(bp_oot):
            ax.plot(ph[dip_mask], bp_f[dip_mask] / bp_oot, "^", ms=5, color="#1f77b4", label="BP (dip)")
        if np.isfinite(rp_oot):
            ax.plot(ph[dip_mask], rp_f[dip_mask] / rp_oot, "v", ms=5, color="#ff7f0e", label="RP (dip)")
        y_lo = min(float(np.min(rel_f - rel_fe)), float(med_f - 1.6 * max_dip)) - 0.002
        y_hi = max(float(np.max(rel_f + rel_fe)), float(med_f + 0.004)) + 0.002
        ax.set_ylim(y_lo, y_hi)
        ax.axvline(-0.5 * bls_dur / bls_p, color="r", ls=":", lw=0.8)
        ax.axvline(+0.5 * bls_dur / bls_p, color="r", ls=":", lw=0.8)
        ax.set_xlabel(f"Orbital Phase (P = {bls_p:.4f} d)")
        ax.set_ylabel("Relative Flux")
        ax.set_title(f"Phase-Folded (dur={bls_dur*24:.1f} h, depth={bls_depth*100:.2f}%, LOV SNR={lov_snr:.1f})")
        ax.legend(fontsize=8)
    else:
        # Show dip depths in G, BP, RP across the top 6 deepest epochs
        order = np.argsort(dip_frac)[::-1][:6]
        x_pos = np.arange(len(order))
        g_d = dip_frac[order] * 100.0
        bp_d = ((bp_oot - bp_f[order]) / bp_oot) * 100.0 if np.isfinite(bp_oot) else np.zeros(len(order))
        rp_d = ((rp_oot - rp_f[order]) / rp_oot) * 100.0 if np.isfinite(rp_oot) else np.zeros(len(order))
        w = 0.25
        ax.bar(x_pos - w, g_d, width=w, color="#2ca02c", label="G drop %")
        ax.bar(x_pos, np.clip(bp_d, -10.0, 20.0), width=w, color="#1f77b4", label="BP drop %")
        ax.bar(x_pos + w, np.clip(rp_d, -10.0, 20.0), width=w, color="#d62728", label="RP drop %")
        ax.set_xticks(x_pos)
        ax.set_xticklabels([f"{t[k]:.1f}\ng={gates[k]}" for k in order], fontsize=7)
        ax.set_ylabel("Flux Drop (%)")
        ax.set_title("Top 6 Deepest Epochs: G vs BP vs RP Chromaticity")
        ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 3: Scan-angle dependence
    ax = axes[1, 0]
    ax.scatter(np.mod(psi, 180.0), dip_frac * 100.0, s=16, color="#336699", alpha=0.65, label="OOT")
    ax.scatter(np.mod(psi[dip_mask], 180.0), dip_frac[dip_mask] * 100.0, s=36, color="#d62728", label="Dip epochs")
    ax.axhline(0.0, color="k", ls="--", lw=0.8)
    ax.set_xlabel("Scan Position Angle ψ mod 180° (deg)")
    ax.set_ylabel("G Flux Drop (%)")
    ax.set_title(f"Scan-Angle Axial Check (R_ax_all={r_axial_all:.2f}, R_ax_dip={r_axial_dip:.2f}, span={psi_dip_span:.1f}°)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 4: Multi-band scatter + diagnostic text
    ax = axes[1, 1]
    if np.isfinite(bp_oot) and np.isfinite(rp_oot):
        bp_arr = ((bp_oot - bp_f) / bp_oot) * 100.0
        rp_arr = ((rp_oot - rp_f) / rp_oot) * 100.0
        ax.scatter(bp_arr, rp_arr, s=14, color="#888888", alpha=0.5, label="OOT")
        ax.scatter(bp_arr[dip_mask], rp_arr[dip_mask], s=40, color="#d62728", label="Dip epochs")
        lim = max(1.5, float(np.nanpercentile(np.abs(dip_frac) * 100.0, 99)) * 2.2)
        ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.8, alpha=0.6)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xlabel("BP Flux Drop (%)")
        ax.set_ylabel("RP Flux Drop (%)")
        ax.set_title(f"BP vs RP Drop (chrom_confirmed={chrom_confirmed})")
        ax.legend(fontsize=8, loc="upper left")
    sim_txt = cat_info.get("simbad", {}).get("main_id", "none")
    sim_ot = cat_info.get("simbad", {}).get("otype", "")
    rv_err = gaia_extra.get("radial_velocity_error", np.nan)
    rv_gof = gaia_extra.get("rv_renormalised_gof", np.nan)
    n_nb3 = sum(1 for nb in cat_info.get("gaia_neighbors", []) if isinstance(nb, dict) and nb.get("sep_arcsec", 99) <= 3.0)
    txt_box = (
        f"SIMBAD: {sim_txt} ({sim_ot})\n"
        f"RV_err={rv_err:.2f} km/s, RV_rgof={rv_gof:.2f} | LS_max={ls_max_power:.2f}\n"
        f"Implied Rp≈{rp_rjup:.2f} R_Jup (R*≈{r_star:.2f} R_sun)\n"
        f"Alias: {_check_period_alias(bls_p)} | Gaia nb<3\": {n_nb3}\n"
        f"Gate/gcls sw in dip: {gate_sw_dip}/{gcls_sw_dip}"
    )
    ax.text(0.03, 0.04, txt_box, transform=ax.transAxes, fontsize=7.3, family="monospace",
            bbox=dict(boxstyle="round", facecolor="#f8f9fa", alpha=0.9))
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plot_path = PLOT_DIR / f"transit_{sid}.png"
    fig.savefig(plot_path)
    plt.close(fig)

    return {
        "source_id": sid,
        "dimming_mode": mode,
        "n_epochs_ok": int(len(t)),
        "n_epochs_in_dip": n_ep_dip,
        "n_visits_025d_in_dip": n_vis_025d,
        "n_visits_2d_in_dip": n_vis_2d,
        "n_coherent_pair_dips": n_pair_dips,
        "max_dip_pct": round(max_dip * 100.0, 3),
        "med_dip_pct": round(g_dip_med * 100.0, 3),
        "max_brt_pct": round(max_brt * 100.0, 3),
        "dip_to_brt_ratio": round(dip_to_brt, 2),
        "ls_max_power": round(ls_max_power, 3),
        "ls_best_period_d": round(ls_best_p, 4),
        "bls_period_d": None if not np.isfinite(bls_p) else round(bls_p, 5),
        "bls_duration_hr": None if not np.isfinite(bls_dur) else round(bls_dur * 24.0, 2),
        "bls_depth_pct": None if not np.isfinite(bls_depth) else round(bls_depth * 100.0, 3),
        "lov_snr": None if not np.isfinite(lov_snr) else round(lov_snr, 2),
        "dip_shape": shape_lbl,
        "depth_ratio_2_to_1": round(depth_ratio_2_to_1, 3),
        "bp_drop_med_pct": None if not np.isfinite(bp_drop_frac) else round(bp_drop_frac * 100.0, 3),
        "rp_drop_med_pct": None if not np.isfinite(rp_drop_frac) else round(rp_drop_frac * 100.0, 3),
        "bp_max_drop_pct": None if not np.isfinite(bp_max_drop) else round(bp_max_drop * 100.0, 3),
        "rp_max_drop_pct": None if not np.isfinite(rp_max_drop) else round(rp_max_drop * 100.0, 3),
        "chromatic_confirmed_bprp": chrom_confirmed,
        "implied_r_star_rsun": round(r_star, 2),
        "implied_rp_rjup": round(rp_rjup, 2),
        "period_alias_flag": _check_period_alias(bls_p),
        "r2_scan_24": round(r2_harm, 3),
        "r_psi_all": round(r_psi_all, 3),
        "r_psi_dip": round(r_psi_dip, 3),
        "r_axial_all": round(r_axial_all, 3),
        "r_axial_dip": round(r_axial_dip, 3),
        "psi180_span_deg": round(psi_dip_span, 1),
        "gate_sw_in_dip": gate_sw_dip,
        "gcls_sw_in_dip": gcls_sw_dip,
        "n_gates_total": n_gates_tot,
        "n_gcls_total": n_gcls_tot,
        "plot_file": plot_path.name,
    }


def _analyze_orbit_star(
    row: pd.Series,
    g: pd.DataFrame,
    cat_info: Dict,
    gaia_extra: Dict,
) -> Dict:
    sid = int(row["source_id"])
    t = g["t_days"].to_numpy(dtype=float)
    dt_yr = g["dt_yr"].to_numpy(dtype=float)
    w_al = g["w_al_mas"].to_numpy(dtype=float)
    sig_al = g["sigma_al_formal_mas"].to_numpy(dtype=float)
    psi = g["psi_deg"].to_numpy(dtype=float)
    pi_al = g["parallax_factor_al"].to_numpy(dtype=float)
    dist_pc = float(row["distance_pc"])
    sig35 = float(row["astro_scanangle_sig35"]) if pd.notna(row["astro_scanangle_sig35"]) else np.nan

    res = analyze_star_astrometric_orbit(t, dt_yr, w_al, sig_al, psi, pi_al, distance_pc=dist_pc, scanangle_sig35=sig35)
    p_d = float(res["period_d"])
    ecc = float(res["eccentricity"])
    a0_mas = float(res["a0_mas"])
    a0_au = float(res["a0_au"])
    inc_deg = float(res["inclination_deg"])
    baseline = float(np.ptp(t))
    n_cycles = baseline / max(p_d, 1e-6)

    # Reconstruct residuals before/after orbit fit
    psi_rad = np.deg2rad(psi)
    s_psi, c_psi = np.sin(psi_rad), np.cos(psi_rad)
    sig_eff = np.sqrt(sig_al ** 2 + 0.0336 ** 2)
    sqrt_w = 1.0 / np.maximum(sig_eff, 1e-6)
    X0 = _build_5p_plus_harmonics(dt_yr, psi_rad, pi_al, len(t))
    Xw = X0 * sqrt_w[:, None]
    yw = w_al * sqrt_w
    Q, _ = np.linalg.qr(Xw, mode="reduced")
    r0_w = yw - Q @ (Q.T @ yw)
    r0_mas = r0_w / sqrt_w

    # Periodogram for plotting
    periods = np.exp(np.linspace(np.log(10.0), np.log(max(30.0, 1.05 * baseline)), 600))
    dchi2_grid, _ = _circular_periodogram_fast(t, sqrt_w, r0_w, Q, s_psi, c_psi, periods)

    # Best eccentric orbit residual
    best_dc, best_th, best_t0 = -1.0, np.zeros(4), 0.0
    for t0_c in np.linspace(0.0, p_d, 32, endpoint=False):
        dc, th = _eval_eccentric_orbit(t, sqrt_w, r0_w, Q, s_psi, c_psi, p_d, ecc, float(t0_c))
        if dc > best_dc:
            best_dc, best_th, best_t0 = dc, th, float(t0_c)

    # Compute predicted orbital AL shift
    mean_anom = 2.0 * np.pi * (t - best_t0) / p_d
    e_anom = _solve_kepler_halley(mean_anom, ecc)
    X_orb = np.cos(e_anom) - ecc
    Y_orb = np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(e_anom)
    A, B, F_ti, G = [float(x) for x in best_th]
    dx_mas = B * X_orb + G * Y_orb
    dy_mas = A * X_orb + F_ti * Y_orb
    w_orb_pred = dx_mas * s_psi + dy_mas * c_psi
    # Project out nuisance from prediction for exact comparison
    w_orb_proj = (w_orb_pred * sqrt_w - Q @ (Q.T @ (w_orb_pred * sqrt_w))) / sqrt_w
    r_after_mas = r0_mas - w_orb_proj

    # Phase coverage
    phases = np.sort(np.mod((t - best_t0) / p_d, 1.0))
    phase_gaps = np.diff(np.append(phases, phases[0] + 1.0))
    max_phase_gap = float(np.max(phase_gaps))

    # Minimum companion mass estimate (dark companion): a0_au = (M2 / (M1+M2)) * a_tot, a_tot^3 = (M1+M2) * P_yr^2
    # -> M2^3 / (M1+M2)^2 = a0_au^3 / P_yr^2
    p_yr = p_d / 365.25
    m1 = 0.85  # K/G dwarf rough primary mass
    tic_recs = cat_info.get("vizier", {}).get("tic82", [])
    if tic_recs and isinstance(tic_recs[0], dict) and tic_recs[0].get("Mass") is not None:
        try:
            m1 = float(tic_recs[0]["Mass"])
        except Exception:
            pass
    mass_func = (a0_au ** 3) / max(p_yr ** 2, 1e-12)
    # Solve M2^3 - mass_func * (M1 + M2)^2 = 0
    m2_grid = np.logspace(-3, 1.5, 5000)
    lhs = (m2_grid ** 3) / ((m1 + m2_grid) ** 2)
    m2_msun = float(m2_grid[np.argmin(np.abs(lhs - mass_func))])

    # Plot 4-panel orbit figure
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), dpi=130)
    fig.suptitle(
        f"Gaia DR4 {sid} | astrometric_orbit ({row['max_significance']:.2f}σ) | "
        f"P={p_d:.2f} d, e={ecc:.2f}, a0={a0_mas:.2f} mas ({a0_au:.3f} AU), RUWE={row['ruwe']}",
        fontsize=10, fontweight="bold",
    )

    ax = axes[0, 0]
    ax.errorbar(t, r0_mas, yerr=sig_eff, fmt="o", ms=4, color="#336699", label=f"Pre-orbit (RMS={np.std(r0_mas):.2f} mas)")
    ax.plot(t, w_orb_proj, "s", ms=3.5, color="#d62728", alpha=0.8, label="Keplerian AL model")
    ax.set_xlabel("Time (days since J2010.0 TCB)")
    ax.set_ylabel("AL Residual (mas)")
    ax.set_title(f"AL Residuals vs Time (baseline={baseline:.0f} d, {n_cycles:.1f} cycles)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    ph_grid = np.linspace(0, 2 * np.pi, 300)
    E_g = _solve_kepler_halley(ph_grid, ecc)
    Xg = np.cos(E_g) - ecc
    Yg = np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(E_g)
    ax.plot(B * Xg + G * Yg, A * Xg + F_ti * Yg, "-", color="#d62728", lw=1.5, label="Sky photocenter orbit")
    ax.scatter(dx_mas, dy_mas, c=np.mod((t - best_t0) / p_d, 1.0), cmap="viridis", s=25, zorder=5)
    ax.plot(0, 0, "k+", ms=8)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("Δα* (mas)")
    ax.set_ylabel("Δδ (mas)")
    ax.set_title(f"Reconstructed Orbit (max phase gap={max_phase_gap:.2f}, M2_min≈{m2_msun:.2f} M☉)")
    ax.grid(alpha=0.25)

    ax = axes[1, 0]
    ax.semilogx(periods, dchi2_grid, color="#336699", lw=1.2)
    ax.axvline(p_d, color="#d62728", ls="--", lw=1.2, label=f"Best P={p_d:.1f} d")
    for hp in AO_HARM_P:
        ax.axvline(hp, color="gray", ls=":", lw=0.7, alpha=0.6)
    ax.set_xlabel("Period (days)")
    ax.set_ylabel("Circular Δχ²")
    ax.set_title("Astrometric Orbit Periodogram (dashed gray = scan harmonics)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    ax.scatter(np.mod(psi, 180.0), r0_mas, s=22, color="#336699", alpha=0.7, label="Before orbit")
    ax.scatter(np.mod(psi, 180.0), r_after_mas, s=22, color="#2ca02c", alpha=0.7, label=f"After orbit (RMS={np.std(r_after_mas):.2f} mas)")
    ax.axhline(0, color="k", ls="--", lw=0.8)
    ax.set_xlabel("Scan Angle ψ mod 180° (deg)")
    ax.set_ylabel("AL Residual (mas)")
    ax.set_title("Scan-Angle Residual Check")
    ax.legend(fontsize=8)
    rv_err = gaia_extra.get("radial_velocity_error", np.nan)
    rv_gof = gaia_extra.get("rv_renormalised_gof", np.nan)
    aen = gaia_extra.get("astrometric_excess_noise", np.nan)
    agof = gaia_extra.get("astrometric_gof_al", np.nan)
    txt_box = (
        f"astrom_params={row['astrometric_params']}, RUWE={row['ruwe']}\n"
        f"AEN={aen:.3f} mas, GOF_AL={agof:.1f}\n"
        f"RV_err={rv_err:.2f} km/s, RV_rgof={rv_gof:.2f}\n"
        f"sig35={sig35:.2f}, M1≈{m1:.2f} -> M2_dark≈{m2_msun:.2f} M☉"
    )
    ax.text(0.03, 0.04, txt_box, transform=ax.transAxes, fontsize=7.5, family="monospace",
            bbox=dict(boxstyle="round", facecolor="#f8f9fa", alpha=0.9))
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plot_path = PLOT_DIR / f"orbit_{sid}.png"
    fig.savefig(plot_path)
    plt.close(fig)

    return {
        "source_id": sid,
        "n_epochs_ok": int(len(t)),
        "baseline_d": round(baseline, 1),
        "period_d": round(p_d, 3),
        "n_orbital_cycles": round(n_cycles, 2),
        "max_phase_gap": round(max_phase_gap, 3),
        "eccentricity": round(ecc, 3),
        "a0_mas": round(a0_mas, 3),
        "a0_au": round(a0_au, 4),
        "inclination_deg": round(inc_deg, 1),
        "rms_before_mas": round(float(np.std(r0_mas)), 3),
        "rms_after_mas": round(float(np.std(r_after_mas)), 3),
        "implied_m1_msun": round(m1, 2),
        "implied_m2_dark_msun": round(m2_msun, 3),
        "astrometric_excess_noise_mas": None if pd.isna(aen) else round(float(aen), 3),
        "astrometric_gof_al": None if pd.isna(agof) else round(float(agof), 1),
        "plot_file": plot_path.name,
    }


def _analyze_dyson_star(
    row: pd.Series,
    cat_info: Dict,
    gaia_extra: Dict,
) -> Dict:
    sid = int(row["source_id"])
    aw_recs = cat_info.get("vizier", {}).get("allwise", [])
    mast_ps1 = cat_info.get("mast_ps1_dr2", [])
    gaia_nbs = cat_info.get("gaia_neighbors", [])

    aw0 = aw_recs[0] if (aw_recs and isinstance(aw_recs[0], dict) and "error" not in aw_recs[0]) else {}
    w1 = float(aw0["W1mag"]) if aw0.get("W1mag") is not None else np.nan
    w2 = float(aw0["W2mag"]) if aw0.get("W2mag") is not None else np.nan
    w3 = float(aw0["W3mag"]) if aw0.get("W3mag") is not None else np.nan
    w4 = float(aw0["W4mag"]) if aw0.get("W4mag") is not None else np.nan
    w1e = float(aw0["e_W1mag"]) if aw0.get("e_W1mag") is not None else 0.03
    w2e = float(aw0["e_W2mag"]) if aw0.get("e_W2mag") is not None else 0.03
    w3e = float(aw0["e_W3mag"]) if aw0.get("e_W3mag") is not None else 0.10
    w4e = float(aw0["e_W4mag"]) if aw0.get("e_W4mag") is not None else 0.30
    w3snr = round(1.085736 / w3e, 1) if (aw0.get("e_W3mag") is not None and w3e > 0) else None
    w4snr = round(1.085736 / w4e, 1) if (aw0.get("e_W4mag") is not None and w4e > 0) else None
    jmag = float(aw0["Jmag"]) if aw0.get("Jmag") is not None else np.nan
    hmag = float(aw0["Hmag"]) if aw0.get("Hmag") is not None else np.nan
    kmag = float(aw0["Kmag"]) if aw0.get("Kmag") is not None else np.nan

    # Neighbor counts inside WISE W3 (6.5") and W4 (12") beams
    nb_gaia_6p5 = [n for n in gaia_nbs if isinstance(n, dict) and n.get("sep_arcsec", 99) <= 6.5]
    nb_gaia_12 = [n for n in gaia_nbs if isinstance(n, dict) and n.get("sep_arcsec", 99) <= 12.0]
    # Real MAST PS1 DR2 neighbors (exclude target within 0.5", require nDetections >= 3 or optical mag)
    ps1_target = next((p for p in mast_ps1 if p.get("sep_arcsec", 99) <= 0.5), {})
    ps1_real_nbs = [
        p for p in mast_ps1
        if p.get("sep_arcsec", 99) > 0.5
        and (p.get("nDetections", 0) >= 3 or p.get("gMeanPSFMag") is not None or p.get("rMeanPSFMag") is not None or p.get("iMeanPSFMag") is not None)
    ]
    nb_ps1_6p5 = [p for p in ps1_real_nbs if p.get("sep_arcsec", 99) <= 6.5]
    nb_ps1_12 = [p for p in ps1_real_nbs if p.get("sep_arcsec", 99) <= 12.0]
    nb_aw_15 = [n for n in aw_recs[1:] if isinstance(n, dict) and n.get("_r", 99) is not None and float(n["_r"]) <= 15.0]

    ps_i_minus_ik = ps1_target.get("i_psf_minus_kron")
    ps_i_minus_ik = float(ps_i_minus_ik) if ps_i_minus_ik is not None else np.nan

    # SED plot + 15" sky/blend map
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9), dpi=130)
    fig.suptitle(
        f"Gaia DR4 {sid} | dyson_ir_excess ({row['max_significance']:.2f}σ) | "
        f"{row['allwise_designation']}, b={row['b']:.2f}°, d={row['distance_pc']:.1f} pc, RUWE={row['ruwe']:.2f}",
        fontsize=10, fontweight="bold",
    )

    # Panel 1: Optical-to-MIR SED (lambda * F_lambda)
    ax = axes[0]
    bands = [
        ("BP", 0.5036, row.get("phot_bp_mean_mag", np.nan), 0.02, 3370.0),
        ("G",  0.6218, row.get("phot_g_mean_mag", np.nan),  0.02, 3229.0),
        ("RP", 0.7769, row.get("phot_rp_mean_mag", np.nan), 0.02, 2555.0),
        ("J",  1.235,  jmag, 0.03, 1594.0),
        ("H",  1.662,  hmag, 0.03, 1024.0),
        ("Ks", 2.159,  kmag, 0.03, 666.7),
        ("W1", 3.3526, w1, w1e, 309.54),
        ("W2", 4.6028, w2, w2e, 171.787),
        ("W3", 11.5608, w3, w3e, 31.674),
        ("W4", 22.0883, w4, w4e, 8.363),
    ]
    lams, f_nu, f_err, lbls = [], [], [], []
    for nm, lam, mag, merr, f0_jy in bands:
        if pd.notna(mag) and np.isfinite(float(mag)):
            val = f0_jy * (10.0 ** (-0.4 * float(mag)))
            err = val * 0.921 * max(float(merr), 0.02)
            lams.append(lam)
            f_nu.append(val)
            f_err.append(err)
            lbls.append(nm)
    lams = np.array(lams)
    nu_fnu = (3e14 / lams) * np.array(f_nu) * 1e-23
    nu_fnu_err = (3e14 / lams) * np.array(f_err) * 1e-23
    ax.errorbar(lams, nu_fnu, yerr=nu_fnu_err, fmt="o", ms=5.5, color="#1f77b4", label="Observed SED")
    teff = float(row["teff"]) if pd.notna(row["teff"]) else 4500.0
    lam_grid = np.logspace(np.log10(0.4), np.log10(30.0), 200)
    b_phot = (1.0 / (lam_grid ** 4)) / np.expm1(np.clip(14387.77 / (lam_grid * teff), 1e-4, 500.0))
    if np.any(lams >= 1.0) and np.any(lams <= 3.5):
        anchor_m = (lams >= 1.0) & (lams <= 3.5)
        b_anc = (1.0 / (lams[anchor_m] ** 4)) / np.expm1(np.clip(14387.77 / (lams[anchor_m] * teff), 1e-4, 500.0))
        scale = float(np.median(nu_fnu[anchor_m] / b_anc))
        ax.loglog(lam_grid, scale * b_phot, "k--", lw=1.0, label=f"Photosphere BB ({teff:.0f} K)")
    for l0, y0, lb in zip(lams, nu_fnu, lbls):
        ax.annotate(lb, (l0, y0), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Wavelength (μm)")
    ax.set_ylabel("ν F_ν (erg s⁻¹ cm⁻²)")
    ax.set_title(f"SED: z13={row['z_w1_w3']:.2f}, z14={row['z_w1_w4']:.2f}, γ={row['gamma_ir']:.4f}, T_D={row['t_dyson_k']:.0f} K", fontsize=9.5)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, which="both")

    # Panel 2: 15-arcsec WISE beam & neighbor blend check
    ax = axes[1]
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(6.5 * np.cos(th), 6.5 * np.sin(th), "--", color="#ff7f0e", lw=1.2, label='W3 FWHM (6.5")')
    ax.plot(12.0 * np.cos(th), 12.0 * np.sin(th), ":", color="#d62728", lw=1.2, label='W4 FWHM (12.0")')
    ax.scatter([0], [0], marker="*", s=160, color="#1f77b4", zorder=6, label=f"Target (G={row['phot_g_mean_mag']:.1f})")
    # Plot MAST PS1 DR2 neighbors at exact (dra, ddec)
    if nb_ps1_12:
        ax.scatter(
            [p["dra_arcsec"] for p in nb_ps1_12],
            [p["ddec_arcsec"] for p in nb_ps1_12],
            marker="D", s=32, color="#9467bd", alpha=0.85, zorder=4, label="PS1 DR2 nb (mag/n≥3)",
        )
        for p in nb_ps1_12[:6]:
            mag_s = f"i={p['iMeanPSFMag']:.1f}" if p.get("iMeanPSFMag") is not None else (f"r={p['rMeanPSFMag']:.1f}" if p.get("rMeanPSFMag") is not None else f"n={p['nDetections']}")
            ext_s = f" ext={p['i_psf_minus_kron']:+.2f}" if p.get("i_psf_minus_kron") is not None and p["i_psf_minus_kron"] > 0.3 else ""
            ax.annotate(f"PS1 {p['sep_arcsec']:.1f}\"\n{mag_s}{ext_s}", (p["dra_arcsec"], p["ddec_arcsec"]),
                        textcoords="offset points", xytext=(4, -10), fontsize=6.0, color="#4a148c")
    # Plot Gaia DR4 neighbors (with exact sep; azimuth spread if dra/ddec absent)
    for k, nb in enumerate(gaia_nbs[:12]):
        if "sep_arcsec" not in nb:
            continue
        ang = 2 * np.pi * k / max(len(gaia_nbs[:12]), 1)
        r_s = nb["sep_arcsec"]
        gx, gy = r_s * np.cos(ang), r_s * np.sin(ang)
        ax.scatter([gx], [gy], s=48, color="#2ca02c", zorder=5, label="Gaia DR4 nb" if k == 0 else None)
        qso_tag = f"\nQSO p={nb['p_qso']:.2f}" if nb.get("p_qso") and float(nb["p_qso"]) > 0.5 else ""
        ax.annotate(f"G={nb['g_mag']} ({r_s:.1f}\"){qso_tag}", (gx, gy),
                    textcoords="offset points", xytext=(4, 4), fontsize=6.3, color="#1b5e20")
    ax.set_xlim(-15.5, 15.5)
    ax.set_ylim(-15.5, 15.5)
    ax.set_aspect("equal")
    ax.set_xlabel("ΔRA cos(Dec) / Offset (arcsec)")
    ax.set_ylabel("ΔDec / Offset (arcsec)")
    ax.set_title(f'WISE Beam: Gaia<6.5"/12"={len(nb_gaia_6p5)}/{len(nb_gaia_12)} | PS1<6.5"/12"={len(nb_ps1_6p5)}/{len(nb_ps1_12)}', fontsize=9.2)
    ps_ext_str = f"{ps_i_minus_ik:+.3f}" if np.isfinite(ps_i_minus_ik) else "N/A"
    info_txt = (
        f"W1-W2={w1-w2:.3f}, W1-W3={w1-w3:.3f}, W1-W4={w1-w4:.3f}\n"
        f"W3snr≈{w3snr}, W4snr≈{w4snr} | qph={aw0.get('qph')}\n"
        f"ccf={aw0.get('ccf')}, ex={aw0.get('ex')}, var={aw0.get('var')} | AW nb<15\": {len(nb_aw_15)}\n"
        f"PS1 target i_psf-i_kron={ps_ext_str}"
    )
    ax.text(0.02, 0.02, info_txt, transform=ax.transAxes, fontsize=7.0, family="monospace",
            bbox=dict(boxstyle="round", facecolor="#f8f9fa", alpha=0.9))
    ax.legend(fontsize=7.2, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plot_path = PLOT_DIR / f"dyson_{sid}.png"
    fig.savefig(plot_path)
    plt.close(fig)

    return {
        "source_id": sid,
        "w1": None if not np.isfinite(w1) else round(w1, 3),
        "w2": None if not np.isfinite(w2) else round(w2, 3),
        "w3": None if not np.isfinite(w3) else round(w3, 3),
        "w4": None if not np.isfinite(w4) else round(w4, 3),
        "w1_w2": None if not (np.isfinite(w1) and np.isfinite(w2)) else round(w1 - w2, 3),
        "w1_w3": None if not (np.isfinite(w1) and np.isfinite(w3)) else round(w1 - w3, 3),
        "w1_w4": None if not (np.isfinite(w1) and np.isfinite(w4)) else round(w1 - w4, 3),
        "w3_w4": None if not (np.isfinite(w3) and np.isfinite(w4)) else round(w3 - w4, 3),
        "w3snr": w3snr,
        "w4snr": w4snr,
        "wise_qph": aw0.get("qph"),
        "wise_ext_flg": aw0.get("ex"),
        "wise_ccf": aw0.get("ccf"),
        "wise_var_flg": aw0.get("var"),
        "ps1_i_minus_ik": None if not np.isfinite(ps_i_minus_ik) else round(ps_i_minus_ik, 3),
        "n_gaia_nb_6p5arcsec": len(nb_gaia_6p5),
        "n_gaia_nb_12arcsec": len(nb_gaia_12),
        "n_ps1_nb_6p5arcsec": len(nb_ps1_6p5),
        "n_ps1_nb_12arcsec": len(nb_ps1_12),
        "n_allwise_nb_15arcsec": len(nb_aw_15),
        "nearest_gaia_nb": nb_gaia_12[0] if nb_gaia_12 else None,
        "nearest_ps1_nb": nb_ps1_12[0] if nb_ps1_12 else None,
        "plot_file": plot_path.name,
    }


def main() -> None:
    u = pd.read_csv(REPO_ROOT / "interim-33500" / "unexplained_forensic_241.csv")
    c33 = u[u["diagnostic_category"] == "genuinely_unexplained_clean"].copy().reset_index(drop=True)
    cats = json.loads((FUP_DIR / "followup_33_catalogs.json").read_text(encoding="utf-8"))
    gaia_ex = pd.read_csv(FUP_DIR / "gaia_dr4_extra_33.csv").set_index("source_id").to_dict(orient="index")

    # Load only needed batch parquets
    batch_cache: Dict[str, pd.DataFrame] = {}
    records: List[Dict] = []

    for idx, row in c33.iterrows():
        sid = int(row["source_id"])
        bid = str(row["batch_id"])
        method = str(row["methods_flagged"])
        cat_info = {
            "simbad": cats["simbad_cfa"].get(str(sid), {}),
            "vizier": cats["vizier_cfa"].get(str(sid), {}),
            "gaia_neighbors": cats["gaia_neighbors_15arcsec"].get(str(sid), []),
            "gaia_table_hits": cats["gaia_table_hits"].get(str(sid), []),
            "tess_sectors": cats["tess_sectors"].get(str(sid), []),
            "mast_ps1_dr2": cats.get("mast_ps1_dr2_dyson", {}).get(str(sid), []),
        }
        gex = gaia_ex.get(sid, {})

        if method in ("transit_dimming", "astrometric_orbit"):
            if bid not in batch_cache:
                batch_cache[bid] = pd.read_parquet(WORK_ROOT / "batches" / bid / "processed" / "transits_clean.parquet")
            df_b = batch_cache[bid]
            g = df_b[(df_b["source_id"] == sid) & (df_b["hygiene_ok"].astype(bool))].sort_values("t_days").copy()
            if method == "transit_dimming":
                ep = _analyze_transit_star(row, g, cat_info, gex)
            else:
                ep = _analyze_orbit_star(row, g, cat_info, gex)
        else:
            ep = _analyze_dyson_star(row, cat_info, gex)

        # Attach common catalog & RV metadata
        vsx = cat_info["vizier"].get("vsx", [])
        asassn = cat_info["vizier"].get("asassn", [])
        ztf = cat_info["vizier"].get("ztf_var", [])
        ogle = cat_info["vizier"].get("ogle_ecl", [])
        tic = cat_info["vizier"].get("tic82", [])
        sim = cat_info["simbad"]

        rec = {
            "source_id": sid,
            "batch_id": bid,
            "role": str(row["role"]),
            "method": method,
            "significance": round(float(row["max_significance"]), 2),
            "ra": round(float(row["ra"]), 5),
            "dec": round(float(row["dec"]), 5),
            "b_deg": round(float(row["b"]), 2),
            "g_mag": round(float(row["phot_g_mean_mag"]), 3),
            "bp_rp": round(float(row["bp_rp"]), 3),
            "distance_pc": round(float(row["distance_pc"]), 1),
            "ruwe": None if pd.isna(row["ruwe"]) else round(float(row["ruwe"]), 3),
            "rv_km_s": None if pd.isna(gex.get("radial_velocity", np.nan)) else round(float(gex["radial_velocity"]), 2),
            "rv_err_km_s": None if pd.isna(gex.get("radial_velocity_error", np.nan)) else round(float(gex["radial_velocity_error"]), 2),
            "rv_nb_transits": None if pd.isna(gex.get("rv_nb_transits", np.nan)) else int(gex["rv_nb_transits"]),
            "rv_renorm_gof": None if pd.isna(gex.get("rv_renormalised_gof", np.nan)) else round(float(gex["rv_renormalised_gof"]), 2),
            "rv_outlier_prob": None if pd.isna(gex.get("rv_single_outlier_probability", np.nan)) else round(float(gex["rv_single_outlier_probability"]), 4),
            "astrometric_gof_al": None if pd.isna(gex.get("astrometric_gof_al", np.nan)) else round(float(gex["astrometric_gof_al"]), 1),
            "simbad_id": sim.get("main_id", ""),
            "simbad_otype": sim.get("otype", ""),
            "simbad_sp": sim.get("sp_type", ""),
            "simbad_nbref": sim.get("nbref", 0),
            "vsx_match": str(vsx[0]) if vsx else "",
            "asassn_match": str(asassn[0]) if asassn else "",
            "ztf_var_match": str(ztf[0]) if ztf else "",
            "ogle_match": str(ogle[0]) if ogle else "",
            "gaia_extra_table_hits": "; ".join(cat_info["gaia_table_hits"]),
            "tic_id": tic[0].get("TIC") if (tic and isinstance(tic[0], dict)) else None,
            "tic_contratio": tic[0].get("contratio") if (tic and isinstance(tic[0], dict)) else None,
            "tess_sectors": ",".join(str(s) for s in cat_info["tess_sectors"] if s > 0),
            "n_gaia_nb_3arcsec": sum(1 for n in cat_info["gaia_neighbors"] if isinstance(n, dict) and n.get("sep_arcsec", 99) <= 3.0),
            "n_gaia_nb_10arcsec": sum(1 for n in cat_info["gaia_neighbors"] if isinstance(n, dict) and n.get("sep_arcsec", 99) <= 10.0),
            **ep,
        }
        records.append(rec)

    df_out = pd.DataFrame(records)
    df_out.to_csv(FUP_DIR / "followup_33_epoch_diagnostics.csv", index=False)
    (FUP_DIR / "followup_33_epoch_diagnostics.json").write_text(json.dumps(records, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"[DONE] Analyzed and plotted all {len(records)} stars -> {FUP_DIR / 'followup_33_epoch_diagnostics.csv'}", flush=True)


if __name__ == "__main__":
    main()
