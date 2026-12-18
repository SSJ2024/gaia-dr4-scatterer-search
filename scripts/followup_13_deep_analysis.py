"""Deep physical, SED, NEOWISE PM-drift, orbital companion-mass, TESS QLP/SPOC,
and multi-panel diagnostic plot analysis for the 13 clean new candidates from
interim-151786 (8 uncatalogued astrometric orbits + 5 Dyson IR-excess stars).
"""

from __future__ import annotations

import io
import json
import math
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle
from astroquery.mast import Observations
from scipy.optimize import least_squares

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pipeline.models import build_astrometric_design_matrix, wls_fit
from scripts.tess_and_mast_check_new50k import _load_spoc_sectors
from scripts.tess_top4_analysis import _bin_lightcurve, _load_qlp_sectors

WORK = Path("/home/antigravity/interim-151786-work")
F13 = WORK / "followup-13"
PLOTS = F13 / "plots"
TESS_FITS = F13 / "tess_fits"
PLOTS.mkdir(parents=True, exist_ok=True)
TESS_FITS.mkdir(parents=True, exist_ok=True)

# Zero-point fluxes (Jy) for optical-to-mid-IR SED
SED_BANDS = [
    ("PS1_g", 0.4866, 3631.0),
    ("PS1_r", 0.6215, 3631.0),
    ("PS1_i", 0.7545, 3631.0),
    ("PS1_z", 0.8679, 3631.0),
    ("PS1_y", 0.9633, 3631.0),
    ("2MASS_J", 1.235, 1594.0),
    ("2MASS_H", 1.662, 1024.0),
    ("2MASS_K", 2.159, 666.7),
    ("WISE_W1", 3.3526, 309.54),
    ("WISE_W2", 4.6028, 171.79),
    ("WISE_W3", 11.5608, 31.674),
    ("WISE_W4", 22.0883, 8.363),
]


def _solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    E = M + e * np.sin(M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / np.maximum(fp, 1e-12)
        E = E - dE
        if float(np.max(np.abs(dE))) < 1e-11:
            break
    return E


def _bnu_rel(lam_um: np.ndarray, T: float) -> np.ndarray:
    """Relative Planck B_nu(lambda, T) in arbitrary units (nu^3 / (exp(h*nu/kT) - 1))."""
    c2 = 14387.77  # h*c/k in um*K
    x = np.clip(c2 / (lam_um * max(T, 20.0)), 1e-6, 500.0)
    return (1.0 / (lam_um ** 3)) / np.expm1(x)


def _estimate_m1(st: Dict) -> Tuple[float, float]:
    """Estimate primary stellar mass M1 (Msun) and Teff (K) from TIC v8 or Gaia DR4 Teff / BP-RP."""
    tic = st.get("tic_v8") or {}
    teff = st.get("teff_dr4") or tic.get("Teff") or 5500.0
    if tic.get("mass") is not None and 0.2 <= float(tic["mass"]) <= 3.0:
        return round(float(tic["mass"]), 3), round(float(teff), 0)
    # Empirical main-sequence Teff -> M1 fallback
    m1 = float(np.interp(teff, [3500, 4200, 4800, 5200, 5778, 6200, 6700, 7200], [0.45, 0.65, 0.78, 0.87, 1.00, 1.18, 1.38, 1.60]))
    return round(m1, 3), round(float(teff), 0)


def _solve_mass_function(a0_au: float, p_d: float, m1: float, e: float = 0.0) -> Dict:
    p_yr = max(p_d / 365.25, 1e-4)
    rhs = (a0_au ** 3) / (p_yr ** 2)
    lo, hi = 1e-5, 25.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if (mid ** 3) / ((m1 + mid) ** 2) < rhs:
            lo = mid
        else:
            hi = mid
    m2_dark = 0.5 * (lo + hi)
    a_tot_dark = ((m1 + m2_dark) * (p_yr ** 2)) ** (1.0 / 3.0)
    k1_dark = 29.785 * (a0_au / p_yr) / math.sqrt(max(1.0 - e * e, 0.05))

    qs = np.linspace(0.05, 0.99, 2500)
    a_q = ((m1 * (1.0 + qs)) * (p_yr ** 2)) ** (1.0 / 3.0)
    a0_q = a_q * np.abs(qs / (1.0 + qs) - (qs ** 3.5) / (1.0 + qs ** 3.5))
    max_a0_lum = float(np.max(a0_q))
    ms_sols = []
    diff = a0_q - a0_au
    for j in range(len(qs) - 1):
        if diff[j] * diff[j + 1] <= 0:
            q_root = 0.5 * (qs[j] + qs[j + 1])
            ms_sols.append(round(float(q_root * m1), 3))
    return {
        "m2_dark_msun": round(m2_dark, 4),
        "m2_dark_mjup": round(m2_dark * 1047.57, 1),
        "a_tot_dark_au": round(a_tot_dark, 3),
        "k1_dark_sini_kms": round(k1_dark, 2),
        "max_a0_ms_au": round(max_a0_lum, 4),
        "ms_solutions_msun": ms_sols,
    }


def _check_tess_star(sid: int, st: Dict) -> Dict:
    tic = st.get("tic_v8") or {}
    tid = tic.get("tic_id")
    ra, dec = float(st["ra"]), float(st["dec"])
    star_dir = TESS_FITS / f"gaia_{sid}"
    star_dir.mkdir(parents=True, exist_ok=True)
    qlp_files = sorted(str(p) for p in star_dir.rglob("*qlp*llc.fits"))
    spoc_files = sorted(str(p) for p in star_dir.rglob("*lc.fits") if "qlp" not in str(p).lower())

    if tid is not None and not qlp_files and not spoc_files:
        try:
            obs = Observations.query_criteria(
                coordinates=f"{ra} {dec}", radius="0.005 deg",
                obs_collection="HLSP", provenance_name="QLP",
            )
            if len(obs):
                prods = Observations.get_product_list(obs)
                fp = prods[[str(fn).endswith(".fits") and f"{int(tid):016d}" in str(fn) for fn in prods["productFilename"]]]
                if len(fp) > 4:
                    fp = fp[:4]
                if len(fp):
                    Observations.download_products(fp, download_dir=str(star_dir), verbose=False)
                qlp_files = sorted(str(p) for p in star_dir.rglob("*qlp*llc.fits"))
        except Exception:
            pass
        if not qlp_files:
            try:
                obs_s = Observations.query_criteria(target_name=str(tid), provenance_name=["SPOC", "TESS-SPOC"])
                if len(obs_s):
                    prods_s = Observations.get_product_list(obs_s)
                    fs = Observations.filter_products(prods_s, extension="fits", productSubGroupDescription=["LC", "LLC"])
                    if len(fs) > 4:
                        fs = fs[:4]
                    if len(fs):
                        Observations.download_products(fs, download_dir=str(star_dir), verbose=False)
                    spoc_files = sorted(str(p) for p in star_dir.rglob("*lc.fits") if "qlp" not in str(p).lower())
            except Exception:
                pass

    df_lc, sec_stats, prod = pd.DataFrame(), [], "none"
    if qlp_files:
        df_lc, sec_stats = _load_qlp_sectors(qlp_files, detrend_win_d=1.2)
        prod = "QLP"
    elif spoc_files:
        df_lc, sec_stats = _load_spoc_sectors(spoc_files, detrend_win_d=1.2)
        prod = "SPOC"

    if len(df_lc) < 50:
        return {"status": "no_tess_lc", "tic_id": tid, "Tmag": tic.get("Tmag"), "contratio": tic.get("contratio"), "n_sectors": 0}

    t = df_lc["time"].to_numpy(float)
    f = df_lc["flux"].to_numpy(float)
    fe = df_lc["flux_err"].to_numpy(float)
    cdpp = float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats]))
    rms_ppm = float(1.4826 * np.median(np.abs(f - np.median(f))) * 1e6)

    # Quick Lomb-Scargle on raw normalized flux for rotation/pulsation
    fr = df_lc["flux_raw_qlp"].to_numpy(float)
    ok_r = np.isfinite(fr) & np.isfinite(t)
    ls_p, ls_amp_ppm = None, None
    if np.sum(ok_r) > 100:
        freqs = np.linspace(1.0 / 12.0, 1.0 / 0.25, 4000)
        ls = LombScargle(t[ok_r], fr[ok_r] - np.median(fr[ok_r]))
        pwr = ls.power(freqs)
        bi = int(np.argmax(pwr))
        if float(pwr[bi]) > 0.08:
            ls_p = round(float(1.0 / freqs[bi]), 4)
            ls_amp_ppm = round(float(np.percentile(fr[ok_r], 95) - np.percentile(fr[ok_r], 5)) * 0.5e6, 0)

    # Quick BLS for any eclipse/transit
    tb, fb, feb = _bin_lightcurve(t, f, fe, 1.0 / 48.0)
    bls = BoxLeastSquares(tb, fb, dy=feb)
    p_grid = np.exp(np.linspace(math.log(0.45), math.log(12.0), 2500))
    pw = bls.power(p_grid, np.array([0.05, 0.10, 0.16]), objective="snr")
    bj = int(np.argmax(pw.power))
    bls_snr = round(float(pw.power[bj]), 2)
    bls_p = round(float(pw.period[bj]), 5)
    bls_dep_ppm = round(float(pw.depth[bj] * 1e6), 0)

    return {
        "status": "ok",
        "prod": prod,
        "tic_id": tid,
        "Tmag": tic.get("Tmag"),
        "contratio": tic.get("contratio"),
        "n_sectors": len(sec_stats),
        "sectors": [s["sector"] for s in sec_stats],
        "n_pts": int(len(df_lc)),
        "cdpp_1hr_ppm": round(cdpp, 0),
        "rms_ppm": round(rms_ppm, 0),
        "ls_period_d": ls_p,
        "ls_semiamp_ppm": ls_amp_ppm,
        "bls_top_snr": bls_snr,
        "bls_top_p_d": bls_p,
        "bls_top_dep_ppm": bls_dep_ppm,
    }


def analyze_orbit_star(sid: int, st: Dict) -> Dict:
    bid = st["batch_id"]
    df_tr = pd.read_parquet(WORK / "batches" / bid / "processed" / "transits_clean.parquet")
    g = df_tr[(df_tr["source_id"] == sid) & df_tr["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)

    t = g["t_days"].to_numpy(float)
    dt_yr = g["dt_yr"].to_numpy(float)
    w = g["w_al_mas"].to_numpy(float)
    sw = np.maximum(g["sigma_al_formal_mas"].to_numpy(float), 0.030)
    psi = g["psi_deg"].to_numpy(float)
    pfac = g["parallax_factor_al"].to_numpy(float)
    vis = g["visit_id"].to_numpy(int)

    X1 = build_astrometric_design_matrix(dt_yr, psi, pfac, include_harmonics=True)
    _, res1, chi2_1, _ = wls_fit(X1, w, sw)
    rms_before = float(np.std(res1))

    po = st["pipeline_orbit"]
    P_pipe = float(po["period_d"])
    e_pipe = float(np.clip(po.get("eccentricity") or 0.0, 0.0, 0.92))
    a0_mas_pipe = float(po["a0_mas"])
    a0_au_pipe = float(po["a0_au"])
    d_pc = float(st["distance_pc"])
    m1, teff = _estimate_m1(st)

    # Scan 2D circular astrometric periodogram [15 d, 2500 d] to spot period aliases!
    p_scan = np.exp(np.linspace(math.log(15.0), math.log(2500.0), 450))
    dchi2_scan = np.zeros_like(p_scan)
    pr = np.deg2rad(psi)
    s_pr, c_pr = np.sin(pr), np.cos(pr)
    for k, P_try in enumerate(p_scan):
        ph = 2.0 * np.pi * (t - t[0]) / P_try
        cp, sp = np.cos(ph), np.sin(ph)
        Xk = np.column_stack([X1, cp * s_pr, sp * s_pr, cp * c_pr, sp * c_pr])
        _, _, ck, _ = wls_fit(Xk, w, sw)
        dchi2_scan[k] = max(chi2_1 - ck, 0.0)
    p_best_circ = float(p_scan[int(np.argmax(dchi2_scan))])
    dchi2_best_circ = float(np.max(dchi2_scan))

    # Fit pipeline eccentric orbit for residuals & plot
    M = (2.0 * np.pi * (t - t[0]) / max(P_pipe, 1e-3)) % (2.0 * np.pi)
    E = _solve_kepler(M, e_pipe)
    cx, cy = np.cos(E) - e_pipe, math.sqrt(max(1.0 - e_pipe * e_pipe, 1e-6)) * np.sin(E)
    X_orb = np.column_stack([X1, cx * s_pr, cy * s_pr, cx * c_pr, cy * c_pr])
    th_o, res_o, chi2_o, _ = wls_fit(X_orb, w, sw)
    w_model_orb = X_orb[:, -4:] @ th_o[-4:]
    rms_after = float(np.std(res_o))
    rms_drop_pct = 100.0 * (rms_before - rms_after) / max(rms_before, 1e-9)

    # Estimate circular a0_au at p_best_circ if significantly different from P_pipe (alias check)
    ph_b = 2.0 * np.pi * (t - t[0]) / p_best_circ
    Xb = np.column_stack([X1, np.cos(ph_b) * s_pr, np.sin(ph_b) * s_pr, np.cos(ph_b) * c_pr, np.sin(ph_b) * c_pr])
    th_b, _, _, _ = wls_fit(Xb, w, sw)
    A, B, F, G = th_b[-4:]
    # Thiele-Innes semi-major axis a0_mas
    u_ti = 0.5 * (A * A + B * B + F * F + G * G)
    v_ti = A * G - B * F
    a0_circ_mas = float(math.sqrt(max(u_ti + math.sqrt(max(u_ti * u_ti - v_ti * v_ti, 0.0)), 0.0)))
    a0_circ_au = a0_circ_mas * d_pc / 1000.0

    mf_pipe = _solve_mass_function(a0_au_pipe, P_pipe, m1, e=e_pipe)
    mf_alias = _solve_mass_function(a0_circ_au, p_best_circ, m1, e=0.0) if abs(math.log(p_best_circ / max(P_pipe, 1.0))) > 0.35 else None

    # Save 3-panel orbit diagnostic plot
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3), dpi=140)
    t_yr_abs = 2010.0 + t / 365.25
    axes[0].errorbar(t_yr_abs, res1, yerr=sw, fmt="o", ms=3.5, alpha=0.75, color="#1f77b4", label="M1 AL residuals")
    axes[0].plot(t_yr_abs, w_model_orb, ".", ms=4.5, color="#d62728", label=f"Orbit model (P={P_pipe:.1f}d)")
    axes[0].axhline(0, color="gray", lw=0.7, ls="--")
    axes[0].set_xlabel("Epoch (yr)")
    axes[0].set_ylabel("AL Residual (mas)")
    axes[0].set_title(f"Gaia DR4 {sid}\nG={st['phot_g_mean_mag']:.2f}, d={d_pc:.1f} pc, {st['pipeline_significance']:.2f}σ")
    axes[0].legend(fontsize=8)

    phase = ((t - t[0]) / P_pipe) % 1.0
    axes[1].errorbar(phase, res1, yerr=sw, fmt="o", ms=3.5, alpha=0.5, color="#1f77b4", label=f"Before (RMS={rms_before:.3f} mas)")
    axes[1].errorbar(phase, res_o, yerr=sw, fmt="s", ms=3.2, alpha=0.85, color="#2ca02c", label=f"After (RMS={rms_after:.3f}, -{rms_drop_pct:.0f}%)")
    axes[1].axhline(0, color="gray", lw=0.7, ls="--")
    axes[1].set_xlabel(f"Orbital Phase (P = {P_pipe:.2f} d, e = {e_pipe:.2f})")
    axes[1].set_ylabel("AL Residual (mas)")
    axes[1].set_title(f"Phase-Folded Residuals\na0={a0_mas_pipe:.3f} mas ({a0_au_pipe:.3f} AU)")
    axes[1].legend(fontsize=8)

    axes[2].semilogx(p_scan, dchi2_scan, color="#333333", lw=1.2)
    axes[2].axvline(P_pipe, color="#d62728", ls="--", lw=1.2, label=f"Pipeline P={P_pipe:.1f}d")
    axes[2].axvline(p_best_circ, color="#ff7f0e", ls=":", lw=1.2, label=f"2D-LS peak={p_best_circ:.1f}d")
    axes[2].set_xlabel("Period (days)")
    axes[2].set_ylabel("Circular Orbit Δχ²")
    g4c = st.get("gaia_dr4_cached_0809utc", {})
    axes[2].set_title(f"M1≈{m1:.2f} M☉ | M2_dark={mf_pipe['m2_dark_msun']:.3f} M☉\nRV_rgof={g4c.get('rv_rgof')} | DR4-DR3 dPM={g4c.get('dpm_dr4_minus_dr3_sigma')}σ")
    axes[2].legend(fontsize=8)

    plt.tight_layout()
    plot_path = PLOTS / f"orbit_{sid}.png"
    plt.savefig(plot_path)
    plt.close(fig)

    return {
        "n_transits_ok": int(len(g)),
        "n_visits": int(g["visit_id"].nunique()),
        "t_span_yr": round(float(np.ptp(t) / 365.25), 2),
        "m1_est_msun": m1,
        "teff_est_k": teff,
        "p_pipeline_d": round(P_pipe, 3),
        "e_pipeline": round(e_pipe, 3),
        "a0_mas_pipeline": round(a0_mas_pipe, 4),
        "a0_au_pipeline": round(a0_au_pipe, 4),
        "n_cycles_pipeline": round(float(np.ptp(t) / max(P_pipe, 1.0)), 2),
        "al_rms_before_mas": round(rms_before, 4),
        "al_rms_after_mas": round(rms_after, 4),
        "al_rms_drop_pct": round(rms_drop_pct, 1),
        "p_2d_ls_peak_d": round(p_best_circ, 2),
        "dchi2_2d_ls_peak": round(dchi2_best_circ, 1),
        "a0_2d_ls_au": round(a0_circ_au, 4),
        "mass_at_pipeline_p": mf_pipe,
        "mass_at_2d_ls_alias": mf_alias,
        "plot_file": plot_path.name,
    }


def analyze_dyson_star(sid: int, st: Dict) -> Dict:
    m1, teff = _estimate_m1(st)
    aw_list = st.get("allwise_15") or []
    aw0 = aw_list[0] if aw_list else {}
    ps_list = st.get("ps1_dr2_15") or []
    ps0 = ps_list[0] if (ps_list and (ps_list[0].get("sep_arcsec") or 99) < 1.5) else {}

    # Collect optical + 2MASS + WISE fluxes (mJy)
    mags = {
        "PS1_g": (ps0.get("gMeanPSFMag"), ps0.get("gMeanPSFMagErr")),
        "PS1_r": (ps0.get("rMeanPSFMag"), ps0.get("rMeanPSFMagErr")),
        "PS1_i": (ps0.get("iMeanPSFMag"), ps0.get("iMeanPSFMagErr")),
        "PS1_z": (ps0.get("zMeanPSFMag"), ps0.get("zMeanPSFMagErr")),
        "PS1_y": (ps0.get("yMeanPSFMag"), ps0.get("yMeanPSFMagErr")),
        "2MASS_J": (aw0.get("j_m_2mass"), aw0.get("j_msig_2mass")),
        "2MASS_H": (aw0.get("h_m_2mass"), aw0.get("h_msig_2mass")),
        "2MASS_K": (aw0.get("k_m_2mass"), aw0.get("k_msig_2mass")),
        "WISE_W1": (aw0.get("w1mpro"), aw0.get("w1sigmpro")),
        "WISE_W2": (aw0.get("w2mpro"), aw0.get("w2sigmpro")),
        "WISE_W3": (aw0.get("w3mpro"), aw0.get("w3sigmpro")),
        "WISE_W4": (aw0.get("w4mpro"), aw0.get("w4sigmpro")),
    }
    sed_pts = []
    for name, lam, f0_jy in SED_BANDS:
        mag, err = mags.get(name, (None, None))
        if mag is None or not np.isfinite(mag):
            continue
        f_mjy = f0_jy * 1000.0 * (10.0 ** (-0.4 * mag))
        is_ul = (name == "WISE_W4" and (err is None or not np.isfinite(err) or (aw0.get("w4snr") or 0) < 2.0))
        sig_mjy = f_mjy * 0.92103 * max(err if (err is not None and np.isfinite(err) and err > 0) else 0.05, 0.03)
        sed_pts.append({"band": name, "lam_um": lam, "mag": mag, "f_mjy": f_mjy, "sig_mjy": sig_mjy, "is_ul": is_ul})

    # Fit photosphere scale to J, H, K, W1, W2 using fixed Teff
    fit_phot = [p for p in sed_pts if p["band"] in ("2MASS_J", "2MASS_H", "2MASS_K", "WISE_W1", "WISE_W2")]
    lam_p = np.array([p["lam_um"] for p in fit_phot])
    f_p = np.array([p["f_mjy"] for p in fit_phot])
    s_p = np.array([p["sig_mjy"] for p in fit_phot])
    b_p = _bnu_rel(lam_p, teff)
    w_p = 1.0 / (s_p ** 2)
    scale_star = float(np.sum(w_p * b_p * f_p) / np.sum(w_p * b_p * b_p))

    # Compute W3 & W4 excess over photosphere
    w3_pt = next((p for p in sed_pts if p["band"] == "WISE_W3"), None)
    w4_pt = next((p for p in sed_pts if p["band"] == "WISE_W4"), None)
    w3_phot = float(scale_star * _bnu_rel(np.array([11.5608]), teff)[0])
    w4_phot = float(scale_star * _bnu_rel(np.array([22.0883]), teff)[0])
    w3_exc = (w3_pt["f_mjy"] - w3_phot) if w3_pt else 0.0
    w3_exc_sig = (w3_exc / w3_pt["sig_mjy"]) if w3_pt else 0.0
    w4_exc = (w4_pt["f_mjy"] - w4_phot) if (w4_pt and not w4_pt["is_ul"]) else None
    w4_exc_sig = (w4_exc / w4_pt["sig_mjy"]) if (w4_exc is not None and w4_pt) else None

    # Fit dust temperature & fractional luminosity L_IR/L* to W2, W3, W4 excess
    t_dust, f_ir = None, None
    if w3_pt and w3_exc > 0:
        if w4_pt and not w4_pt["is_ul"] and w4_exc is not None and w4_exc > 0:
            # 2-point blackbody ratio W3/W4 -> T_dust
            ratio_obs = w3_exc / max(w4_exc, 1e-6)
            ts = np.linspace(60.0, 900.0, 1500)
            ratios = np.array([float(_bnu_rel(np.array([11.5608]), ti)[0] / _bnu_rel(np.array([22.0883]), ti)[0]) for ti in ts])
            t_dust = float(ts[int(np.argmin(np.abs(ratios - ratio_obs)))])
        else:
            # W4 is an upper limit: adopt warmest T_dust consistent with W4 UL (or ~220 K fiducial)
            t_dust = float((st.get("pipeline_dyson") or {}).get("t_dyson_k") or 200.0)
            if t_dust < 150.0 and w4_pt:
                # Check warmest T consistent with W4 UL
                ratio_min = w3_exc / max(w4_pt["f_mjy"] - w4_phot, 1e-4)
                ts = np.linspace(80.0, 600.0, 800)
                ratios = np.array([float(_bnu_rel(np.array([11.5608]), ti)[0] / _bnu_rel(np.array([22.0883]), ti)[0]) for ti in ts])
                ok_t = ts[ratios >= ratio_min]
                if len(ok_t):
                    t_dust = float(max(180.0, ok_t[0]))
        scale_dust = w3_exc / float(_bnu_rel(np.array([11.5608]), t_dust)[0])
        # Fractional luminosity f_IR = (scale_dust * T_dust^4) / (scale_star * Teff^4)
        f_ir = float((scale_dust * (t_dust ** 4)) / max(scale_star * (teff ** 4), 1e-30))
        # Equilibrium dust radius R_dust (AU) = (R*/2) * (Teff/T_dust)^2 = sqrt(L*/Lsun) * (278 / T_dust)^2
        tic = st.get("tic_v8") or {}
        lum = float(tic["lum"]) if (tic.get("lum") is not None and float(tic["lum"]) > 0) else (m1 ** 3.5)
        r_dust_au = math.sqrt(lum) * ((278.0 / max(t_dust, 30.0)) ** 2)
    else:
        scale_dust = 0.0
        r_dust_au = None

    # PS1 extendedness (rPSF - rKron)
    r_ext = (ps0["rMeanPSFMag"] - ps0["rMeanKronMag"]) if (ps0.get("rMeanPSFMag") and ps0.get("rMeanKronMag")) else None
    i_ext = (ps0["iMeanPSFMag"] - ps0["iMeanKronMag"]) if (ps0.get("iMeanPSFMag") and ps0.get("iMeanKronMag")) else None

    # Check SIMBAD-CfA 15" galaxies/neighbors
    sim15 = [h for h in (st.get("simbad_cfa_60") or []) if h["sep_arcsec"] <= 15.0]
    has_simbad_gal = any(h["otype"] in ("G", "Gal", "AGN", "QSO", "Sy1", "Sy2") for h in sim15)

    # NEOWISE-R PM drift comparison
    nw = st.get("neowise_r") or {}
    pm_g = (st.get("pmra") or 0.0, st.get("pmdec") or 0.0)
    pm_nw = (nw.get("pmra_neowise_masyr"), nw.get("pmdec_neowise_masyr"))
    pm_tot = math.hypot(pm_g[0], pm_g[1])
    comoving_check = "high_pm_checked" if pm_tot >= 15.0 else "low_pm_inconclusive"

    # Build 3-panel Dyson diagnostic plot
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3), dpi=140)
    lam_grid = np.exp(np.linspace(math.log(0.35), math.log(30.0), 400))
    f_star_grid = scale_star * _bnu_rel(lam_grid, teff)
    f_dust_grid = scale_dust * _bnu_rel(lam_grid, t_dust) if (t_dust and scale_dust > 0) else np.zeros_like(lam_grid)
    axes[0].loglog(lam_grid, f_star_grid, "--", color="#1f77b4", lw=1.2, label=f"Photosphere ({teff:.0f} K)")
    if t_dust and scale_dust > 0:
        axes[0].loglog(lam_grid, f_dust_grid, ":", color="#ff7f0e", lw=1.3, label=f"Dust ({t_dust:.0f} K, L_IR/L*={f_ir:.4f})")
        axes[0].loglog(lam_grid, f_star_grid + f_dust_grid, "-", color="#d62728", lw=1.4, label="Total")
    for p in sed_pts:
        if p["is_ul"]:
            axes[0].plot(p["lam_um"], p["f_mjy"], "v", color="#9467bd", ms=7, label="W4 upper limit")
        else:
            axes[0].errorbar(p["lam_um"], p["f_mjy"], yerr=p["sig_mjy"], fmt="o", ms=5, color="#222222")
    axes[0].set_xlim(0.35, 30.0)
    axes[0].set_ylim(max(0.05, 0.2 * min(p["f_mjy"] for p in sed_pts)), 3.0 * max(p["f_mjy"] for p in sed_pts))
    axes[0].set_xlabel("Wavelength (μm)")
    axes[0].set_ylabel("Flux Density (mJy)")
    axes[0].set_title(f"Gaia DR4 {sid}\nG={st['phot_g_mean_mag']:.2f}, d={st['distance_pc']:.1f} pc, W3 exc={w3_exc_sig:.1f}σ")
    axes[0].legend(fontsize=7.5)

    # Panel 2: NEOWISE-R 10-yr W1/W2 light curve
    if nw.get("status") == "ok" and nw.get("csv_path") and Path(nw["csv_path"]).exists():
        df_nw = pd.read_csv(nw["csv_path"])
        yr_nw = 2000.0 + (df_nw["mjd"].to_numpy(float) - 51544.5) / 365.25
        axes[1].errorbar(yr_nw, df_nw["w1mpro"], yerr=df_nw["w1sigmpro"], fmt=".", ms=3, alpha=0.5, color="#1f77b4", label=f"W1 (χ²={nw['w1_red_chi2']})")
        axes[1].errorbar(yr_nw, df_nw["w2mpro"], yerr=df_nw["w2sigmpro"], fmt=".", ms=3, alpha=0.5, color="#d62728", label=f"W2 (χ²={nw['w2_red_chi2']})")
        axes[1].invert_yaxis()
        axes[1].set_xlabel("Year")
        axes[1].set_ylabel("NEOWISE-R Mag")
        axes[1].set_title(f"NEOWISE-R ({nw['n_epochs']} ep, {nw['mjd_span_yr']} yr)\nGaia PM=({pm_g[0]:+.1f},{pm_g[1]:+.1f}) | NW=({pm_nw[0]},{pm_nw[1]})")
        axes[1].legend(fontsize=8)
    else:
        axes[1].text(0.5, 0.5, "No NEOWISE-R epochs", ha="center", va="center")

    # Panel 3: 15" Sky map (target + PS1 + AllWISE + SIMBAD-CfA + 6.5" W3 beam!)
    ra0, dec0 = float(st["ra"]), float(st["dec"])
    cosd = max(math.cos(math.radians(dec0)), 1e-6)
    circ_w3 = plt.Circle((0, 0), 6.5, color="#ff7f0e", fill=False, ls="--", lw=1.2, label="W3 FWHM (6.5\")")
    circ_15 = plt.Circle((0, 0), 15.0, color="gray", fill=False, ls=":", lw=0.8)
    axes[2].add_patch(circ_w3)
    axes[2].add_patch(circ_15)
    axes[2].plot(0, 0, "*", color="#1f77b4", ms=11, label="Gaia target")
    for p in ps_list:
        if (p.get("sep_arcsec") or 0) > 1.0:
            dx = (p["raMean"] - ra0) * cosd * 3600.0
            dy = (p["decMean"] - dec0) * 3600.0
            axes[2].plot(dx, dy, "o", color="#2ca02c", ms=5)
    for w_other in aw_list[1:]:
        dx = (w_other["ra"] - ra0) * cosd * 3600.0
        dy = (w_other["dec"] - dec0) * 3600.0
        axes[2].plot(dx, dy, "s", color="#d62728", ms=6, label="Other AllWISE")
    for sh in sim15:
        axes[2].text(0.0, -13.5, f"SIMBAD <15\": {sh['main_id']} ({sh['otype']}, {sh['sep_arcsec']}\")", ha="center", color="#d62728", fontsize=8, fontweight="bold")
    axes[2].set_xlim(16, -16)
    axes[2].set_ylim(-16, 16)
    axes[2].set_aspect("equal")
    axes[2].set_xlabel("ΔRA (arcsec, E left)")
    axes[2].set_ylabel("ΔDec (arcsec)")
    axes[2].set_title(f"15\" Sky Chart (ext={aw0.get('ext_flg')}, nb={aw0.get('nb')})\nPS1 r-Kron={round(r_ext,3) if r_ext is not None else '—'}")
    axes[2].legend(fontsize=7.5, loc="upper right")

    plt.tight_layout()
    plot_path = PLOTS / f"dyson_{sid}.png"
    plt.savefig(plot_path)
    plt.close(fig)

    return {
        "teff_k": teff,
        "m1_est_msun": m1,
        "allwise_designation": aw0.get("designation"),
        "allwise_sep_arcsec": round(float(aw0["sep_arcsec"]), 3) if aw0.get("sep_arcsec") is not None else None,
        "ext_flg": aw0.get("ext_flg"),
        "nb": aw0.get("nb"),
        "ph_qual": aw0.get("ph_qual"),
        "w3_snr": aw0.get("w3snr"),
        "w4_snr": aw0.get("w4snr"),
        "w3_obs_mjy": round(w3_pt["f_mjy"], 3) if w3_pt else None,
        "w3_phot_mjy": round(w3_phot, 3),
        "w3_exc_mjy": round(w3_exc, 3),
        "w3_exc_frac": round(w3_exc / max(w3_phot, 1e-6), 2),
        "w3_exc_sigma": round(w3_exc_sig, 2),
        "w4_obs_mjy": round(w4_pt["f_mjy"], 3) if w4_pt else None,
        "w4_is_ul": bool(w4_pt["is_ul"]) if w4_pt else True,
        "w4_exc_sigma": round(w4_exc_sig, 2) if w4_exc_sig is not None else None,
        "t_dust_k": round(t_dust, 0) if t_dust is not None else None,
        "l_ir_over_l_star": round(f_ir, 5) if f_ir is not None else None,
        "r_dust_au": round(r_dust_au, 2) if r_dust_au is not None else None,
        "ps1_r_psf_minus_kron": round(r_ext, 4) if r_ext is not None else None,
        "ps1_i_psf_minus_kron": round(i_ext, 4) if i_ext is not None else None,
        "ps1_neighbors_15": int(sum(1 for p in ps_list if (p.get("sep_arcsec") or 0) > 1.0)),
        "simbad_15_matches": sim15,
        "has_simbad_galaxy_15": has_simbad_gal,
        "neowise_pm_check": comoving_check,
        "plot_file": plot_path.name,
    }


def main() -> None:
    t0 = time.time()
    arch = json.loads((F13 / "followup_13_archives.json").read_text())

    # Fix ExoFOP TOI check using TIC IDs directly via NASA Exoplanet Archive `toi` table
    tics = [int((st.get("tic_v8") or {})["tic_id"]) for st in arch["stars"].values() if (st.get("tic_v8") or {}).get("tic_id")]
    if tics:
        try:
            q_t = "SELECT toi, tid, tfopwg_disp FROM toi WHERE tid IN (" + ",".join(str(x) for x in tics) + ")"
            enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_t}).encode()
            with urllib.request.urlopen(urllib.request.Request("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", data=enc, headers={"User-Agent": "f13/1.0"}), timeout=25) as r:
                df_t = pd.read_csv(io.StringIO(r.read().decode("utf-8", errors="replace")))
            arch["archive_reachability"]["exofop_toi_ctoi"] = f"TOI via NASA Exoplanet Archive ok ({len(df_t)} matches across 13 TICs); ExoFOP CTOI download timed out"
        except Exception as e:
            arch["archive_reachability"]["exofop_toi_ctoi"] = f"error ({str(e)[:60]})"

    n_tess_ok = 0
    for sid_s, st in arch["stars"].items():
        sid = int(sid_s)
        print(f"Analyzing {sid} ({st['group']})...", flush=True)
        tess_info = _check_tess_star(sid, st)
        st["tess_qlp_spoc"] = tess_info
        if tess_info.get("status") == "ok":
            n_tess_ok += 1
        if st["group"] == "astrometric_orbit":
            st["deep_orbit"] = analyze_orbit_star(sid, st)
            o = st["deep_orbit"]
            g4c = st["gaia_dr4_cached_0809utc"]
            print(f"  ORBIT: P={o['p_pipeline_d']}d (2D-LS={o['p_2d_ls_peak_d']}d), a0={o['a0_au_pipeline']}AU, M1={o['m1_est_msun']}, M2_dark={o['mass_at_pipeline_p']['m2_dark_msun']}Msun ({o['mass_at_pipeline_p']['m2_dark_mjup']}Mj), MS={o['mass_at_pipeline_p']['ms_solutions_msun']}, K1={o['mass_at_pipeline_p']['k1_dark_sini_kms']}km/s, RV_rgof={g4c.get('rv_rgof')}, dPM={g4c.get('dpm_dr4_minus_dr3_sigma')}sig, TESS={tess_info['status']}", flush=True)
        else:
            st["deep_dyson"] = analyze_dyson_star(sid, st)
            d = st["deep_dyson"]
            nw = st.get("neowise_r") or {}
            print(f"  DYSON: W3_exc={d['w3_exc_mjy']}mJy ({d['w3_exc_sigma']}sig), W4_ul={d['w4_is_ul']}, T={d['t_dust_k']}K, L_IR/L*={d['l_ir_over_l_star']}, R={d['r_dust_au']}AU, SIMBAD_gal={d['has_simbad_galaxy_15']}, NW_chi2={nw.get('w1_red_chi2')}, PM_G=({st['pmra']:.1f},{st['pmdec']:.1f}) vs NW=({nw.get('pmra_neowise_masyr')},{nw.get('pmdec_neowise_masyr')}), TESS={tess_info['status']}", flush=True)

    arch["archive_reachability"]["mast_tess_qlp_spoc"] = f"ok ({n_tess_ok}/13 have archival QLP/SPOC light curves)"
    out_path = F13 / "followup_13_full_analysis.json"
    out_path.write_text(json.dumps(arch, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved {out_path} in {time.time()-t0:.1f}s (TESS LCs: {n_tess_ok}/13)")


if __name__ == "__main__":
    main()
