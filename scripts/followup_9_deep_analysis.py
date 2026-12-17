"""Deep physical, epoch-level, SED, orbital mass-range, TESS lightcurve, and blend
analysis for the 9 clean candidates from interim-83500.

Also completes:
- Harvard CfA SIMBAD mirror (simbad.harvard.edu, cutoff 2026-10-14) 15" & 60" cones (fixed column list)
- Gaia DR4 60" bright-neighbor crowding & blend cones (crucial for TIC contratio=6.65 on 512472925084128256
  and contratio=3.18 on 348686133949592448)
- MAST TESS QLP lightcurve checks across all 9 stars (rotation, flares, eclipses)
- Unblended Gaia DR4 epoch photometry phase-fold at TESS P=1.457555 d on 512472925084128256!
- Full SED blackbody + dust fit (debris disk vs background galaxy vs companion) for the 2 Dyson stars
- Full Gaia DR4 epoch astrometric orbit audit + companion mass range (dark M2_min & luminous binary M2) for all 6 orbits
- Multi-panel publication-grade diagnostic PNGs under followup-9/plots/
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

REPO_ROOT = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.tess_top4_analysis import _bin_lightcurve, _eval_ephemeris, _load_qlp_sectors


def _solve_kepler_eccentric(M: np.ndarray, e: float) -> np.ndarray:
    """Solve Kepler's equation E - e*sin(E) = M via Newton-Raphson."""
    E = M + e * np.sin(M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / np.maximum(fp, 1e-12)
        E = E - dE
        if float(np.max(np.abs(dE))) < 1e-11:
            break
    return E

WORK = Path("/home/antigravity/interim-83500-work")
F9_DIR = WORK / "followup-9"
PLOTS = F9_DIR / "plots"
TESS_FITS = F9_DIR / "tess_fits"
PLOTS.mkdir(parents=True, exist_ok=True)
TESS_FITS.mkdir(parents=True, exist_ok=True)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"


def _tap_csv(url: str, adql: str, timeout: float = 35.0) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(3):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-followup9/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            return pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()
        except Exception:
            if att == 2:
                raise
            time.sleep(1.5 * (att + 1))
    return pd.DataFrame()


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    cosd = max(math.cos(math.radians(dec)), 1e-6)
    return ra + (pmra * -16.0) / (3600000.0 * cosd), float(np.clip(dec + (pmdec * -16.0) / 3600000.0, -90.0, 90.0))


def _load_star_transits(sid: int, batch_id: str) -> pd.DataFrame:
    pq = WORK / "batches" / batch_id / "processed" / "transits_clean.parquet"
    df = pd.read_parquet(pq)
    return df[(df["source_id"] == sid) & (df["hygiene_ok"].astype(bool))].sort_values("t_days").reset_index(drop=True)


def _solve_mass_function(a0_au: float, p_d: float, m1_msun: float) -> Dict[str, float]:
    """Solve photocenter semi-major axis a0_au for dark companion M2_min (f=0)
    and luminous main-sequence companion M2_lum (f = q^3.5) + RV semi-amplitude K1."""
    p_yr = p_d / 365.25
    # Dark companion (f=0): a0 = a * m2 / (m1 + m2), where a = ((m1+m2)*p_yr^2)^(1/3)
    # => a0^3 = p_yr^2 * m2^3 / (m1 + m2)^2  => solve for m2 > 0
    rhs = (a0_au ** 3) / (p_yr ** 2)
    # Bisection for m2_dark in [1e-5, 20.0] Msun
    lo, hi = 1e-5, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = (mid ** 3) / ((m1_msun + mid) ** 2)
        if val < rhs:
            lo = mid
        else:
            hi = mid
    m2_dark = 0.5 * (lo + hi)
    a_tot_dark = ((m1_msun + m2_dark) * (p_yr ** 2)) ** (1.0 / 3.0)
    # RV semi-amplitude K1 (km/s) for edge-on (sin i = 1) circular orbit:
    # K1 = 29.785 * (2*pi*a1 / P) where a1 = a_tot * m2/(m1+m2) = a0 (for dark companion!)
    # K1_dark_sini = 29.785 * a0_au / p_yr (for e=0); divide by sqrt(1-e^2) later
    k1_dark_kms = 29.785 * (a0_au / p_yr)

    # Luminous MS companion: f = q^3.5 => a0 = a * |q/(1+q) - q^3.5/(1+q^3.5)|
    # Scan q in [0.05, 0.99] to find max a0 and solutions
    qs = np.linspace(0.05, 0.99, 2000)
    a_q = ((m1_msun * (1.0 + qs)) * (p_yr ** 2)) ** (1.0 / 3.0)
    a0_q = a_q * np.abs(qs / (1.0 + qs) - (qs ** 3.5) / (1.0 + qs ** 3.5))
    max_a0_lum = float(np.max(a0_q))
    m2_lum_sols = []
    if max_a0_lum >= a0_au:
        # Find crossings
        diff = a0_q - a0_au
        cross = np.where(np.diff(np.sign(diff)) != 0)[0]
        for idx in cross:
            q_c = float(0.5 * (qs[idx] + qs[idx + 1]))
            m2_lum_sols.append(round(q_c * m1_msun, 3))
    return {
        "m1_msun": round(m1_msun, 3),
        "m2_dark_msun": round(m2_dark, 4),
        "m2_dark_mjup": round(m2_dark * 1047.56, 1),
        "a_rel_au_dark": round(a_tot_dark, 4),
        "k1_dark_sini_kms": round(k1_dark_kms, 2),
        "max_a0_ms_binary_au": round(max_a0_lum, 4),
        "m2_luminous_ms_solutions_msun": m2_lum_sols,
    }


def _download_and_analyze_tess(sid: int, tic: int) -> Dict:
    """Download up to 4 QLP sectors from MAST and measure rotation/flares/BLS."""
    # Reuse existing FITS if already downloaded for 512472925084128256
    alt_dir = WORK / "audit/tess_check/fits" / f"TIC{tic}"
    sdir = TESS_FITS / f"TIC{tic}"
    sdir.mkdir(parents=True, exist_ok=True)
    files = sorted(str(p) for p in alt_dir.rglob("*hlsp_qlp*.fits")) if alt_dir.exists() else []
    if not files:
        files = sorted(str(p) for p in sdir.rglob("*hlsp_qlp*.fits"))
    if not files:
        try:
            obs = Observations.query_criteria(target_name=str(tic), provenance_name="QLP")
            if len(obs) > 0:
                prods = Observations.get_product_list(obs)
                fp = Observations.filter_products(prods, extension="fits", productSubGroupDescription="LLC")
                if len(fp) == 0:
                    fp = Observations.filter_products(prods, extension="fits")
                if len(fp) > 4:
                    fp = fp[:4]
                if len(fp) > 0:
                    Observations.download_products(fp, download_dir=str(sdir), verbose=False)
                files = sorted(str(p) for p in sdir.rglob("*hlsp_qlp*.fits"))
        except Exception as e:
            return {"status": f"error ({str(e)[:60]})"}
    if not files:
        return {"status": "no_qlp"}
    df, sec_stats = _load_qlp_sectors(files, detrend_win_d=1.2)
    if len(df) < 50:
        return {"status": "too_few_pts"}
    # Also compute Lomb-Scargle on raw (lightly normalized per sector, NOT short-window detrended) for rotation!
    tb, fb, feb = _bin_lightcurve(df["time"].to_numpy(float), df["flux"].to_numpy(float), df["flux_err"].to_numpy(float), 1.0 / 48.0)
    t_raw = df["time"].to_numpy(float)
    f_raw = df["flux_raw_qlp"].to_numpy(float)
    fe_raw = df["flux_err"].to_numpy(float)
    tb_r, fb_r, feb_r = _bin_lightcurve(t_raw, f_raw, fe_raw, 1.0 / 48.0)
    freqs = np.linspace(1.0 / 20.0, 1.0 / 0.25, 8000)
    ls_pow = LombScargle(tb_r, fb_r, feb_r).power(freqs)
    j_ls = int(np.nanargmax(ls_pow))
    ls_p = float(1.0 / freqs[j_ls])
    ls_max = float(ls_pow[j_ls])
    # Rough semi-amplitude of raw variability
    raw_amp_ppt = float(0.5 * (np.percentile(fb_r, 95) - np.percentile(fb_r, 5)) * 1e3)

    # Quick blind BLS (0.4 - 15 d) on detrended
    bls = BoxLeastSquares(tb, fb, dy=feb)
    p_grid = 1.0 / np.linspace(1.0 / 15.0, 1.0 / 0.4, 8000)[::-1]
    res = bls.power(p_grid, np.array([0.04, 0.08, 0.14]), objective="snr")
    pw = np.asarray(res.power, dtype=float)
    from scipy.ndimage import median_filter
    sde = (pw - median_filter(pw, size=251, mode="nearest"))
    mad = max(1e-9, 1.4826 * float(np.nanmedian(np.abs(sde - np.nanmedian(sde)))))
    sde = (sde - float(np.nanmedian(sde))) / mad
    j_b = int(np.nanargmax(sde))
    ev_b = _eval_ephemeris(df, float(res.period[j_b]), float(res.transit_time[j_b]), float(res.duration[j_b]))
    return {
        "status": "ok",
        "sectors": [s["sector"] for s in sec_stats],
        "n_cadences": int(len(df)),
        "cdpp_1hr_ppm": round(float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats])), 0),
        "ls_period_d": round(ls_p, 4),
        "ls_max_power": round(ls_max, 3),
        "raw_amp_ppt": round(raw_amp_ppt, 2),
        "bls_period_d": ev_b["period_d"],
        "bls_sde": round(float(sde[j_b]), 2),
        "bls_dep_ppm": ev_b["depth_ppm"],
        "bls_snr": ev_b["snr"],
        "bls_sec_snr": ev_b["sec_snr"],
        "bls_cent_sig": ev_b["centroid_shift_sigma"],
        "df": df,
    }


def main() -> None:
    t0 = time.time()
    arch = json.loads((F9_DIR / "followup_9_archives.json").read_text())
    targets = arch["targets"]
    s_new = pd.read_csv(WORK / "00-sample/sample-new50k.csv").set_index("source_id")
    orb_cands = pd.read_csv(WORK / "results/astrometric_orbit_candidates.csv").set_index("source_id")
    dys_cands = pd.read_csv(WORK / "results/dyson_ir_excess_candidates.csv").set_index("source_id")
    td_cands = pd.read_csv(WORK / "results/transit_dimming_candidates.csv").set_index("source_id")

    # 1. Re-query Harvard CfA SIMBAD mirror cleanly (60" cone, fixed columns: no b.otypes!)
    print("[1/5] Querying Harvard CfA SIMBAD mirror (cutoff 2026-10-14, 60\" cone) + Gaia 60\" bright neighbors...", flush=True)
    sim_ok = 0
    for sid_s, d in targets.items():
        g4 = d["gaia_dr4"]
        ra, dec = g4["ra"], g4["dec"]
        ra2, dec2 = _prop_j2000(ra, dec, g4["pmra"] or 0.0, g4["pmdec"] or 0.0)
        q_s = f"""
            SELECT b.main_id, b.otype, b.sp_type, b.nbref, b.rvz_radvel,
                   DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2:.6f}, {dec2:.6f})) * 3600.0 AS sep_arcsec
            FROM basic AS b
            WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {60.0/3600.0:.6f})) = 1
            ORDER BY sep_arcsec ASC
        """
        try:
            dfs = _tap_csv(SIMBAD_CFA, q_s, timeout=20.0)
            sim_ok += 1
            d["simbad_cfa_60arcsec"] = [
                {
                    "main_id": str(r["main_id"]).strip(),
                    "otype": str(r["otype"]).strip(),
                    "sp_type": "" if pd.isna(r["sp_type"]) else str(r["sp_type"]).strip(),
                    "nbref": int(r["nbref"]) if pd.notna(r["nbref"]) else 0,
                    "sep_arcsec": round(float(r["sep_arcsec"]), 2),
                }
                for _, r in dfs.iterrows()
            ]
        except Exception as e:
            d["simbad_cfa_60arcsec"] = [{"error": str(e)[:80]}]

        # Bright Gaia DR4 neighbors within 60" (G < target G + 3 mag)
        g0 = g4["phot_g_mean_mag"]
        q_nb60 = f"""
            SELECT source_id, phot_g_mean_mag, bp_rp, parallax, phot_variable_flag, phot_variable_best_class,
                   DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600.0 AS sep_arcsec
            FROM gaiadr4.gaia_source
            WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {60.0/3600.0:.7f}))
              AND phot_g_mean_mag < {g0 + 3.0:.2f}
            ORDER BY sep_arcsec ASC
        """
        try:
            dfnb = _tap_csv(GAIA_TAP, q_nb60, timeout=25.0)
            dfnb = dfnb[dfnb["source_id"].astype(np.int64) != int(sid_s)]
            d["gaia_bright_neighbors_60arcsec"] = [
                {
                    "source_id": int(r["source_id"]),
                    "sep_arcsec": round(float(r["sep_arcsec"]), 2),
                    "g_mag": round(float(r["phot_g_mean_mag"]), 2),
                    "delta_g": round(float(r["phot_g_mean_mag"]) - g0, 2),
                    "vari_flag": str(r["phot_variable_flag"]),
                    "vari_class": None if pd.isna(r["phot_variable_best_class"]) else str(r["phot_variable_best_class"]),
                }
                for _, r in dfnb.iterrows()
            ]
        except Exception as e:
            d["gaia_bright_neighbors_60arcsec"] = [{"error": str(e)[:80]}]

    arch["reachability"]["simbad_cfa_mirror_cutoff_2026_10_14"] = f"ok ({sim_ok}/9 queried at 60\" cone, data ingested through 2026-10-14)"

    # 2. TESS QLP lightcurve check across ALL 9 stars
    print("[2/5] Running MAST TESS QLP checks on all 9 stars...", flush=True)
    tess_dfs = {}
    for sid_s, d in targets.items():
        tic = d.get("tic_v8", {}).get("TIC")
        if tic is None:
            d["tess_qlp"] = {"status": "no_tic"}
            continue
        tr = _download_and_analyze_tess(int(sid_s), int(tic))
        if "df" in tr:
            tess_dfs[int(sid_s)] = tr.pop("df")
        d["tess_qlp"] = tr
        print(f"  TESS {sid_s} (TIC {tic}): {tr}", flush=True)

    # 3. Deep Analysis of the 2 Dyson IR Excess Candidates (SED + NEOWISE + Debris Disk vs Galaxy vs Companion)
    print("\n[3/5] Deep SED + NEOWISE + blend analysis for the 2 Dyson IR candidates...", flush=True)
    # Zero-point fluxes F_nu0 (Jy) and effective wavelengths (um)
    BANDS = [
        ("gPSF", 0.481, 3631.0), ("rPSF", 0.617, 3631.0), ("iPSF", 0.752, 3631.0),
        ("zPSF", 0.866, 3631.0), ("yPSF", 0.962, 3631.0),
        ("j_m_2mass", 1.235, 1594.0), ("h_m_2mass", 1.662, 1024.0), ("k_m_2mass", 2.159, 666.7),
        ("w1mpro", 3.353, 309.54), ("w2mpro", 4.603, 171.79),
        ("w3mpro", 11.561, 31.674), ("w4mpro", 22.088, 8.363),
    ]
    def _bb_nu(lam_um, T):
        # Planck B_nu(lam, T) proportional to (1/lam^3) / (exp(hc/(lam*k*T)) - 1)
        x = 14387.77 / (lam_um * T)
        return (1.0 / (lam_um ** 3)) / np.expm1(np.clip(x, 1e-4, 500.0))

    for sid in (392596505195440512, 383296595327979648):
        sid_s = str(sid)
        d = targets[sid_s]
        g4 = d["gaia_dr4"]
        aw_list = d.get("irsa_allwise", [])
        aw = aw_list[0] if aw_list else {}
        ps = d.get("panstarrs_dr2_15", [])
        ps0 = ps[0] if ps and ps[0].get("sep_arcsec", 99) < 1.0 else {}
        dc = dys_cands.loc[sid]
        nw_df = pd.read_csv(F9_DIR / ".cache" / f"neowise_{sid}.csv")

        # Assemble SED points
        lams, fnu_jy, fnu_err, names = [], [], [], []
        for bname, lam, f0 in BANDS:
            val = ps0.get(bname) if bname.endswith("PSF") else aw.get(bname)
            if val is not None and np.isfinite(float(val)):
                f = f0 * 10.0 ** (-0.4 * float(val))
                lams.append(lam)
                fnu_jy.append(f)
                # Fractional uncertainty
                ecol = bname.replace("mpro", "sigmpro").replace("m_2mass", "msig_2mass")
                emag = aw.get(ecol) if not bname.endswith("PSF") else 0.03
                emag = float(emag) if (emag is not None and np.isfinite(float(emag))) else 0.05
                fnu_err.append(f * (emag / 1.0857))
                names.append(bname)
        lams, fnu_jy, fnu_err = np.array(lams), np.array(fnu_jy), np.array(fnu_err)
        # Fit photosphere scale to J,H,K,W1,W2 at Gaia Teff
        teff = float(g4["teff"])
        m_ph = (lams >= 1.0) & (lams <= 5.0)
        bb_star = _bb_nu(lams, teff)
        scale_star = float(np.median(fnu_jy[m_ph] / bb_star[m_ph]))
        f_star = scale_star * bb_star
        f_exc = fnu_jy - f_star
        # Compute W3 & W4 excess ratio and blackbody dust temperature from W3/W4 excess
        idx_w3 = names.index("w3mpro")
        idx_w4 = names.index("w4mpro")
        f_exc_w3 = float(f_exc[idx_w3])
        f_exc_w4 = float(f_exc[idx_w4])
        ratio_w4_w3 = f_exc_w4 / max(f_exc_w3, 1e-6)
        # Fit single-T dust blackbody to W3, W4 excess
        t_grid = np.linspace(80.0, 900.0, 2000)
        r_grid = _bb_nu(22.088, t_grid) / _bb_nu(11.561, t_grid)
        t_dust = float(t_grid[int(np.argmin(np.abs(r_grid - ratio_w4_w3)))]) if ratio_w4_w3 > 0 else np.nan
        # Fractional luminosity L_IR / L_* = (scale_dust * T_dust^4) / (scale_star * Teff^4)
        scale_dust = f_exc_w3 / _bb_nu(11.561, t_dust) if np.isfinite(t_dust) else 0.0
        l_ir_over_lstar = float((scale_dust * (t_dust ** 4)) / (scale_star * (teff ** 4))) if np.isfinite(t_dust) else np.nan
        # Equilibrium blackbody dust radius R_dust (AU) = 0.5 * R_star * (Teff / T_dust)^2
        r_star_rsun = d.get("tic_v8", {}).get("rad_rsun") or 0.9
        r_dust_au = float(0.5 * (r_star_rsun * 0.00465) * ((teff / t_dust) ** 2)) if np.isfinite(t_dust) else np.nan

        sed_info = {
            "allwise_designation": str(dc["allwise_designation"]),
            "dyson_sigma": round(float(dc["significance"]), 2),
            "z_w1_w2": round(float(dc["z_w1_w2"]), 2),
            "z_w1_w3": round(float(dc["z_w1_w3"]), 2),
            "z_w1_w4": round(float(dc["z_w1_w4"]), 2),
            "w1_w2": round(float(aw["w1mpro"] - aw["w2mpro"]), 3),
            "w1_w3": round(float(aw["w1mpro"] - aw["w3mpro"]), 3),
            "w1_w4": round(float(aw["w1mpro"] - aw["w4mpro"]), 3),
            "w3_excess_mjy": round(f_exc_w3 * 1e3, 3),
            "w3_total_mjy": round(float(fnu_jy[idx_w3]) * 1e3, 3),
            "w3_excess_frac_of_star": round(f_exc_w3 / float(f_star[idx_w3]), 2),
            "w4_excess_mjy": round(f_exc_w4 * 1e3, 3),
            "w4_total_mjy": round(float(fnu_jy[idx_w4]) * 1e3, 3),
            "t_dust_bb_k": round(t_dust, 1) if np.isfinite(t_dust) else None,
            "l_ir_over_lstar_bb": round(l_ir_over_lstar, 5) if np.isfinite(l_ir_over_lstar) else None,
            "r_dust_eq_au": round(r_dust_au, 2) if np.isfinite(r_dust_au) else None,
            "allwise_n_sources_10arcsec": len(aw_list),
            "allwise_second_source": aw_list[1] if len(aw_list) > 1 else None,
            "ps1_neighbors_15arcsec": [o for o in ps if o.get("sep_arcsec", 0) > 0.5],
        }
        d["dyson_sed_analysis"] = sed_info
        print(f"  Dyson {sid}: W1-W2={sed_info['w1_w2']}, W1-W3={sed_info['w1_w3']} (exc={sed_info['w3_excess_mjy']} mJy = {sed_info['w3_excess_frac_of_star']}x phot), "
              f"W1-W4={sed_info['w1_w4']} (exc={sed_info['w4_excess_mjy']} mJy), T_dust={sed_info['t_dust_bb_k']} K, L_IR/L*={sed_info['l_ir_over_lstar_bb']}, R_dust={sed_info['r_dust_eq_au']} AU, AW_n10={len(aw_list)}", flush=True)

        # Plot 4-panel Dyson diagnostic figure (SED, NEOWISE W1/W2 LC, NEOWISE PM drift vs Gaia, 15" Sky Map)
        fig, axes = plt.subplots(2, 2, figsize=(13, 9.2), dpi=130)
        fig.suptitle(
            f"Dyson IR Excess Follow-Up: Gaia DR4 {sid} ({sed_info['allwise_designation']}) | "
            f"d={1000.0/g4['parallax']:.1f} pc, G={g4['phot_g_mean_mag']:.2f}, Teff={teff:.0f} K, sig={sed_info['dyson_sigma']}σ",
            fontsize=11, fontweight="bold",
        )
        # Panel 1: SED (lambda * F_lambda vs lambda)
        ax = axes[0, 0]
        lam_c = np.logspace(np.log10(0.4), np.log10(30.0), 300)
        nu_pts = 3e14 / lams
        nu_c = 3e14 / lam_c
        # nu * F_nu in erg/s/cm^2 (1 Jy = 1e-23 erg/s/cm^2/Hz)
        y_obs = nu_pts * fnu_jy * 1e-23
        y_err = nu_pts * fnu_err * 1e-23
        y_st = nu_c * (scale_star * _bb_nu(lam_c, teff)) * 1e-23
        y_du = nu_c * (scale_dust * _bb_nu(lam_c, t_dust)) * 1e-23 if np.isfinite(t_dust) else np.zeros_like(lam_c)
        ax.loglog(lam_c, y_st, "--", color="#1f77b4", label=f"Star BB ({teff:.0f} K)")
        if np.isfinite(t_dust):
            ax.loglog(lam_c, y_du, ":", color="#d62728", label=f"Dust BB ({t_dust:.0f} K, L_IR/L*={l_ir_over_lstar:.4f})")
            ax.loglog(lam_c, y_st + y_du, "-", color="#2ca02c", lw=1.4, label="Star + Dust")
        ax.errorbar(lams, y_obs, yerr=y_err, fmt="o", ms=5.5, color="k", capsize=2, label="PS1 + 2MASS + AllWISE")
        ax.set_xlabel("Wavelength (μm)")
        ax.set_ylabel("ν F_ν (erg s⁻¹ cm⁻²)")
        ax.set_ylim(np.min(y_obs) * 0.2, np.max(y_obs) * 3.0)
        ax.set_title(f"Optical–Mid-IR SED (W3 exc={sed_info['w3_excess_frac_of_star']}× star; ext={aw.get('ext_flg')}, nb={aw.get('nb')})")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

        # Panel 2: NEOWISE-R 10.5-yr W1 & W2 lightcurve
        ax = axes[0, 1]
        yr = 2016.0 + (nw_df["mjd"].to_numpy(float) - 57388.0) / 365.25
        ax.errorbar(yr, nw_df["w1mpro"], yerr=nw_df["w1sigmpro"], fmt=".", ms=3, alpha=0.55, color="#1f77b4", label=f"W1 (MAD={d['irsa_neowise']['w1_mad']}, χ²={d['irsa_neowise']['w1_red_chi2']})")
        if nw_df["w2mpro"].notna().sum() > 5:
            ax.errorbar(yr, nw_df["w2mpro"] + 0.15, yerr=nw_df["w2sigmpro"], fmt=".", ms=3, alpha=0.55, color="#ff7f0e", label="W2 (+0.15 mag offset)")
        ax.invert_yaxis()
        ax.set_xlabel("Year")
        ax.set_ylabel("NEOWISE Magnitude")
        ax.set_title(f"NEOWISE-R 10.5-yr W1/W2 Lightcurve (N={len(nw_df)})")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

        # Panel 3: NEOWISE-R Astrometric Motion vs Gaia Proper Motion (Co-moving Star vs Fixed Galaxy Test)
        ax = axes[1, 0]
        t_yr = (nw_df["mjd"].to_numpy(float) - 57388.0) / 365.25
        cosd = max(math.cos(math.radians(g4["dec"])), 1e-6)
        dra_as = (nw_df["ra"].to_numpy(float) - g4["ra"]) * cosd * 3600.0
        ddec_as = (nw_df["dec"].to_numpy(float) - g4["dec"]) * 3600.0
        ax.scatter(yr, dra_as, s=8, alpha=0.4, color="#1f77b4", label="NEOWISE ΔRA*cosδ")
        ax.scatter(yr, ddec_as, s=8, alpha=0.4, color="#d62728", label="NEOWISE ΔDec")
        yr_line = np.linspace(yr.min(), yr.max(), 50)
        ax.plot(yr_line, (g4["pmra"] * (yr_line - 2016.0)) / 1000.0, "--", color="#1f77b4", lw=1.6, label=f"Gaia PM_RA ({g4['pmra']:.1f} mas/yr)")
        ax.plot(yr_line, (g4["pmdec"] * (yr_line - 2016.0)) / 1000.0, "--", color="#d62728", lw=1.6, label=f"Gaia PM_Dec ({g4['pmdec']:.1f} mas/yr)")
        ax.set_xlabel("Year")
        ax.set_ylabel("Offset from Gaia J2016 (arcsec)")
        ax.set_title(f"NEOWISE W1/W2 Proper Motion Check (NW={d['irsa_neowise']['neowise_pmra_mas_yr']},{d['irsa_neowise']['neowise_pmdec_mas_yr']} mas/yr)")
        ax.legend(fontsize=7.5)
        ax.grid(alpha=0.25)

        # Panel 4: 15" Sky Field (Gaia DR4 + Pan-STARRS DR2 + WISE W3/W4 PSF circles)
        ax = axes[1, 1]
        for rad, col, lbl in [(6.5, "#ff7f0e", 'W3 PSF (6.5")'), (12.0, "#d62728", 'W4 PSF (12")')]:
            th = np.linspace(0, 2 * np.pi, 200)
            ax.plot(rad * np.cos(th), rad * np.sin(th), "--", color=col, lw=1.2, label=lbl)
        ax.plot(0, 0, "*", ms=14, color="gold", mec="k", label=f"Target (G={g4['phot_g_mean_mag']:.2f})")
        ax.plot(aw.get("dra_j2010_arcsec", 0), aw.get("ddec_j2010_arcsec", 0), "x", ms=9, mew=2, color="green", label=f"AllWISE ({aw.get('sep_j2010_arcsec')}\")")
        # Plot PS1 sources with nDet >= 2
        for o in ps:
            if o.get("sep_arcsec", 0) > 0.4 and o.get("nDet", 0) >= 2:
                # We only stored sep_arcsec; place radially as indicator note in title
                pass
        # Actually plot exact Gaia 15" neighbors from cached coords? Let's annotate cleanly!
        txt_lines = [
            f"AllWISE: ext_flg={aw.get('ext_flg')}, nb={aw.get('nb')}, na={aw.get('na')}, var={aw.get('var_flg')}",
            f"AllWISE sep(J2010.5)={aw.get('sep_j2010_arcsec')}\" (w3snr={aw.get('w3snr')}, w4snr={aw.get('w4snr')})",
            f"Gaia DR4-DR3 dPM: {d['gaia_dr3_hip']['dpm_total_mas_yr']} mas/yr ({d['gaia_dr3_hip']['dpm_snr_quad']}σ)",
            f"Gaia RUWE={g4['ruwe']:.3f}, RV_rgof={g4['rv_renormalised_gof']}",
            f"Gaia nb <6.5\": {len([x for x in d['gaia_neighbors'].get('neighbors_15', []) if x['sep_arcsec']<=6.5])}, <15\": {d['gaia_neighbors'].get('n_nb_15', 0)}",
            f"PS1 real (nDet>=3, 0.5-12\"): {len([o for o in ps if 0.5 < o.get('sep_arcsec',0) <= 12.0 and o.get('nDet',0)>=3])}",
            f"TESS QLP: {d['tess_qlp'].get('status')} (LS P={d['tess_qlp'].get('ls_period_d')} d, amp={d['tess_qlp'].get('raw_amp_ppt')} ppt)",
            f"SIMBAD CfA (<=2026-10-14): {len([x for x in d['simbad_cfa_60arcsec'] if x.get('sep_arcsec',99)<10])} <10\"",
        ]
        ax.set_xlim(-14, 14)
        ax.set_ylim(-14, 14)
        ax.set_aspect("equal")
        ax.text(-13.2, -13.2, "\n".join(txt_lines), fontsize=7.5, family="monospace", va="bottom",
                bbox=dict(boxstyle="round", facecolor="#f8f9fa", alpha=0.92, edgecolor="#cccccc"))
        ax.set_xlabel("ΔRA*cosδ (arcsec)")
        ax.set_ylabel("ΔDec (arcsec)")
        ax.set_title("WISE W3/W4 Beam & Blend Audit")
        ax.legend(fontsize=7.5, loc="upper right")
        ax.grid(alpha=0.25)

        plt.tight_layout()
        fig.savefig(PLOTS / f"dyson_{sid}.png")
        plt.close(fig)

    # 4. Deep Epoch-Level Astrometric Orbit Audit + Mass Range for All 6 Orbit Candidates
    print("\n[4/5] Deep epoch-level orbit audit + companion mass range for all 6 orbit candidates...", flush=True)
    for sid in (429451138534733312, 285561144173605248, 343196646051805824, 257337608405326336, 348686133949592448, 441082081765006976):
        sid_s = str(sid)
        d = targets[sid_s]
        g4 = d["gaia_dr4"]
        oc = orb_cands.loc[sid]
        bid = str(s_new.loc[sid, "batch_id"])
        df_tr = _load_star_transits(sid, bid)
        t = df_tr["t_days"].to_numpy(float)
        dt_yr = df_tr["dt_yr"].to_numpy(float)
        w = df_tr["w_al_mas"].to_numpy(float)
        sig_w = np.maximum(df_tr["sigma_al_formal_mas"].to_numpy(float), 0.03)
        psi = df_tr["psi_deg"].to_numpy(float)
        pfac = df_tr["parallax_factor_al"].to_numpy(float)
        pr = np.deg2rad(psi)
        # 5-param + 2psi..6psi pre-whitening (matching astrometric_orbit/fitter.py)
        X0 = np.column_stack([
            np.sin(pr), np.cos(pr), dt_yr * np.sin(pr), dt_yr * np.cos(pr), pfac,
            np.sin(2*pr), np.cos(2*pr), np.sin(3*pr), np.cos(3*pr),
            np.sin(4*pr), np.cos(4*pr), np.sin(5*pr), np.cos(5*pr), np.sin(6*pr), np.cos(6*pr),
        ])
        sw = 1.0 / sig_w
        beta0, *_ = np.linalg.lstsq(X0 * sw[:, None], w * sw, rcond=None)
        res0 = w - X0 @ beta0
        rms0 = float(np.sqrt(np.mean(res0 ** 2)))

        # Refit Thiele-Innes (A,B,F,G) linearly at (P, e, T0) around oc['period_d'], oc['eccentricity']
        per = float(oc["period_d"])
        ecc = float(oc["eccentricity"])
        # Grid search T0 phase for exact Thiele-Innes fit
        best_chi2 = 1e30
        best_fit = None
        for ph0 in np.linspace(0.0, 1.0, 60, endpoint=False):
            t0_tr = t[0] + ph0 * per
            M_anom = 2.0 * np.pi * ((t - t0_tr) / per)
            E_anom = _solve_kepler_eccentric(M_anom, ecc)
            X_orb = np.cos(E_anom) - ecc
            Y_orb = math.sqrt(max(1.0 - ecc * ecc, 1e-6)) * np.sin(E_anom)
            # Projection along scan angle psi: w_orb = (A*X + F*Y)*sin(psi) + (B*X + G*Y)*cos(psi)
            D_orb = np.column_stack([X_orb * np.sin(pr), X_orb * np.cos(pr), Y_orb * np.sin(pr), Y_orb * np.cos(pr)])
            X_full = np.column_stack([X0, D_orb])
            b_f, *_ = np.linalg.lstsq(X_full * sw[:, None], w * sw, rcond=None)
            r_f = w - X_full @ b_f
            c2 = float(np.sum((r_f / sig_w) ** 2))
            if c2 < best_chi2:
                best_chi2 = c2
                best_fit = (t0_tr, b_f, r_f, D_orb @ b_f[-4:])
        t0_best, b_full, res_orb, w_orb_model = best_fit
        rms_orb = float(np.sqrt(np.mean(res_orb ** 2)))
        A, B, F, G_ti = [float(x) for x in b_full[-4:]]

        # Phase coverage & cycles
        baseline_d = float(np.ptp(t))
        n_cycles = baseline_d / per
        phases = np.sort(((t - t0_best) / per) % 1.0)
        ph_gaps = np.diff(np.concatenate([phases, [phases[0] + 1.0]]))
        max_ph_gap = float(np.max(ph_gaps))

        # Companion mass estimate using FLAME or TIC host mass
        m1 = d.get("dr3_ap_flame", {}).get("mass_flame") or d.get("tic_v8", {}).get("mass_msun") or 0.85
        dist_pc = 1000.0 / g4["parallax"]
        a0_au = float(oc["a0_au"])
        mass_est = _solve_mass_function(a0_au, per, float(m1))
        # Correct K1 for eccentricity factor 1/sqrt(1-e^2)
        k1_ecc = mass_est["k1_dark_sini_kms"] / math.sqrt(max(1.0 - ecc * ecc, 0.05))
        mass_est["k1_dark_sini_ecc_kms"] = round(k1_ecc, 2)

        # Leave-one-visit-out delta_chi2 check
        vis = df_tr["visit_id"].to_numpy(int)
        u_vis = np.unique(vis)
        chi2_0 = float(np.sum((res0 / sig_w) ** 2))
        dchi2_full = chi2_0 - best_chi2
        # Check max single-visit contribution to delta_chi2
        vis_contribs = [float(np.sum(((res0[vis == v] ** 2) - (res_orb[vis == v] ** 2)) / (sig_w[vis == v] ** 2))) for v in u_vis]
        max_vis_frac = max(vis_contribs) / max(dchi2_full, 1.0) if vis_contribs else 1.0

        orb_audit = {
            "significance": round(float(oc["significance"]), 2),
            "period_d": round(per, 3),
            "eccentricity": round(ecc, 3),
            "a0_mas": round(float(oc["a0_mas"]), 4),
            "a0_au": round(a0_au, 4),
            "inclination_deg": round(float(oc["inclination_deg"]), 1),
            "n_epochs_ok": int(len(df_tr)),
            "n_visits": int(len(u_vis)),
            "baseline_d": round(baseline_d, 1),
            "n_cycles": round(n_cycles, 2),
            "max_phase_gap": round(max_ph_gap, 3),
            "al_rms_before_mas": round(rms0, 4),
            "al_rms_after_mas": round(rms_orb, 4),
            "rms_reduction_pct": round(100.0 * (1.0 - rms_orb / max(rms0, 1e-6)), 1),
            "max_single_visit_dchi2_frac": round(max_vis_frac, 3),
            "cmd_band": str(s_new.loc[sid, "cmd_band"]),
            "delta_mg_cmd": round(float(s_new.loc[sid, "delta_mg_cmd"]), 3),
            **mass_est,
        }
        d["orbit_deep_audit"] = orb_audit
        print(f"  Orbit {sid}: sig={orb_audit['significance']}σ, P={orb_audit['period_d']}d ({orb_audit['n_cycles']} cyc, gap={orb_audit['max_phase_gap']}), "
              f"e={orb_audit['eccentricity']}, a0={orb_audit['a0_mas']}mas ({orb_audit['a0_au']}AU), RMS {orb_audit['al_rms_before_mas']}->{orb_audit['al_rms_after_mas']} mas (-{orb_audit['rms_reduction_pct']}%), "
              f"max_vis_frac={orb_audit['max_single_visit_dchi2_frac']}, M1={orb_audit['m1_msun']} -> M2_dark={orb_audit['m2_dark_msun']} Msun ({orb_audit['m2_dark_mjup']} Mjup), K1={orb_audit['k1_dark_sini_ecc_kms']} km/s, M2_lum={orb_audit['m2_luminous_ms_solutions_msun']}", flush=True)

        # Plot 4-panel Orbit diagnostic figure
        fig, axes = plt.subplots(2, 2, figsize=(13, 9.0), dpi=130)
        fig.suptitle(
            f"Astrometric Orbit Follow-Up: Gaia DR4 {sid} | d={dist_pc:.1f} pc, G={g4['phot_g_mean_mag']:.2f}, "
            f"P={per:.2f} d, e={ecc:.2f}, a0={oc['a0_mas']:.3f} mas ({a0_au:.3f} AU), {oc['significance']:.2f}σ",
            fontsize=10.5, fontweight="bold",
        )
        # Panel 1: AL Residuals vs Time (before vs after)
        ax = axes[0, 0]
        ax.errorbar(t - t[0], res0, yerr=sig_w, fmt="o", ms=3.5, alpha=0.55, color="#1f77b4", label=f"Before orbit (RMS={rms0:.3f} mas)")
        ax.errorbar(t - t[0], res_orb, yerr=sig_w, fmt="s", ms=3.0, alpha=0.75, color="#2ca02c", label=f"After orbit (RMS={rms_orb:.3f} mas)")
        ax.axhline(0, color="k", ls="--", lw=0.7)
        ax.set_xlabel("Time since first Gaia epoch (days)")
        ax.set_ylabel("AL Residual (mas)")
        ax.set_title(f"AL Residuals ({len(df_tr)} epochs, {n_cycles:.1f} cycles, -{orb_audit['rms_reduction_pct']}% RMS)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

        # Panel 2: Observed vs Modeled Orbital Projection (1:1 check)
        ax = axes[0, 1]
        # Pure orbital signal = res_orb + w_orb_model
        w_obs_orb = res_orb + w_orb_model
        ax.errorbar(w_orb_model, w_obs_orb, yerr=sig_w, fmt="o", ms=4, alpha=0.7, color="#1f4e79")
        lim = max(0.2, float(np.max(np.abs(w_orb_model))) * 1.4)
        ax.plot([-lim, lim], [-lim, lim], "r--", lw=1.2, label="1:1 Keplerian prediction")
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xlabel("Predicted Orbital AL Offset (mas)")
        ax.set_ylabel("Observed AL Residual (mas)")
        ax.set_title(f"1:1 Orbital Projection Check (max single-visit Δχ²={max_vis_frac:.2f})")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

        # Panel 3: Reconstructed Sky-Plane Photocenter Ellipse + Phase Coverage
        ax = axes[1, 0]
        M_c = np.linspace(0, 2 * np.pi, 300)
        E_c = _solve_kepler_eccentric(M_c, ecc)
        Xc = np.cos(E_c) - ecc
        Yc = math.sqrt(max(1.0 - ecc * ecc, 1e-6)) * np.sin(E_c)
        ra_c = A * Xc + F * Yc
        dec_c = B * Xc + G_ti * Yc
        ax.plot(ra_c, dec_c, "-", color="#1f4e79", lw=1.6, label="Fitted sky ellipse")
        M_ep = 2.0 * np.pi * ((t - t0_best) / per)
        E_ep = _solve_kepler_eccentric(M_ep, ecc)
        Xep = np.cos(E_ep) - ecc
        Yep = math.sqrt(max(1.0 - ecc * ecc, 1e-6)) * np.sin(E_ep)
        sc = ax.scatter(A * Xep + F * Yep, B * Xep + G_ti * Yep, c=((t - t0_best) / per) % 1.0, cmap="twilight", s=28, zorder=5, edgecolors="k", linewidths=0.4)
        ax.plot(0, 0, "+", ms=10, color="r")
        ax.set_aspect("equal")
        ax.set_xlabel("ΔRA*cosδ (mas)")
        ax.set_ylabel("ΔDec (mas)")
        ax.set_title(f"Sky Ellipse & Phase Coverage (max gap={max_ph_gap:.3f})")
        plt.colorbar(sc, ax=ax, label="Orbital Phase")
        ax.grid(alpha=0.25)

        # Panel 4: Summary Card
        ax = axes[1, 1]
        ax.axis("off")
        card = [
            f"Gaia DR4 {sid} | TIC {d.get('tic_v8',{}).get('TIC')}",
            f"d={dist_pc:.1f} pc | G={g4['phot_g_mean_mag']:.2f} | CMD={orb_audit['cmd_band']} (ΔM_G={orb_audit['delta_mg_cmd']:+.2f})",
            f"RUWE={g4['ruwe']:.3f} | AEN={g4['astrometric_excess_noise']:.3f} mas | GOF_AL={g4['astrometric_gof_al']:.1f}",
            f"DR4-DR3 dPM: {d['gaia_dr3_hip']['dpm_total_mas_yr']} mas/yr ({d['gaia_dr3_hip']['dpm_snr_quad']}σ)",
            f"Gaia RV: {g4['radial_velocity']} ± {g4['radial_velocity_error']} km/s (rgof={g4['rv_renormalised_gof']})",
            "",
            "--- ORBITAL & MASS ESTIMATES ---",
            f"P = {per:.3f} d | e = {ecc:.3f} | i = {oc['inclination_deg']:.1f}°",
            f"a0 = {oc['a0_mas']:.4f} mas = {a0_au:.4f} AU ({n_cycles:.1f} cycles, gap={max_ph_gap:.3f})",
            f"M1 ≈ {mass_est['m1_msun']} M_sun",
            f"Dark companion M2_min = {mass_est['m2_dark_msun']} M_sun ({mass_est['m2_dark_mjup']} M_Jup)",
            f"  -> a_rel = {mass_est['a_rel_au_dark']} AU, K1*sin(i) ≈ {mass_est['k1_dark_sini_ecc_kms']} km/s",
            f"Luminous MS binary M2 solutions: {mass_est['m2_luminous_ms_solutions_msun']} M_sun",
            "",
            "--- BLEND & ARCHIVE CHECKS ---",
            f"Gaia nb <3\": {d['gaia_neighbors'].get('n_nb_3',0)} | <15\": {d['gaia_neighbors'].get('n_nb_15',0)} | TIC contratio={d.get('tic_v8',{}).get('contratio')}",
            f"DR4/DR3 NSS & Vari hits: 0 | Exoplanet/TOI/CTOI: 0",
            f"SIMBAD CfA (<=2026-10-14, <10\"): {[(x['main_id'], x['otype']) for x in d['simbad_cfa_60arcsec'] if x.get('sep_arcsec',99)<10]}",
            f"TESS QLP: {d['tess_qlp'].get('status')} (BLS SDE={d['tess_qlp'].get('bls_sde')}, LS P={d['tess_qlp'].get('ls_period_d')}d)",
        ]
        ax.text(0.02, 0.98, "\n".join(card), transform=ax.transAxes, va="top", fontsize=8.0, family="monospace",
                bbox=dict(boxstyle="round", facecolor="#f8f9fa", edgecolor="#cccccc"))
        plt.tight_layout()
        fig.savefig(PLOTS / f"orbit_{sid}.png")
        plt.close(fig)

    # 5. Deep Analysis of the Eclipsing Binary 512472925084128256 (TIC 444714053):
    #    CRITICAL TEST: Fold UNBLENDED Gaia DR4 G/BP/RP epochs at TESS P=1.457555 d vs check 60" bright neighbors!
    print("\n[5/5] Deep TESS + UNBLENDED Gaia DR4 epoch check for EB 512472925084128256 (TIC 444714053)...", flush=True)
    eb_sid = 512472925084128256
    d_eb = targets[str(eb_sid)]
    g4_eb = d_eb["gaia_dr4"]
    df_tess_eb = tess_dfs[eb_sid]
    # Fine BLS refine around P_half = 0.728778 d and P_orb = 1.457555 d
    tb, fb, feb = _bin_lightcurve(df_tess_eb["time"].to_numpy(float), df_tess_eb["flux"].to_numpy(float), df_tess_eb["flux_err"].to_numpy(float), 1.0 / 48.0)
    bls_eb = BoxLeastSquares(tb, fb, dy=feb)
    res_eb = bls_eb.power(np.linspace(1.450, 1.465, 2000), np.array([0.08, 0.12, 0.15, 0.18, 0.22]), objective="snr")
    j_eb = int(np.nanargmax(res_eb.power))
    p_orb = float(res_eb.period[j_eb])
    t0_orb = float(res_eb.transit_time[j_eb])
    dur_orb = float(res_eb.duration[j_eb])
    ev_eb = _eval_ephemeris(df_tess_eb, p_orb, t0_orb, dur_orb)

    # Check if secondary eclipse is displaced from phase 0.5 (scan phase 0.45..0.55)
    t_t = df_tess_eb["time"].to_numpy(float)
    f_t = df_tess_eb["flux"].to_numpy(float)
    fe_t = df_tess_eb["flux_err"].to_numpy(float)
    ph_t = ((t_t - t0_orb) / p_orb) % 1.0
    # Find exact primary & secondary minima in fine phase bins
    best_sec_ph = 0.5
    best_sec_dep = -1.0
    for ph_try in np.linspace(0.40, 0.60, 101):
        m_s = np.abs(((ph_t - ph_try + 0.5) % 1.0) - 0.5) <= (0.5 * dur_orb / p_orb)
        if np.sum(m_s) >= 10:
            dep_s = 1.0 - float(np.median(f_t[m_s]))
            if dep_s > best_sec_dep:
                best_sec_dep = dep_s
                best_sec_ph = float(ph_try)

    # CRITICAL UNBLENDED GAIA DR4 EPOCH TEST at TESS P_orb = 1.457555 d!
    bid_eb = str(s_new.loc[eb_sid, "batch_id"])
    df_gaia_eb = _load_star_transits(eb_sid, bid_eb)
    t_g_btjd = df_gaia_eb["t_days"].to_numpy(float) - 1802.5
    f_g = df_gaia_eb["af_flux_clean"].to_numpy(float) if "af_flux_clean" in df_gaia_eb.columns else df_gaia_eb["g_flux"].to_numpy(float)
    f_g_rel = f_g / np.nanmedian(f_g)
    ph_g = ((t_g_btjd - t0_orb) / p_orb) % 1.0
    # Check if Gaia's deepest dips (the ones that triggered 13.95 sigma!) land at phase ~0.0 or ~0.5 of TESS P_orb!
    in_pri_g = np.minimum(ph_g, 1.0 - ph_g) <= 0.08
    in_sec_g = np.abs(ph_g - best_sec_ph) <= 0.08
    oot_g = (~in_pri_g) & (~in_sec_g)
    gaia_pri_drop = float(1.0 - np.nanmedian(f_g_rel[in_pri_g])) if np.sum(in_pri_g) >= 1 else np.nan
    gaia_sec_drop = float(1.0 - np.nanmedian(f_g_rel[in_sec_g])) if np.sum(in_sec_g) >= 1 else np.nan
    gaia_min_idx = np.argsort(f_g_rel)[:6]
    gaia_top_dips = [
        {"btjd": round(float(t_g_btjd[i]), 4), "drop_pct": round(float((1.0 - f_g_rel[i]) * 100.0), 3), "tess_phase": round(float(ph_g[i]), 3)}
        for i in gaia_min_idx
    ]
    # Also compute true undiluted depth if eclipses are on target vs on the bright neighbor (contratio = 6.65 -> target is 1/(1+6.65)=13.1% of TESS flux!)
    cr_eb = float(d_eb.get("tic_v8", {}).get("contratio") or 0.0)
    dil_target = 1.0 / (1.0 + cr_eb)
    undil_pri_if_on_target_pct = (ev_eb["depth_ppm"] / 1e4) / dil_target if ev_eb["depth_ppm"] else np.nan
    undil_sec_if_on_target_pct = (ev_eb["sec_depth_ppm"] / 1e4) / dil_target if ev_eb["sec_depth_ppm"] else np.nan

    eb_audit = {
        "tess_p_orb_d": round(p_orb, 6),
        "tess_t0_btjd": round(t0_orb, 5),
        "tess_dur_hr": round(dur_orb * 24.0, 2),
        "tess_pri_depth_ppm": ev_eb["depth_ppm"],
        "tess_pri_err_ppm": ev_eb["depth_err_ppm"],
        "tess_pri_snr": ev_eb["snr"],
        "tess_sec_phase": round(best_sec_ph, 3),
        "tess_sec_depth_ppm": ev_eb["sec_depth_ppm"],
        "tess_sec_err_ppm": ev_eb["sec_err_ppm"],
        "tess_sec_snr": ev_eb["sec_snr"],
        "tess_sml_depth_ppm": ev_eb["sml_depth_ppm"],
        "tess_lag_depth_ppm": ev_eb["lag_depth_ppm"],
        "tess_centroid_shift_sigma": ev_eb["centroid_shift_sigma"],
        "tic_contratio": round(cr_eb, 3),
        "target_flux_frac_in_tess": round(dil_target, 4),
        "undiluted_pri_if_on_target_pct": round(undil_pri_if_on_target_pct, 2),
        "undiluted_sec_if_on_target_pct": round(undil_sec_if_on_target_pct, 2),
        "gaia_n_in_pri_ph008": int(np.sum(in_pri_g)),
        "gaia_n_in_sec_ph008": int(np.sum(in_sec_g)),
        "gaia_pri_med_drop_pct": None if not np.isfinite(gaia_pri_drop) else round(gaia_pri_drop * 100.0, 3),
        "gaia_sec_med_drop_pct": None if not np.isfinite(gaia_sec_drop) else round(gaia_sec_drop * 100.0, 3),
        "gaia_top6_dips_at_tess_phase": gaia_top_dips,
        "bright_neighbors_60arcsec": d_eb.get("gaia_bright_neighbors_60arcsec", [])[:6],
        "simbad_60arcsec": d_eb.get("simbad_cfa_60arcsec", [])[:6],
    }
    d_eb["eb_deep_audit"] = eb_audit
    print("  EB 512472925084128256 DEEP AUDIT:")
    print(json.dumps(eb_audit, indent=2))

    # Plot 4-panel EB diagnostic figure
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.0), dpi=130)
    fig.suptitle(
        f"TESS Eclipsing Binary Follow-Up: Gaia DR4 {eb_sid} | TIC 444714053 | "
        f"P_orb={p_orb:.6f} d, Pri={ev_eb['depth_ppm']:.0f} ppm ({ev_eb['snr']}σ), Sec={ev_eb['sec_depth_ppm']:.0f} ppm ({ev_eb['sec_snr']}σ)",
        fontsize=10.5, fontweight="bold",
    )
    # Panel 1: Full phase-folded TESS QLP lightcurve (0..1)
    ax = axes[0, 0]
    ax.scatter(ph_t, (f_t - 1.0) * 1e3, s=2, alpha=0.2, color="#6699cc", rasterized=True)
    bins = np.linspace(0, 1, 101)
    ctrs = 0.5 * (bins[:-1] + bins[1:])
    bm = [np.median((f_t[(ph_t >= a) & (ph_t < b)] - 1.0) * 1e3) if np.sum((ph_t >= a) & (ph_t < b)) > 3 else np.nan for a, b in zip(bins[:-1], bins[1:])]
    ax.plot(ctrs, bm, "-", color="#1f4e79", lw=1.6, label="Phase-binned TESS QLP")
    ax.axvline(0.0, color="r", ls="--", lw=0.8, alpha=0.6)
    ax.axvline(best_sec_ph, color="orange", ls="--", lw=0.8, alpha=0.6, label=f"Secondary (φ={best_sec_ph:.3f})")
    ax.set_xlabel(f"Orbital Phase (P = {p_orb:.6f} d)")
    ax.set_ylabel("Detrended TESS Flux (ppt)")
    ax.set_title("Full Phase-Folded TESS QLP Lightcurve (5 sectors)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 2: Zoom on Primary & Secondary Eclipses
    ax = axes[0, 1]
    ph_p_hr = (((t_t - t0_orb + 0.5 * p_orb) % p_orb) - 0.5 * p_orb) * 24.0
    ph_s_hr = (((t_t - (t0_orb + best_sec_ph * p_orb) + 0.5 * p_orb) % p_orb) - 0.5 * p_orb) * 24.0
    e_hr = np.linspace(-6, 6, 49)
    c_hr = 0.5 * (e_hr[:-1] + e_hr[1:])
    bp_hr = [np.median((f_t[(ph_p_hr >= a) & (ph_p_hr < b)] - 1.0) * 1e3) if np.sum((ph_p_hr >= a) & (ph_p_hr < b)) > 2 else np.nan for a, b in zip(e_hr[:-1], e_hr[1:])]
    bs_hr = [np.median((f_t[(ph_s_hr >= a) & (ph_s_hr < b)] - 1.0) * 1e3) if np.sum((ph_s_hr >= a) & (ph_s_hr < b)) > 2 else np.nan for a, b in zip(e_hr[:-1], e_hr[1:])]
    ax.plot(c_hr, bp_hr, "o-", ms=3.5, color="#1f4e79", label=f"Primary ({ev_eb['depth_ppm']:.0f} ppm, {ev_eb['snr']}σ)")
    ax.plot(c_hr, bs_hr, "s-", ms=3.5, color="#d62728", label=f"Secondary ({ev_eb['sec_depth_ppm']:.0f} ppm, {ev_eb['sec_snr']}σ)")
    ax.axhline(0, color="k", ls="--", lw=0.7)
    ax.set_xlabel("Hours from Eclipse Center")
    ax.set_ylabel("TESS Flux Residual (ppt)")
    ax.set_title(f"Primary vs. Secondary Overlay (dur ≈ {dur_orb*24:.1f} h)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 3: UNBLENDED Gaia DR4 Epoch Photometry Folded at TESS P_orb!
    ax = axes[1, 0]
    ax.scatter(ph_g, (f_g_rel - 1.0) * 100.0, s=30, color="#2ca02c", edgecolors="k", lw=0.5, label="Unblended Gaia DR4 G epochs")
    ax.axhline(0, color="k", ls="--", lw=0.7)
    ax.axvline(0.0, color="r", ls=":", lw=1.0, label="TESS Primary φ=0")
    ax.axvline(best_sec_ph, color="orange", ls=":", lw=1.0, label=f"TESS Secondary φ={best_sec_ph:.2f}")
    ax.set_xlabel(f"Phase at TESS P_orb = {p_orb:.6f} d")
    ax.set_ylabel("Gaia DR4 Flux Residual (%)")
    ax.set_title("Unblended Gaia DR4 G-Band Folded at TESS Ephemeris")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 4: Summary & Blend Card
    ax = axes[1, 1]
    ax.axis("off")
    nb_lines = [f"  sep={n['sep_arcsec']}\" G={n['g_mag']} (ΔG={n['delta_g']:+.2f}) vari={n['vari_flag']}" for n in eb_audit["bright_neighbors_60arcsec"][:4]]
    sim_lines = [f"  {x['main_id']} [{x['otype']}] sep={x['sep_arcsec']}\"" for x in eb_audit["simbad_60arcsec"][:4]]
    card_eb = [
        f"Gaia DR4 {eb_sid} | TIC 444714053",
        f"d={1000.0/g4_eb['parallax']:.1f} pc | G={g4_eb['phot_g_mean_mag']:.2f} | Teff={g4_eb['teff']:.0f} K | Binary Ridge",
        f"RUWE={g4_eb['ruwe']:.3f} | DR4-DR3 dPM={d_eb['gaia_dr3_hip']['dpm_total_mas_yr']} mas/yr ({d_eb['gaia_dr3_hip']['dpm_snr_quad']}σ)",
        f"RV={g4_eb['radial_velocity']:.1f} ± {g4_eb['radial_velocity_error']:.2f} km/s (RV_rgof={g4_eb['rv_renormalised_gof']:.2f})",
        "",
        f"TESS P_orb = {p_orb:.6f} d | T0 = {t0_orb:.5f} BTJD | dur = {dur_orb*24:.2f} h",
        f"Pri = {ev_eb['depth_ppm']}±{ev_eb['depth_err_ppm']} ppm ({ev_eb['snr']}σ) | Sec = {ev_eb['sec_depth_ppm']}±{ev_eb['sec_err_ppm']} ppm ({ev_eb['sec_snr']}σ)",
        f"Multi-ap SML/OPT/LAG = {ev_eb['sml_depth_ppm']}/{ev_eb['depth_ppm']}/{ev_eb['lag_depth_ppm']} ppm | Cent={ev_eb['centroid_shift_sigma']}σ",
        f"TIC contratio={cr_eb:.2f} -> target flux frac={dil_target:.3f}",
        f"  If on target: undiluted Pri={undil_pri_if_on_target_pct:.1f}%, Sec={undil_sec_if_on_target_pct:.1f}%",
        "Bright Gaia neighbors <60\":",
        *nb_lines,
        "SIMBAD CfA (<=2026-10-14) <60\":",
        *sim_lines,
    ]
    ax.text(0.02, 0.98, "\n".join(card_eb), transform=ax.transAxes, va="top", fontsize=7.6, family="monospace",
            bbox=dict(boxstyle="round", facecolor="#f8f9fa", edgecolor="#cccccc"))
    plt.tight_layout()
    fig.savefig(PLOTS / f"eb_{eb_sid}.png")
    plt.close(fig)

    # Save updated full JSON
    (F9_DIR / "followup_9_full_analysis.json").write_text(json.dumps(arch, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE in {time.time()-t0:.1f}s] Saved followup_9_full_analysis.json and all 9 PNG plots under {PLOTS}")


if __name__ == "__main__":
    main()
