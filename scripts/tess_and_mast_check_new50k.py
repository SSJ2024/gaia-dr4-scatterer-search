"""Archival MAST TESS QLP/SPOC lightcurve + blend verification for all 18 new-50k
periodic dimming candidates passing the 33,500 planet bar (4+ dips, or 3+ dips
with SNR >= 8.5 and depth >= 1.5%, R_ax < 0.90, clean gates/window-class), plus
MAST Pan-STARRS DR2 optical blend checks for the 6 clean Dyson IR excess stars.

Reuses the exact detrending, exact Gaia ephemeris, local scan, integer-divisor,
blind BLS, odd-even, secondary eclipse, multi-aperture (SML/OPT/LAG), and centroid
shift tests from scripts/tess_top4_analysis.py.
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

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares, LombScargle
from astroquery.mast import Catalogs, Observations
from scipy.ndimage import median_filter

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.tess_top4_analysis import (
    _bin_lightcurve,
    _eval_ephemeris,
    _load_qlp_sectors,
    _scan_single_transits,
)

WORK = Path("/home/antigravity/interim-83500-work")
AUDIT = WORK / "audit"
TESS_DIR = AUDIT / "tess_check"
FITS_DIR = TESS_DIR / "fits"
FITS_DIR.mkdir(parents=True, exist_ok=True)
CACHE = AUDIT / ".followup_cache"
CACHE.mkdir(parents=True, exist_ok=True)

PS1_DR2_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"


def _http_get(url: str, timeout: float = 25.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-interim83500/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _load_spoc_sectors(files: List[str], detrend_win_d: float = 0.8) -> Tuple[pd.DataFrame, List[Dict]]:
    """Fallback loader for SPOC/TESS-SPOC LC FITS when QLP is unavailable."""
    from scripts.tess_top4_analysis import _transit_safe_detrend
    dfs = []
    sec_stats = []
    for fp in sorted(files):
        try:
            with fits.open(fp) as hdul:
                hdr = hdul[0].header
                sec = int(hdr.get("SECTOR", -1))
                data = hdul[1].data
                cols = set(hdul[1].columns.names)
                t = np.asarray(data["TIME"], dtype=float)
                q = np.asarray(data["QUALITY"], dtype=int) if "QUALITY" in cols else np.zeros(len(t), dtype=int)
                fcol = "PDCSAP_FLUX" if "PDCSAP_FLUX" in cols else "SAP_FLUX"
                f_det = np.asarray(data[fcol], dtype=float)
                m = (q == 0) & np.isfinite(t) & np.isfinite(f_det) & (f_det > 0)
                if np.sum(m) < 30:
                    continue
                t, f_det = t[m], f_det[m]
                order = np.argsort(t)
                t, f_det = t[order], f_det[order]
                cad_s = float(np.median(np.diff(t))) * 86400.0
                fc = _transit_safe_detrend(t, f_det / np.nanmedian(f_det), window_d=detrend_win_d)
                sig_sec = 1.4826 * float(np.median(np.abs(fc - np.median(fc))))
                pts_per_hr = max(1.0, 3600.0 / max(cad_s, 60.0))
                sec_stats.append({
                    "sector": sec, "schema": fcol, "cadence_s": round(cad_s, 0),
                    "n_pts_clean": int(len(t)), "rms_ppm": round(sig_sec * 1e6, 0),
                    "cdpp_1hr_ppm": round((sig_sec / math.sqrt(pts_per_hr)) * 1e6, 0),
                })
                dfs.append(pd.DataFrame({
                    "time": t, "flux": fc, "flux_err": np.full(len(t), sig_sec),
                    "flux_raw_qlp": f_det / np.nanmedian(f_det),
                    "flux_sml": np.full(len(t), np.nan), "flux_lag": np.full(len(t), np.nan),
                    "sap_norm": np.full(len(t), np.nan),
                    "dx_pix": np.full(len(t), np.nan), "dy_pix": np.full(len(t), np.nan),
                    "sector": sec, "cadence_s": cad_s,
                }))
        except Exception:
            continue
    if not dfs:
        return pd.DataFrame(), []
    return pd.concat(dfs, ignore_index=True).sort_values("time").reset_index(drop=True), sec_stats


def _verify_one_planet(row: pd.Series, nb_info: Dict, ctoi_tics: set) -> Dict:
    sid = int(row["source_id"])
    ra = float(row["ra"])
    dec = float(row["dec"])
    p_gaia = float(row["period_d"])
    t0_gaia = float(row["t0_btjd"])
    dur_hr = float(row["dur_hr"])
    dur_d = dur_hr / 24.0
    dep_gaia = float(row["depth_frac"])
    span_g = float(row["dip_span_d"])

    # 1. Resolve TIC ID & contratio via MAST Catalogs
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
    tic_id = None
    tmag = np.nan
    contratio = np.nan
    r_star = np.nan
    try:
        tic_tbl = Catalogs.query_region(c, radius=10 * u.arcsec, catalog="TIC")
        if len(tic_tbl) > 0:
            # Prefer exact Gaia match or closest bright star within 5"
            df_tic = tic_tbl.to_pandas().sort_values("dstArcSec")
            r0 = df_tic.iloc[0]
            tic_id = int(r0["ID"])
            tmag = float(r0["Tmag"]) if pd.notna(r0.get("Tmag")) else np.nan
            contratio = float(r0["contratio"]) if pd.notna(r0.get("contratio")) else np.nan
            r_star = float(r0["rad"]) if pd.notna(r0.get("rad")) else np.nan
    except Exception as e:
        return {"source_id": sid, "verdict": f"mast_tic_error ({str(e)[:60]})"}

    if tic_id is None:
        return {"source_id": sid, "verdict": "no_tic_match"}

    cr_used = contratio if np.isfinite(contratio) else float(nb_info.get("flux_ratio_42", 0.0))
    dilution = 1.0 / (1.0 + max(cr_used, 0.0))
    expected_tess_dep = dep_gaia * dilution
    in_ctoi = tic_id in ctoi_tics

    # 2. Query & download MAST QLP (preferred) or TESS-SPOC/SPOC FITS lightcurves
    star_dir = FITS_DIR / f"TIC{tic_id}"
    star_dir.mkdir(parents=True, exist_ok=True)
    qlp_files = sorted(str(p) for p in star_dir.rglob("*hlsp_qlp*_llc.fits"))
    spoc_files = sorted(str(p) for p in star_dir.rglob("*_lc.fits"))

    if not qlp_files and not spoc_files:
        try:
            obs_qlp = Observations.query_criteria(target_name=str(tic_id), provenance_name="QLP")
            if len(obs_qlp) > 0:
                prods = Observations.get_product_list(obs_qlp)
                fits_prods = Observations.filter_products(prods, extension="fits", productSubGroupDescription="LLC")
                if len(fits_prods) == 0:
                    fits_prods = Observations.filter_products(prods, extension="fits")
                # Limit to 6 sectors if huge to keep download fast
                if len(fits_prods) > 6:
                    fits_prods = fits_prods[:6]
                if len(fits_prods) > 0:
                    Observations.download_products(fits_prods, download_dir=str(star_dir), verbose=False)
                qlp_files = sorted(str(p) for p in star_dir.rglob("*hlsp_qlp*.fits"))
            if not qlp_files:
                obs_sp = Observations.query_criteria(target_name=str(tic_id), provenance_name=["SPOC", "TESS-SPOC"])
                if len(obs_sp) > 0:
                    prods = Observations.get_product_list(obs_sp)
                    fits_prods = Observations.filter_products(prods, extension="fits", productSubGroupDescription=["LC", "LLC"])
                    if len(fits_prods) > 6:
                        fits_prods = fits_prods[:6]
                    if len(fits_prods) > 0:
                        Observations.download_products(fits_prods, download_dir=str(star_dir), verbose=False)
                    spoc_files = sorted(str(p) for p in star_dir.rglob("*lc.fits"))
        except Exception as e:
            return {
                "source_id": sid, "tic": tic_id, "tmag": round(tmag, 2) if np.isfinite(tmag) else None,
                "verdict": f"mast_download_error ({str(e)[:60]})",
            }

    if qlp_files:
        df, sec_stats = _load_qlp_sectors(qlp_files, detrend_win_d=0.75 if p_gaia < 4.0 else 1.2)
        src_pipe = "QLP"
    elif spoc_files:
        df, sec_stats = _load_spoc_sectors(spoc_files, detrend_win_d=0.75 if p_gaia < 4.0 else 1.2)
        src_pipe = "SPOC"
    else:
        return {
            "source_id": sid, "tic": tic_id, "tmag": round(tmag, 2) if np.isfinite(tmag) else None,
            "in_ctoi": in_ctoi, "n_sectors": 0,
            "gaia_nb_3": nb_info.get("n_nb_3", 0), "gaia_nb_21": nb_info.get("n_nb_21", 0),
            "verdict": "no_archival_tess_lc",
        }

    if len(df) < 50:
        return {"source_id": sid, "tic": tic_id, "n_sectors": len(sec_stats), "verdict": "insufficient_tess_cadences"}

    sectors_used = [s["sector"] for s in sec_stats]
    tb, fb, feb = _bin_lightcurve(df["time"].to_numpy(float), df["flux"].to_numpy(float), df["flux_err"].to_numpy(float), 1.0 / 48.0)

    # Exact Gaia ephemeris test
    ev_exact = _eval_ephemeris(df, p_gaia, t0_gaia, dur_d)
    exp_snr = (expected_tess_dep * 1e6) / max(ev_exact["depth_err_ppm"] or 1e9, 1.0)

    # Local fine period scan around P_Gaia (±0.06 d)
    bls_bin = BoxLeastSquares(tb, fb, dy=feb)
    durs_loc = np.unique(np.clip([0.6 * dur_d, dur_d, 1.4 * dur_d], 0.03, 0.30))
    p_loc_grid = np.linspace(max(0.45, p_gaia - 0.06), p_gaia + 0.06, 2000)
    res_loc = bls_bin.power(p_loc_grid, durs_loc, objective="snr")
    j_loc = int(np.nanargmax(res_loc.power))
    ev_local = _eval_ephemeris(df, float(res_loc.period[j_loc]), float(res_loc.transit_time[j_loc]), float(res_loc.duration[j_loc]))

    # Blind BLS (0.5 - 20 d)
    f_grid = np.linspace(1.0 / 20.0, 1.0 / 0.5, 12000)
    p_bl_grid = 1.0 / f_grid[::-1]
    durs_bl = np.array([0.04, 0.08, 0.13, 0.20])
    res_bl = bls_bin.power(p_bl_grid, durs_bl, objective="snr")
    pw = np.asarray(res_bl.power, dtype=float)
    pw_base = median_filter(pw, size=301, mode="nearest")
    pw_det = pw - pw_base
    pw_mad = max(1e-9, 1.4826 * float(np.nanmedian(np.abs(pw_det - np.nanmedian(pw_det)))))
    sde_grid = (pw_det - float(np.nanmedian(pw_det))) / pw_mad
    j_bl = int(np.nanargmax(sde_grid))
    sde_bl = float(sde_grid[j_bl])
    ev_blind = _eval_ephemeris(df, float(res_bl.period[j_bl]), float(res_bl.transit_time[j_bl]), float(res_bl.duration[j_bl]))

    # Compute LAG/SML ratio where available
    def _lag_sml(ev):
        s_d = ev.get("sml_depth_ppm")
        l_d = ev.get("lag_depth_ppm")
        if s_d is not None and l_d is not None and abs(s_d) > 10:
            return round(l_d / s_d, 2)
        return None

    # Decision rule (strict, transparent, matching tess_top4_analysis.py):
    ex_snr = ev_exact["snr"] if ev_exact["snr"] is not None else -99.0
    ex_ul = ev_exact["ul_3sig_ppm"] if ev_exact["ul_3sig_ppm"] is not None else 1e9
    loc_snr = ev_local["snr"] if ev_local["snr"] is not None else -99.0
    loc_dep = ev_local["depth_ppm"] if ev_local["depth_ppm"] is not None else 0.0
    loc_lag_sml = _lag_sml(ev_local)
    loc_cent = ev_local["centroid_shift_sigma"] if ev_local["centroid_shift_sigma"] is not None else 0.0
    loc_oe = abs(ev_local["odd_even_diff_sigma"]) if ev_local["odd_even_diff_sigma"] is not None else 0.0
    loc_sec = ev_local["sec_snr"] if ev_local["sec_snr"] is not None else 0.0

    # Check if signal is detected at exact or local Gaia period AND passes blend checks
    if ex_snr >= 5.0 and ev_exact["n_transits_covered"] >= 2:
        ex_ls = _lag_sml(ev_exact)
        ex_cent = ev_exact["centroid_shift_sigma"] or 0.0
        ex_oe = abs(ev_exact["odd_even_diff_sigma"] or 0.0)
        ex_sec = ev_exact["sec_snr"] or 0.0
        if (ex_ls is not None and ex_ls >= 1.5) or ex_cent >= 4.0:
            verdict = "refuted (TESS aperture/centroid blend or scattered light)"
        elif ex_sec >= 4.0 or ex_oe >= 4.0 or (ev_exact["depth_ppm"] or 0) > 30000:
            verdict = "eclipsing binary (confirmed in TESS: secondary/odd-even/deep)"
        else:
            verdict = "TESS_transit_detected_at_Gaia_ephemeris (candidate survives — inspect)"
    elif (
        loc_snr >= 7.0
        and ev_local["n_transits_covered"] >= 3
        and loc_dep >= 0.4 * expected_tess_dep * 1e6
        and (loc_lag_sml is None or loc_lag_sml < 1.5)
        and loc_cent < 4.0
    ):
        if loc_sec >= 4.0 or loc_oe >= 4.0 or loc_dep > 30000:
            verdict = "eclipsing binary (confirmed in TESS near Gaia P)"
        else:
            verdict = "TESS_transit_detected_near_Gaia_P (candidate survives — inspect)"
    elif ev_exact["n_transits_covered"] >= 2 and exp_snr >= 5.0 and ex_ul < expected_tess_dep * 1e6:
        verdict = "refuted (no transit at Gaia ephemeris)"
    elif ev_exact["n_transits_covered"] >= 2 and ex_snr < 3.0:
        verdict = "refuted (flat in TESS at Gaia ephemeris)"
    else:
        verdict = "inconclusive (low TESS sensitivity or <2 windows covered)"

    return {
        "source_id": sid,
        "tic": tic_id,
        "tmag": round(tmag, 2) if np.isfinite(tmag) else None,
        "r_star_rsun": round(r_star, 2) if np.isfinite(r_star) else None,
        "in_ctoi": in_ctoi,
        "contratio_used": round(cr_used, 4),
        "dilution_factor": round(dilution, 4),
        "gaia_nb_3": nb_info.get("n_nb_3", 0),
        "gaia_nb_21": nb_info.get("n_nb_21", 0),
        "flux_ratio_21": nb_info.get("flux_ratio_21", 0.0),
        "tess_pipeline": src_pipe,
        "sectors": ",".join(map(str, sectors_used)),
        "n_sectors": len(sectors_used),
        "n_cadences": int(len(df)),
        "cdpp_1hr_ppm": round(float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats])), 0),
        "gaia_sigma": round(float(row["max_significance"]), 2),
        "gaia_n_vis_dip": int(row["n_vis_dip"]),
        "gaia_chrom_ok": bool(row["chrom_ok"]),
        "gaia_p_d": round(p_gaia, 5),
        "gaia_dur_hr": round(dur_hr, 2),
        "gaia_dep_ppm": round(dep_gaia * 1e6, 0),
        "exp_tess_dep_ppm": round(expected_tess_dep * 1e6, 0),
        "exp_tess_snr": round(exp_snr, 1),
        "exact_n_tr": ev_exact["n_transits_covered"],
        "exact_dep_ppm": ev_exact["depth_ppm"],
        "exact_err_ppm": ev_exact["depth_err_ppm"],
        "exact_snr": ev_exact["snr"],
        "exact_ul_3sig_ppm": ev_exact["ul_3sig_ppm"],
        "exact_sec_snr": ev_exact["sec_snr"],
        "exact_oe_sig": ev_exact["odd_even_diff_sigma"],
        "exact_lag_sml": _lag_sml(ev_exact),
        "exact_cent_sig": ev_exact["centroid_shift_sigma"],
        "local_p_d": ev_local["period_d"],
        "local_dep_ppm": ev_local["depth_ppm"],
        "local_snr": ev_local["snr"],
        "local_lag_sml": loc_lag_sml,
        "local_cent_sig": ev_local["centroid_shift_sigma"],
        "blind_p_d": ev_blind["period_d"],
        "blind_sde": round(sde_bl, 2),
        "blind_dep_ppm": ev_blind["depth_ppm"],
        "blind_snr": ev_blind["snr"],
        "blind_lag_sml": _lag_sml(ev_blind),
        "blind_cent_sig": ev_blind["centroid_shift_sigma"],
        "verdict": verdict,
    }


def _check_ps1_dyson(u: pd.DataFrame) -> Dict:
    ps1_cache = CACHE / "ps1_dr2_dyson.json"
    if ps1_cache.exists():
        return json.loads(ps1_cache.read_text())
    sub = u[(u["methods_flagged"].str.contains("dyson_ir_excess")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")]
    out = {}
    for _, row in sub.iterrows():
        sid = int(row["source_id"])
        ra, dec = float(row["ra"]), float(row["dec"])
        try:
            url = PS1_DR2_URL + "?" + urllib.parse.urlencode({
                "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{15.0/3600.0:.6f}",
                "columns": "[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,iMeanKronMag]",
            })
            dfp = pd.read_csv(io.StringIO(_http_get(url, timeout=25.0)))
            objs = []
            for _, p in dfp.iterrows():
                dra = (float(p["raMean"]) - ra) * math.cos(math.radians(dec)) * 3600.0
                ddec = (float(p["decMean"]) - dec) * 3600.0
                sep = math.hypot(dra, ddec)
                ipsf = float(p["iMeanPSFMag"]) if pd.notna(p.get("iMeanPSFMag")) and float(p["iMeanPSFMag"]) > -900 else np.nan
                ikron = float(p["iMeanKronMag"]) if pd.notna(p.get("iMeanKronMag")) and float(p["iMeanKronMag"]) > -900 else np.nan
                ext = (ipsf - ikron) if (np.isfinite(ipsf) and np.isfinite(ikron)) else np.nan
                objs.append({
                    "sep_arcsec": round(sep, 2),
                    "nDet": int(p["nDetections"]) if pd.notna(p.get("nDetections")) else 0,
                    "iPSF": None if not np.isfinite(ipsf) else round(ipsf, 2),
                    "i_psf_minus_kron": None if not np.isfinite(ext) else round(ext, 3),
                })
            objs.sort(key=lambda x: x["sep_arcsec"])
            out[str(sid)] = {"status": "ok", "n_objs_15": len(objs), "objects": objs[:10]}
        except Exception as e:
            out[str(sid)] = {"status": "error", "error": str(e)[:80]}
    ps1_cache.write_text(json.dumps(out, indent=2))
    return out


def main() -> None:
    t0 = time.time()
    td = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")
    u = pd.read_csv(AUDIT / "unexplained_forensic_325.csv")
    gaia_nb = json.loads((CACHE / "gaia_neighbors_42.json").read_text()) if (CACHE / "gaia_neighbors_42.json").exists() else {}

    # ExoFOP CTOI check
    ctoi_tics = set()
    try:
        ctoi_csv = CACHE / "exofop_ctoi.csv"
        if not ctoi_csv.exists():
            ctoi_csv.write_text(_http_get(EXOFOP_CTOI_URL, timeout=25.0), encoding="utf-8")
        dfc = pd.read_csv(ctoi_csv, comment="#")
        tcol = [c for c in dfc.columns if "TIC" in c.upper()][0]
        ctoi_tics = set(pd.to_numeric(dfc[tcol], errors="coerce").dropna().astype(int))
        print(f"[CTOI] Loaded {len(ctoi_tics):,} ExoFOP CTOI TIC IDs", flush=True)
    except Exception as e:
        print(f"[CTOI] warning: {e}", flush=True)

    # Pan-STARRS DR2 for the 6 clean Dyson IR excess stars
    ps1_dys = _check_ps1_dyson(u)
    print(f"[PS1-DR2 Dyson] Checked {len(ps1_dys)} clean Dyson stars:", flush=True)
    for sid_s, pv in ps1_dys.items():
        if pv.get("status") == "ok":
            nbs = [o for o in pv["objects"] if 0.5 < o["sep_arcsec"] <= 12.0]
            print(f"  Dyson {sid_s}: PS1 n_nb(0.5-12\")={len(nbs)}, top={nbs[:3]}", flush=True)
        else:
            print(f"  Dyson {sid_s}: {pv}", flush=True)

    # Archival TESS check on ALL 18 planet-bar periodic dimming candidates
    planets = td[td["passes_33500_planet_bar"] == True].reset_index(drop=True)
    print(f"\n[TESS] Verifying all {len(planets)} planet-bar periodic dimming candidates via MAST QLP/SPOC...", flush=True)
    results = []
    for idx, row in planets.iterrows():
        sid = int(row["source_id"])
        r = _verify_one_planet(row, gaia_nb.get(str(sid), {}), ctoi_tics)
        results.append(r)
        print(
            f"  [{idx+1:2d}/{len(planets)}] Gaia {sid} (TIC {r.get('tic')}, P={r.get('gaia_p_d')}d, "
            f"dep={r.get('gaia_dep_ppm')}ppm, n_vis={r.get('gaia_n_vis_dip')}): "
            f"sec={r.get('n_sectors')}, exact_SNR={r.get('exact_snr')} (exp={r.get('exp_tess_snr')}σ, "
            f"UL={r.get('exact_ul_3sig_ppm')}ppm), blind_SDE={r.get('blind_sde')} -> {r.get('verdict')}",
            flush=True,
        )

    df_res = pd.DataFrame(results)
    df_res.to_csv(AUDIT / "tess_planet_bar_18_verification.csv", index=False)
    (AUDIT / "tess_planet_bar_18_verification.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE in {time.time()-t0:.1f}s] Verdict summary:")
    print(df_res["verdict"].value_counts().to_dict())


if __name__ == "__main__":
    main()
