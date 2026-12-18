"""Complete verification for new-68.5k shortlist:
1. Patch clean_orbits_13_audit.csv & clean_dyson_16_audit.csv with live ESA Gaia DR4
   (astrometric_excess_noise, rv_renormalised_gof, DR4-DR3 dPM).
2. Run full archival MAST TESS QLP/SPOC lightcurve + blend verification on all 22
   planet-bar transit_dimming candidates (reusing _eval_ephemeris, _load_qlp_sectors,
   _load_spoc_sectors, _bin_lightcurve, SDE blind BLS, odd/even, secondary, SML/LAG).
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
from typing import Dict, List

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.timeseries import BoxLeastSquares
from astroquery.mast import Catalogs, Observations
from scipy.ndimage import median_filter

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.tess_and_mast_check_new50k import _load_spoc_sectors
from scripts.tess_top4_analysis import _bin_lightcurve, _eval_ephemeris, _load_qlp_sectors

WORK = Path("/home/antigravity/interim-151786-work")
AUDIT = WORK / "audit"
TESS_DIR = AUDIT / "tess_check"
FITS_DIR = TESS_DIR / "fits"
FITS_DIR.mkdir(parents=True, exist_ok=True)
CACHE = AUDIT / ".followup_cache"

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"


def _tap_csv(url: str, adql: str, timeout: float = 60.0) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(3):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-interim151786/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            return pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()
        except Exception as e:
            if att == 2:
                print(f"  [TAP err] {e}", flush=True)
                return pd.DataFrame()
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def patch_dr4_dr3_extras() -> None:
    df_orb = pd.read_csv(AUDIT / "clean_orbits_13_audit.csv")
    df_dys = pd.read_csv(AUDIT / "clean_dyson_16_audit.csv")
    sids = sorted(set(df_orb["source_id"].astype(int)) | set(df_dys["source_id"].astype(int)))
    id_str = ",".join(str(s) for s in sids)

    q_ex = f"""
        SELECT g.source_id, g.astrometric_excess_noise,
               g.rv_renormalised_gof, g.rv_nb_transits,
               g.pmra AS pmra_dr4, g.pmra_error AS pmra_err_dr4,
               g.pmdec AS pmdec_dr4, g.pmdec_error AS pmdec_err_dr4,
               d3.pmra AS pmra_dr3, d3.pmra_error AS pmra_err_dr3,
               d3.pmdec AS pmdec_dr3, d3.pmdec_error AS pmdec_err_dr3
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.dr3_neighbourhood AS n ON g.source_id = n.source_id AND n.angular_distance < 200.0
        LEFT JOIN gaiadr3.gaia_source AS d3 ON n.dr3_source_id = d3.source_id
        WHERE g.source_id IN ({id_str})
    """
    df_ex = _tap_csv(ESA_TAP, q_ex)
    ex_map: Dict[int, Dict] = {}
    if len(df_ex):
        df_ex = df_ex.drop_duplicates(subset=["source_id"], keep="first")
        for _, r in df_ex.iterrows():
            sid = int(r["source_id"])
            dpm_sig = np.nan
            if pd.notna(r["pmra_dr3"]) and pd.notna(r["pmra_dr4"]):
                dra = float(r["pmra_dr4"]) - float(r["pmra_dr3"])
                ddec = float(r["pmdec_dr4"]) - float(r["pmdec_dr3"])
                sra = math.hypot(float(r["pmra_err_dr4"]), float(r["pmra_err_dr3"]))
                sdec = math.hypot(float(r["pmdec_err_dr4"]), float(r["pmdec_err_dr3"]))
                dpm_sig = math.sqrt((dra / max(sra, 1e-6)) ** 2 + (ddec / max(sdec, 1e-6)) ** 2)
            ex_map[sid] = {
                "aen_mas": round(float(r["astrometric_excess_noise"]), 4) if pd.notna(r["astrometric_excess_noise"]) else None,
                "rv_rgof": round(float(r["rv_renormalised_gof"]), 2) if pd.notna(r["rv_renormalised_gof"]) else None,
                "dpm_sigma": round(dpm_sig, 2) if np.isfinite(dpm_sig) else None,
            }
    print(f"[DR4/DR3 patch] Retrieved {len(ex_map)}/{len(sids)} stars", flush=True)

    for col in ("aen_mas", "rv_rgof", "dpm_sigma"):
        df_orb[col] = [ex_map.get(int(s), {}).get(col) for s in df_orb["source_id"]]
    df_orb.to_csv(AUDIT / "clean_orbits_13_audit.csv", index=False)

    df_dys["dpm_sigma"] = [ex_map.get(int(s), {}).get("dpm_sigma") for s in df_dys["source_id"]]
    df_dys["rv_rgof"] = [ex_map.get(int(s), {}).get("rv_rgof") for s in df_dys["source_id"]]
    df_dys.to_csv(AUDIT / "clean_dyson_16_audit.csv", index=False)

    print("\n=== CLEAN ORBITS (9 clean + 4 single-visit) WITH DR4 RV_RGOF & DR4-DR3 dPM ===")
    print(df_orb[["source_id", "phot_g_mean_mag", "distance_pc", "significance", "period_d", "a0_au", "ruwe", "aen_mas", "rv_rgof", "dpm_sigma", "al_rms_drop_pct", "max_visit_chi2_frac", "orbit_audit_verdict"]].to_string(index=False))
    print("\n=== CLEAN DYSON (5 unblended) WITH DR4-DR3 dPM ===")
    print(df_dys[df_dys["dyson_audit_verdict"] == "clean_dyson_ir_excess"][["source_id", "allwise_designation", "phot_g_mean_mag", "distance_pc", "b_deg", "significance", "ph_qual", "z_w1_w3", "z_w1_w4", "t_dyson_k", "gamma_ir", "ruwe", "dpm_sigma"]].to_string(index=False))


def verify_one_tess(row: pd.Series, nb: Dict, ctoi_tics: set) -> Dict:
    sid = int(row["source_id"])
    ra = float(row["ra"])
    dec = float(row["dec"])
    p_gaia = float(row["period_d"])
    t0_gaia = float(row["t0_btjd"])
    dur_hr = float(row["dur_hr"])
    dur_d = dur_hr / 24.0
    dep_gaia = float(row["depth_frac"])

    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
    tic_id, tmag, contratio = None, np.nan, np.nan
    try:
        cat = Catalogs.query_region(c, radius=10 * u.arcsec, catalog="TIC")
        if len(cat) > 0:
            cat_df = cat.to_pandas().sort_values("dstArcSec").reset_index(drop=True)
            tic_id = int(cat_df.loc[0, "ID"])
            tmag = float(cat_df.loc[0, "Tmag"]) if pd.notna(cat_df.loc[0, "Tmag"]) else np.nan
            contratio = float(cat_df.loc[0, "contratio"]) if pd.notna(cat_df.loc[0, "contratio"]) else np.nan
    except Exception:
        pass

    in_ctoi = bool(tic_id in ctoi_tics) if tic_id is not None else False
    dil = 1.0 / (1.0 + (contratio if np.isfinite(contratio) else 0.0))
    exp_dep_ppm = dep_gaia * 1e6 * dil

    star_dir = FITS_DIR / f"gaia_{sid}"
    star_dir.mkdir(parents=True, exist_ok=True)
    qlp_files = sorted(str(p) for p in star_dir.rglob("*qlp*llc.fits"))
    spoc_files = sorted(str(p) for p in star_dir.rglob("*lc.fits") if "qlp" not in str(p).lower())

    if tic_id is not None and not qlp_files and not spoc_files:
        try:
            obs = Observations.query_criteria(
                coordinates=f"{ra} {dec}", radius="0.005 deg",
                obs_collection="HLSP", provenance_name="QLP",
            )
            if len(obs) > 0:
                prods = Observations.get_product_list(obs)
                fits_p = prods[[str(fn).endswith(".fits") and f"{tic_id:016d}" in str(fn) for fn in prods["productFilename"]]]
                if len(fits_p) > 6:
                    fits_p = fits_p[:6]
                if len(fits_p) > 0:
                    Observations.download_products(fits_p, download_dir=str(star_dir), verbose=False)
                qlp_files = sorted(str(p) for p in star_dir.rglob("*qlp*llc.fits"))
        except Exception:
            pass

        if not qlp_files:
            try:
                obs_s = Observations.query_criteria(target_name=str(tic_id), provenance_name=["SPOC", "TESS-SPOC"])
                if len(obs_s) > 0:
                    prods_s = Observations.get_product_list(obs_s)
                    fits_s = Observations.filter_products(prods_s, extension="fits", productSubGroupDescription=["LC", "LLC"])
                    if len(fits_s) > 6:
                        fits_s = fits_s[:6]
                    if len(fits_s) > 0:
                        Observations.download_products(fits_s, download_dir=str(star_dir), verbose=False)
                    spoc_files = sorted(str(p) for p in star_dir.rglob("*lc.fits") if "qlp" not in str(p).lower())
            except Exception:
                pass

    df_lc = pd.DataFrame()
    sec_stats: List[Dict] = []
    src_pipe = "none"
    if qlp_files:
        df_lc, sec_stats = _load_qlp_sectors(qlp_files, detrend_win_d=0.75 if p_gaia < 4.0 else 1.2)
        src_pipe = "QLP"
    elif spoc_files:
        df_lc, sec_stats = _load_spoc_sectors(spoc_files, detrend_win_d=0.75 if p_gaia < 4.0 else 1.2)
        src_pipe = "SPOC"

    base = {
        "source_id": sid,
        "tic_id": tic_id,
        "in_ctoi": in_ctoi,
        "phot_g_mean_mag": round(float(row["phot_g_mean_mag"]), 3),
        "tmag": round(tmag, 3) if np.isfinite(tmag) else None,
        "contratio": round(contratio, 4) if np.isfinite(contratio) else None,
        "gaia_nb_15": nb.get("gaia_nb_15arcsec", 0),
        "gaia_snr": round(float(row["max_significance"]), 2),
        "gaia_period_d": round(p_gaia, 6),
        "gaia_depth_ppm": round(dep_gaia * 1e6, 0),
        "gaia_n_vis_dip": int(row["n_vis_dip"]),
        "chrom_ok": bool(row["chrom_ok"]),
        "tess_prod": src_pipe,
        "tess_n_sectors": len(sec_stats),
        "tess_n_pts": int(len(df_lc)),
        "tess_med_cdpp_ppm": round(float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats])), 0) if sec_stats else None,
    }
    if len(df_lc) < 50:
        base["tess_verdict"] = "no_archival_tess_lc"
        base["tess_note"] = f"No TESS QLP/SPOC LC on MAST (TIC {tic_id}, T={base['tmag']})"
        return base

    ev_exact = _eval_ephemeris(df_lc, p_gaia, t0_gaia, dur_d)
    exp_snr = exp_dep_ppm / max(ev_exact.get("depth_err_ppm") or 1e9, 1.0)

    tb, fb, feb = _bin_lightcurve(df_lc["time"].to_numpy(float), df_lc["flux"].to_numpy(float), df_lc["flux_err"].to_numpy(float), 1.0 / 48.0)
    bls_bin = BoxLeastSquares(tb, fb, dy=feb)
    durs_loc = np.unique(np.clip([0.6 * dur_d, dur_d, 1.4 * dur_d], 0.03, 0.30))
    p_loc_grid = np.linspace(max(0.45, p_gaia - 0.06), p_gaia + 0.06, 1500)
    res_loc = bls_bin.power(p_loc_grid, durs_loc, objective="snr")
    j_loc = int(np.nanargmax(res_loc.power))
    ev_local = _eval_ephemeris(df_lc, float(res_loc.period[j_loc]), float(res_loc.transit_time[j_loc]), float(res_loc.duration[j_loc]))

    f_grid = np.linspace(1.0 / 18.0, 1.0 / 0.45, 8000)
    p_bl_grid = 1.0 / f_grid[::-1]
    res_bl = bls_bin.power(p_bl_grid, np.array([0.04, 0.08, 0.13, 0.20]), objective="snr")
    pw = np.asarray(res_bl.power, dtype=float)
    pw_base = median_filter(pw, size=251, mode="nearest")
    pw_det = pw - pw_base
    pw_mad = max(1e-9, 1.4826 * float(np.nanmedian(np.abs(pw_det - np.nanmedian(pw_det)))))
    sde_grid = (pw_det - float(np.nanmedian(pw_det))) / pw_mad
    j_bl = int(np.nanargmax(sde_grid))
    sde_bl = float(sde_grid[j_bl])
    ev_blind = _eval_ephemeris(df_lc, float(res_bl.period[j_bl]), float(res_bl.transit_time[j_bl]), float(res_bl.duration[j_bl]))

    def _lag_sml(ev):
        sd, ld = ev.get("sml_depth_ppm"), ev.get("lag_depth_ppm")
        return round(ld / sd, 2) if (sd is not None and ld is not None and abs(sd) > 10) else None

    ex_snr = float(ev_exact.get("snr") or 0.0)
    loc_snr = float(ev_local.get("snr") or 0.0)
    bl_snr = float(ev_blind.get("snr") or 0.0)
    bl_dep = float(ev_blind.get("depth_ppm") or 0.0)
    bl_sec = float(ev_blind.get("sec_snr") or 0.0)
    bl_p = float(res_bl.period[j_bl])

    if sde_bl >= 7.5 and bl_snr >= 7.0 and bl_dep > 300:
        if bl_sec >= 4.0 or bl_dep >= 25000:
            verdict = "tess_eclipsing_binary"
            note = f"TESS blind BLS P={bl_p:.6f}d dep={bl_dep:.0f}ppm (SDE={sde_bl:.1f}, SNR={bl_snr:.1f}, sec={bl_sec:.1f}sig, LAG/SML={_lag_sml(ev_blind)})"
        else:
            verdict = "tess_planet_candidate_check"
            note = f"TESS blind BLS P={bl_p:.6f}d dep={bl_dep:.0f}ppm (SDE={sde_bl:.1f}, SNR={bl_snr:.1f}, sec={bl_sec:.1f}sig, contratio={base['contratio']}, LAG/SML={_lag_sml(ev_blind)})"
    elif ex_snr >= 5.0 and float(ev_exact.get("depth_ppm") or 0.0) > 250:
        verdict = "tess_ephemeris_match_check"
        note = f"TESS exact P={p_gaia:.5f}d dep={ev_exact.get('depth_ppm'):.0f}ppm ({ex_snr:.1f}sig)"
    elif exp_snr >= 4.0:
        verdict = "refuted_by_tess"
        note = f"Expected TESS SNR={exp_snr:.1f}sig at diluted {exp_dep_ppm:.0f}ppm; observed exact={ex_snr:.1f}sig, loc={loc_snr:.1f}sig, blind SDE={sde_bl:.1f}"
    else:
        verdict = "refuted_or_low_tess_snr"
        note = f"Low TESS SNR (exp={exp_snr:.1f}sig, CDPP={base['tess_med_cdpp_ppm']}ppm); exact={ex_snr:.1f}sig, blind SDE={sde_bl:.1f}"

    base.update({
        "exact_dep_ppm": round(float(ev_exact.get("depth_ppm") or 0.0), 0),
        "exact_snr": round(ex_snr, 2),
        "exp_tess_snr": round(exp_snr, 1),
        "loc_best_p": round(float(res_loc.period[j_loc]), 6),
        "loc_best_snr": round(loc_snr, 2),
        "blind_p_d": round(bl_p, 6),
        "blind_dep_ppm": round(bl_dep, 0),
        "blind_snr": round(bl_snr, 2),
        "blind_sde": round(sde_bl, 2),
        "blind_sec_snr": round(bl_sec, 2),
        "blind_lag_sml": _lag_sml(ev_blind),
        "tess_verdict": verdict,
        "tess_note": note,
    })
    return base


def main() -> None:
    t0 = time.time()
    patch_dr4_dr3_extras()

    td_ep = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")
    pb = td_ep[td_ep["passes_33500_planet_bar"] == True].copy().reset_index(drop=True)
    nb_map = {int(k): v for k, v in json.loads((CACHE / "gaia_dr4_neighbors_51.json").read_text()).items()}

    ctoi_tics = set()
    try:
        req = urllib.request.Request(EXOFOP_CTOI_URL, headers={"User-Agent": "gaia-dr4-interim151786/1.0"})
        with urllib.request.urlopen(req, timeout=20.0) as resp:
            df_ct = pd.read_csv(io.StringIO(resp.read().decode("utf-8", errors="replace")))
            if "TIC ID" in df_ct.columns:
                ctoi_tics = set(pd.to_numeric(df_ct["TIC ID"], errors="coerce").dropna().astype(int))
    except Exception:
        pass

    cache_tess = CACHE / "tess_22_cache.json"
    tmap: Dict[str, Dict] = json.loads(cache_tess.read_text()) if cache_tess.exists() else {}

    rows = []
    print(f"\n[TESS] Verifying {len(pb)} planet-bar candidates...", flush=True)
    for idx, row in pb.iterrows():
        sid = int(row["source_id"])
        if str(sid) in tmap:
            tr = tmap[str(sid)]
        else:
            tr = verify_one_tess(row, nb_map.get(sid, {}), ctoi_tics)
            tmap[str(sid)] = tr
            cache_tess.write_text(json.dumps(tmap, indent=2) + "\n", encoding="utf-8")
        rows.append(tr)
        print(f"  [TESS {idx+1:2d}/{len(pb)}] {sid} (TIC {tr['tic_id']}): {tr['tess_verdict']} | {tr['tess_note']}", flush=True)

    df_tess = pd.DataFrame(rows)
    df_tess.to_csv(AUDIT / "tess_planet_bar_22_verification.csv", index=False)
    print("\n=== TESS PLANET-BAR VERIFICATION SUMMARY ===")
    print(df_tess["tess_verdict"].value_counts().to_dict())
    print(f"Elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
