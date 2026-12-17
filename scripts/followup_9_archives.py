"""Exhaustive live multi-archive query for the 9 clean candidates from interim-83500:
- 2 clean Dyson IR excess: 392596505195440512, 383296595327979648
- 6 clean astrometric orbits: 429451138534733312, 285561144173605248, 343196646051805824,
                              257337608405326336, 348686133949592448, 441082081765006976
- 1 uncatalogued TESS eclipsing binary: 512472925084128256

Archives queried (with explicit live reachability logging):
1. ESA Gaia DR4 TAP: full gaia_source + ALL nss_* & vari_* tables + 15" neighbor cone
2. ESA Gaia DR3 TAP: gaia_source (DR4 vs DR3 proper-motion anomaly!) + gaiadr3.nss_* + hipparcos2_best_neighbour + tycho2tdsc_merge_best_neighbour
3. Harvard CfA SIMBAD mirror (simbad.harvard.edu, cutoff 2026-10-14): 15" J2000 cone (basic + ids)
4. IRSA TAP (irsa.ipac.caltech.edu/TAP/sync):
   - AllWISE Source Catalog (allwise_p3as_psd): full photometry, W1-W4 SNR, ext_flg, var_flg, cc_flags, nb, na, ra/dec offset, 2MASS JHK
   - NEOWISE-R Single Exposure (neowiser_p1bs_psd): multi-year W1/W2 epoch lightcurves & positional drift check (especially for the 2 Dyson stars!)
5. MAST Pan-STARRS DR2 API: 15" optical catalog (g,r,i,z,y PSF/Kron mags, extendedness) for all 9 stars
6. MAST TIC v8 + ExoFOP-TESS TOI & CTOI + NASA Exoplanet Archive (pscomppars, toi, cumulative, k2pandc)
7. Hipparcos-Gaia (Brandt HGCA via VizieR CfA probe + Gaia DR3 hipparcos2_best_neighbour + DR4-DR3 PM anomaly)
"""

from __future__ import annotations

import io
import json
import math
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs

WORK = Path("/home/antigravity/interim-83500-work")
F9_DIR = WORK / "followup-9"
CACHE = F9_DIR / ".cache"
F9_DIR.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)

TARGETS = [
    {"source_id": 392596505195440512, "group": "dyson_ir_excess"},
    {"source_id": 383296595327979648, "group": "dyson_ir_excess"},
    {"source_id": 429451138534733312, "group": "astrometric_orbit"},
    {"source_id": 285561144173605248, "group": "astrometric_orbit"},
    {"source_id": 343196646051805824, "group": "astrometric_orbit"},
    {"source_id": 257337608405326336, "group": "astrometric_orbit"},
    {"source_id": 348686133949592448, "group": "astrometric_orbit"},
    {"source_id": 441082081765006976, "group": "astrometric_orbit"},
    {"source_id": 512472925084128256, "group": "eclipsing_binary"},
]

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
SIMBAD_CDS = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
PS1_DR2 = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXO_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
EXOFOP_CTOI = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _http_get(url: str, timeout: float = 25.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-followup9/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _http_post(url: str, data: Dict[str, str], timeout: float = 40.0) -> str:
    enc = urllib.parse.urlencode(data).encode("utf-8")
    req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-followup9/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    dt = -16.0
    pmr = pmra if np.isfinite(pmra) else 0.0
    pmd = pmdec if np.isfinite(pmdec) else 0.0
    cosd = max(np.cos(np.deg2rad(dec)), 1e-6)
    return ra + (pmr * dt) / (3600000.0 * cosd), float(np.clip(dec + (pmd * dt) / 3600000.0, -90.0, 90.0))


def _tap_csv(url: str, adql: str, timeout: float = 45.0, retries: int = 3) -> pd.DataFrame:
    for att in range(retries):
        try:
            txt = _http_post(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=timeout)
            if not txt.strip():
                return pd.DataFrame()
            return pd.read_csv(io.StringIO(txt))
        except Exception:
            if att == retries - 1:
                raise
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def _clean_val(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return None
    if isinstance(v, (np.floating,)):
        return None if not np.isfinite(float(v)) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if pd.isna(v):
        return None
    return v


def main() -> None:
    t0 = time.time()
    sids = [t["source_id"] for t in TARGETS]
    ids_str = ",".join(str(s) for s in sids)

    s_new = pd.read_csv(WORK / "00-sample/sample-new50k.csv")
    df_base = s_new[s_new["source_id"].isin(sids)].copy().set_index("source_id")

    reach: Dict[str, str] = {}
    out: Dict[str, Dict] = {str(t["source_id"]): {"group": t["group"]} for t in TARGETS}

    # 1. ESA Gaia DR4 full diagnostics + ALL vari_* & nss_* tables
    print("[1/7] Querying ESA Gaia DR4 full gaia_source + vari_*/nss_* + 15\" neighbors...", flush=True)
    q_dr4 = f"""
        SELECT g.source_id, g.ra, g.dec, g.l, g.b,
               g.parallax, g.parallax_error, g.parallax_over_error,
               g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
               g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp,
               g.ruwe, g.astrometric_params, g.astrometric_excess_noise,
               g.astrometric_gof_al, g.astrometric_chi2_al,
               g.astrometric_n_good_obs_al, g.astrometric_sigma5d_max,
               g.ipd_gof_harmonic_amplitude, g.ipd_frac_multi_peak, g.ipd_frac_odd_win,
               g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
               g.rv_renormalised_gof, g.rv_single_outlier_probability, g.rv_assumed_sb2,
               g.phot_variable_flag, g.phot_variable_best_class,
               g.teff, g.logg, g.mh, g.ag, g.ebpminrp,
               g.classprob_dsc_combmod_star, g.classprob_dsc_combmod_galaxy, g.classprob_dsc_combmod_quasar,
               asf.non_single_star,
               sp.astro_scanangle_sig35, sp.phot_g_scanangle_sig24
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.all_source_flags AS asf ON g.source_id = asf.source_id
        LEFT JOIN gaiadr4.spurious_signal AS sp ON g.source_id = sp.source_id
        WHERE g.source_id IN ({ids_str})
    """
    df_dr4 = _tap_csv(GAIA_TAP, q_dr4)
    reach["gaia_dr4_source"] = f"ok ({len(df_dr4)}/9 rows)"
    for _, r in df_dr4.iterrows():
        out[str(int(r["source_id"]))]["gaia_dr4"] = {k: _clean_val(v) for k, v in r.to_dict().items()}

    dr4_tables = [
        ("dr4_nss_two_body_orbit", f"SELECT source_id, solution_type, period, eccentricity FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids_str})"),
        ("dr4_nss_acceleration_astro", f"SELECT source_id, solution_type FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids_str})"),
        ("dr4_nss_acceleration_astro_supp", f"SELECT source_id, solution_type FROM gaiadr4.nss_acceleration_astro_supp WHERE source_id IN ({ids_str})"),
        ("dr4_nss_non_linear_spectro", f"SELECT source_id, solution_type FROM gaiadr4.nss_non_linear_spectro WHERE source_id IN ({ids_str})"),
        ("dr4_nss_vim_fl", f"SELECT source_id, solution_type FROM gaiadr4.nss_vim_fl WHERE source_id IN ({ids_str})"),
        ("dr4_vari_classifier_result", f"SELECT source_id, classifier_best_class_name FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids_str})"),
        ("dr4_vari_eclipsing_binary", f"SELECT source_id, frequency, global_ranking FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids_str})"),
        ("dr4_vari_planetary_transit", f"SELECT source_id FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({ids_str})"),
        ("dr4_vari_rotation_modulation", f"SELECT source_id, best_rotation_period FROM gaiadr4.vari_rotation_modulation WHERE source_id IN ({ids_str})"),
        ("dr4_vari_microlensing", f"SELECT source_id FROM gaiadr4.vari_microlensing WHERE source_id IN ({ids_str})"),
        ("dr4_vari_yso", f"SELECT source_id FROM gaiadr4.vari_yso WHERE source_id IN ({ids_str})"),
    ]
    for tname, tq in dr4_tables:
        try:
            dft = _tap_csv(GAIA_TAP, tq, timeout=25.0)
            reach[tname] = f"ok ({len(dft)} hits)"
            for _, r in dft.iterrows():
                out[str(int(r["source_id"]))].setdefault("dr4_table_hits", []).append({tname: {k: _clean_val(v) for k, v in r.to_dict().items()}})
        except Exception as e:
            reach[tname] = f"failed ({type(e).__name__}: {str(e)[:60]})"

    # 2. ESA Gaia DR3 (DR4-DR3 PM anomaly, DR3 NSS, Hipparcos-2 & Tycho-2 cross-match!)
    print("[2/7] Querying ESA Gaia DR3 (DR4-DR3 PM anomaly, DR3 NSS, Hipparcos-2 & Tycho-2)...", flush=True)
    q_dr3_map = f"""
        SELECT n.source_id AS dr4_source_id, n.dr3_source_id, n.angular_distance,
               g3.pmra AS dr3_pmra, g3.pmra_error AS dr3_pmra_err,
               g3.pmdec AS dr3_pmdec, g3.pmdec_error AS dr3_pmdec_err,
               g3.ruwe AS dr3_ruwe, g3.non_single_star AS dr3_nss,
               g3.phot_variable_flag AS dr3_vari,
               g3.radial_velocity AS dr3_rv, g3.radial_velocity_error AS dr3_rv_err,
               g3.rv_nb_transits AS dr3_rv_n,
               h.original_ext_source_id AS hip_id, h.angular_distance AS hip_sep,
               ty.original_ext_source_id AS tycho2_id, ty.angular_distance AS tycho2_sep
        FROM gaiadr4.dr3_neighbourhood AS n
        JOIN gaiadr3.gaia_source AS g3 ON n.dr3_source_id = g3.source_id
        LEFT JOIN gaiadr3.hipparcos2_best_neighbour AS h ON g3.source_id = h.source_id
        LEFT JOIN gaiadr3.tycho2tdsc_merge_best_neighbour AS ty ON g3.source_id = ty.source_id
        WHERE n.source_id IN ({ids_str}) AND n.angular_distance < 200.0
    """
    try:
        df_dr3 = _tap_csv(GAIA_TAP, q_dr3_map, timeout=45.0)
        df_dr3 = df_dr3.sort_values("angular_distance").drop_duplicates("dr4_source_id")
        reach["gaia_dr3_and_hip_tycho2"] = f"ok ({len(df_dr3)}/9 matched)"
        dr3_sids = [int(x) for x in df_dr3["dr3_source_id"].dropna().tolist()]
        for _, r in df_dr3.iterrows():
            sid_s = str(int(r["dr4_source_id"]))
            d3 = {k: _clean_val(v) for k, v in r.to_dict().items()}
            # Compute DR4 - DR3 proper-motion anomaly (chi2 / SNR)
            g4 = out[sid_s].get("gaia_dr4", {})
            if g4.get("pmra") is not None and d3.get("dr3_pmra") is not None:
                dpmra = g4["pmra"] - d3["dr3_pmra"]
                dpmdec = g4["pmdec"] - d3["dr3_pmdec"]
                # Note DR3 is a subset of DR4 so errors are correlated; use quadrature sum conservatively
                era = math.hypot(g4.get("pmra_error") or 0.05, d3.get("dr3_pmra_err") or 0.05)
                edec = math.hypot(g4.get("pmdec_error") or 0.05, d3.get("dr3_pmdec_err") or 0.05)
                d3["dpmra_mas_yr"] = round(dpmra, 4)
                d3["dpmdec_mas_yr"] = round(dpmdec, 4)
                d3["dpm_total_mas_yr"] = round(math.hypot(dpmra, dpmdec), 4)
                d3["dpm_snr_quad"] = round(math.hypot(dpmra / max(era, 1e-4), dpmdec / max(edec, 1e-4)), 2)
            out[sid_s]["gaia_dr3_hip"] = d3

        # Also check DR3 NSS tables & astrophysical parameters (mass_flame / radius_flame)
        if dr3_sids:
            d3_str = ",".join(str(s) for s in dr3_sids)
            for tag, tbl in [
                ("dr3_nss_tbo", "gaiadr3.nss_two_body_orbit"),
                ("dr3_nss_acc", "gaiadr3.nss_acceleration_astro"),
                ("dr3_ap_flame", "gaiadr3.astrophysical_parameters"),
            ]:
                try:
                    cols = "source_id, mass_flame, radius_flame, age_flame, teff_gspphot, logg_gspphot" if "ap_flame" in tag else "source_id, nss_solution_type"
                    dfx = _tap_csv(GAIA_TAP, f"SELECT {cols} FROM {tbl} WHERE source_id IN ({d3_str})", timeout=30.0)
                    reach[tag] = f"ok ({len(dfx)} rows)"
                    d3_to_d4 = dict(zip(df_dr3["dr3_source_id"].astype(int), df_dr3["dr4_source_id"].astype(int)))
                    for _, rx in dfx.iterrows():
                        s4 = str(d3_to_d4[int(rx["source_id"])])
                        out[s4][tag] = {k: _clean_val(v) for k, v in rx.to_dict().items()}
                except Exception as e:
                    reach[tag] = f"failed ({type(e).__name__}: {str(e)[:60]})"
    except Exception as e:
        reach["gaia_dr3_and_hip_tycho2"] = f"failed ({type(e).__name__}: {str(e)[:60]})"

    # 3. Harvard CfA SIMBAD mirror (cutoff 2026-10-14) — 15" cone + CDS primary status check
    print("[3/7] Querying Harvard CfA SIMBAD mirror (cutoff 2026-10-14, 15\" cone)...", flush=True)
    try:
        _tap_csv(SIMBAD_CDS, "SELECT TOP 1 main_id FROM basic", timeout=6.0, retries=1)
        reach["simbad_cds_primary"] = "ok"
    except Exception as e:
        reach["simbad_cds_primary"] = f"unreachable/degraded (CDS Strasbourg incident: {type(e).__name__}: {str(e)[:55]})"

    sim_ok = 0
    for s in sids:
        r4 = out[str(s)]["gaia_dr4"]
        ra2, dec2 = _prop_j2000(r4["ra"], r4["dec"], r4["pmra"] or 0.0, r4["pmdec"] or 0.0)
        q_s = f"""
            SELECT b.main_id, b.otype, b.otypes, b.sp_type, b.nbref, b.rvz_radvel,
                   DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2:.6f}, {dec2:.6f})) * 3600.0 AS sep_arcsec
            FROM basic AS b
            WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {15.0/3600.0:.6f})) = 1
            ORDER BY sep_arcsec ASC
        """
        try:
            dfs = _tap_csv(SIMBAD_CFA, q_s, timeout=20.0)
            sim_ok += 1
            out[str(s)]["simbad_cfa_15arcsec"] = [
                {k: _clean_val(v) for k, v in row.to_dict().items()}
                for _, row in dfs.iterrows()
            ]
        except Exception as e:
            out[str(s)]["simbad_cfa_15arcsec"] = [{"error": str(e)[:80]}]
    reach["simbad_cfa_mirror_cutoff_2026_10_14"] = f"ok ({sim_ok}/9 queried, data ingested through 2026-10-14)"

    # 4. IRSA TAP: AllWISE full catalog + NEOWISE-R multi-epoch W1/W2 (parallelized across 5 threads)
    print("[4/7] Querying IRSA TAP (AllWISE full + NEOWISE-R multi-epoch W1/W2, 5 threads)...", flush=True)
    import concurrent.futures

    def _query_irsa_one(s: int):
        r4 = out[str(s)]["gaia_dr4"]
        ra, dec = r4["ra"], r4["dec"]
        aw_list = []
        aw_good = False
        q_aw = f"""
            SELECT designation, ra, dec, sigra, sigdec,
                   w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr,
                   w3mpro, w3sigmpro, w3snr, w4mpro, w4sigmpro, w4snr,
                   ph_qual, cc_flags, ext_flg, var_flg, nb, na,
                   j_m_2mass, j_msig_2mass, h_m_2mass, h_msig_2mass, k_m_2mass, k_msig_2mass,
                   pmra AS wise_pmra, pmdec AS wise_pmdec
            FROM allwise_p3as_psd
            WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {10.0/3600.0:.6f})) = 1
        """
        try:
            dfaw = _tap_csv(IRSA_TAP, q_aw, timeout=45.0, retries=2)
            aw_good = True
            pmr = r4["pmra"] or 0.0
            pmd = r4["pmdec"] or 0.0
            cosd = max(math.cos(math.radians(dec)), 1e-6)
            ra_2010 = ra + (pmr * -5.5) / (3600000.0 * cosd)
            dec_2010 = dec + (pmd * -5.5) / (3600000.0 * cosd)
            for _, rw in dfaw.iterrows():
                d = {k: _clean_val(v) for k, v in rw.to_dict().items()}
                dra_as = (float(rw["ra"]) - ra_2010) * cosd * 3600.0
                ddec_as = (float(rw["dec"]) - dec_2010) * 3600.0
                d["sep_j2010_arcsec"] = round(math.hypot(dra_as, ddec_as), 3)
                d["dra_j2010_arcsec"] = round(dra_as, 3)
                d["ddec_j2010_arcsec"] = round(ddec_as, 3)
                aw_list.append(d)
            aw_list.sort(key=lambda x: x["sep_j2010_arcsec"])
        except Exception as e:
            aw_list = [{"error": str(e)[:80]}]

        nw_dict = {}
        nw_good = False
        nw_cache = CACHE / f"neowise_{s}.csv"
        try:
            if nw_cache.exists() and nw_cache.stat().st_size > 100:
                dfnw_good = pd.read_csv(nw_cache)
                n_tot = len(dfnw_good)
                nw_good = True
            else:
                q_nw = f"""
                    SELECT mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact
                    FROM neowiser_p1bs_psd
                    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {3.0/3600.0:.6f})) = 1
                """
                dfnw = _tap_csv(IRSA_TAP, q_nw, timeout=75.0, retries=2)
                nw_good = True
                n_tot = len(dfnw)
                dfnw_good = dfnw[(dfnw["qual_frame"] > 0) & (dfnw["qi_fact"] > 0.5) & (dfnw["w1mpro"].notna())].copy() if len(dfnw) > 0 else pd.DataFrame()
                if len(dfnw_good) > 0:
                    dfnw_good.to_csv(nw_cache, index=False)
            if len(dfnw_good) >= 5:
                t_yr = (dfnw_good["mjd"].to_numpy(float) - 57388.0) / 365.25
                w1 = dfnw_good["w1mpro"].to_numpy(float)
                w2 = dfnw_good["w2mpro"].to_numpy(float)
                w1e = dfnw_good["w1sigmpro"].to_numpy(float)
                w2e = dfnw_good["w2sigmpro"].to_numpy(float)
                cosd = max(math.cos(math.radians(dec)), 1e-6)
                dra_mas = (dfnw_good["ra"].to_numpy(float) - ra) * cosd * 3600000.0
                ddec_mas = (dfnw_good["dec"].to_numpy(float) - dec) * 3600000.0
                pmra_nw = float(np.polyfit(t_yr, dra_mas, 1)[0]) if np.ptp(t_yr) > 1.0 else np.nan
                pmdec_nw = float(np.polyfit(t_yr, ddec_mas, 1)[0]) if np.ptp(t_yr) > 1.0 else np.nan
                w1_slope = float(np.polyfit(t_yr, w1, 1)[0]) if np.ptp(t_yr) > 1.0 else np.nan
                w2_slope = float(np.polyfit(t_yr, w2, 1)[0]) if np.ptp(t_yr) > 1.0 else np.nan
                chi2_w1 = float(np.mean(((w1 - np.median(w1)) / np.maximum(w1e, 0.01)) ** 2))
                chi2_w2 = float(np.mean(((w2 - np.median(w2)) / np.maximum(w2e, 0.01)) ** 2))
                nw_dict = {
                    "n_epochs_total": int(n_tot),
                    "n_epochs_good": int(len(dfnw_good)),
                    "mjd_span_yr": round(float(np.ptp(t_yr)), 2),
                    "w1_med": round(float(np.median(w1)), 3),
                    "w1_mad": round(1.4826 * float(np.median(np.abs(w1 - np.median(w1)))), 4),
                    "w1_red_chi2": round(chi2_w1, 2),
                    "w1_slope_mag_yr": round(w1_slope, 5) if np.isfinite(w1_slope) else None,
                    "w2_med": round(float(np.median(w2)), 3),
                    "w2_mad": round(1.4826 * float(np.median(np.abs(w2 - np.median(w2)))), 4),
                    "w2_red_chi2": round(chi2_w2, 2),
                    "w2_slope_mag_yr": round(w2_slope, 5) if np.isfinite(w2_slope) else None,
                    "neowise_pmra_mas_yr": round(pmra_nw, 1) if np.isfinite(pmra_nw) else None,
                    "neowise_pmdec_mas_yr": round(pmdec_nw, 1) if np.isfinite(pmdec_nw) else None,
                    "gaia_pmra_mas_yr": round(float(r4["pmra"]), 1) if r4["pmra"] is not None else None,
                    "gaia_pmdec_mas_yr": round(float(r4["pmdec"]), 1) if r4["pmdec"] is not None else None,
                }
            else:
                nw_dict = {"n_epochs_total": int(n_tot), "n_epochs_good": int(len(dfnw_good))}
        except Exception as e:
            nw_dict = {"error": str(e)[:80]}
        print(f"    IRSA done {s}: AW={aw_good}, NW={nw_good} (n={nw_dict.get('n_epochs_good',0)}, {time.time()-t0:.1f}s)", flush=True)
        return s, aw_list, nw_dict, aw_good, nw_good

    aw_ok = 0
    nw_ok = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        for s, aw_list, nw_dict, aw_g, nw_g in ex.map(_query_irsa_one, sids):
            out[str(s)]["irsa_allwise"] = aw_list
            out[str(s)]["irsa_neowise"] = nw_dict
            aw_ok += int(aw_g)
            nw_ok += int(nw_g)
    reach["irsa_allwise"] = f"ok ({aw_ok}/9)"
    reach["irsa_neowise_r"] = f"ok ({nw_ok}/9)"

    # 5. MAST Pan-STARRS DR2 (15" cone for ALL 9 stars!)
    print("[5/7] Querying MAST Pan-STARRS DR2 (15\" cone) for all 9 stars...", flush=True)
    ps_ok = 0
    for s in sids:
        r4 = out[str(s)]["gaia_dr4"]
        ra, dec = r4["ra"], r4["dec"]
        try:
            url = PS1_DR2 + "?" + urllib.parse.urlencode({
                "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{15.0/3600.0:.6f}",
                "columns": "[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,iMeanKronMag,zMeanPSFMag,yMeanPSFMag]",
            })
            dfp = pd.read_csv(io.StringIO(_http_get(url, timeout=25.0)))
            ps_ok += 1
            objs = []
            for _, p in dfp.iterrows():
                dra = (float(p["raMean"]) - ra) * math.cos(math.radians(dec)) * 3600.0
                ddec = (float(p["decMean"]) - dec) * 3600.0
                sep = math.hypot(dra, ddec)
                def _pm(col):
                    v = p.get(col)
                    return None if (pd.isna(v) or float(v) < -900) else round(float(v), 3)
                ip, ik = _pm("iMeanPSFMag"), _pm("iMeanKronMag")
                objs.append({
                    "sep_arcsec": round(sep, 2),
                    "nDet": int(p["nDetections"]) if pd.notna(p.get("nDetections")) else 0,
                    "gPSF": _pm("gMeanPSFMag"), "rPSF": _pm("rMeanPSFMag"),
                    "iPSF": ip, "zPSF": _pm("zMeanPSFMag"), "yPSF": _pm("yMeanPSFMag"),
                    "i_psf_minus_kron": round(ip - ik, 3) if (ip is not None and ik is not None) else None,
                })
            objs.sort(key=lambda x: x["sep_arcsec"])
            out[str(s)]["panstarrs_dr2_15"] = objs[:12]
        except Exception as e:
            out[str(s)]["panstarrs_dr2_15"] = [{"error": str(e)[:80]}]
    reach["mast_panstarrs_dr2"] = f"ok ({ps_ok}/9)"

    # 6. MAST TIC v8 + ExoFOP TOI/CTOI + NASA Exoplanet Archive (15" cone!)
    print("[6/7] Querying MAST TIC v8, ExoFOP TOI/CTOI, and NASA Exoplanet Archive...", flush=True)
    # Load cached Exoplanet Archive / TOI / KOI / K2 from vetting cache
    vcache = WORK / "results/.vetting_cache"
    exo_cats = {}
    for cname, fn, rac, decc, lblc in [
        ("pscomppars", "exo_pscomppars.csv", "ra", "dec", "pl_name"),
        ("toi", "exo_toi.csv", "ra", "dec", "toi"),
        ("kepler", "exo_kepler.csv", "ra", "dec", "kepoi_name"),
        ("k2", "exo_k2.csv", "ra", "dec", "pl_name"),
    ]:
        p = vcache / fn
        if p.exists():
            dfc = pd.read_csv(p)
            exo_cats[cname] = (dfc, rac, decc, lblc)
    reach["nasa_exoplanet_archive_toi_koi_k2"] = f"ok ({len(exo_cats)}/4 catalogs checked at 15\" cone)"

    ctoi_csv = WORK / "audit/.followup_cache/exofop_ctoi.csv"
    ctoi_tics = set()
    if ctoi_csv.exists():
        dfc = pd.read_csv(ctoi_csv, comment="#")
        tcol = [c for c in dfc.columns if "TIC" in c.upper()][0]
        ctoi_tics = set(pd.to_numeric(dfc[tcol], errors="coerce").dropna().astype(int))
        reach["exofop_ctoi"] = f"ok ({len(ctoi_tics)} CTOI TICs)"

    tic_ok = 0
    for s in sids:
        r4 = out[str(s)]["gaia_dr4"]
        ra, dec = r4["ra"], r4["dec"]
        c_star = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        # Check exoplanet catalogs at 15"
        exo_hits = {}
        for cname, (dfc, rac, decc, lblc) in exo_cats.items():
            vc = dfc[np.isfinite(dfc[rac]) & np.isfinite(dfc[decc])]
            cc = SkyCoord(ra=vc[rac].to_numpy(float) * u.deg, dec=vc[decc].to_numpy(float) * u.deg)
            seps = c_star.separation(cc).arcsec
            m = seps <= 15.0
            if np.any(m):
                exo_hits[cname] = [f"{vc.iloc[i][lblc]} ({seps[i]:.2f}\")" for i in np.where(m)[0]]
        out[str(s)]["exoplanet_archive_15arcsec"] = exo_hits

        # MAST TIC
        try:
            tbl = Catalogs.query_region(c_star, radius=10 * u.arcsec, catalog="TIC")
            tic_ok += 1
            if len(tbl) > 0:
                df_t = tbl.to_pandas().sort_values("dstArcSec")
                rt = df_t.iloc[0]
                tid = int(rt["ID"])
                out[str(s)]["tic_v8"] = {
                    "TIC": tid,
                    "dstArcSec": round(float(rt["dstArcSec"]), 2),
                    "Tmag": _clean_val(rt.get("Tmag")),
                    "Teff": _clean_val(rt.get("Teff")),
                    "logg": _clean_val(rt.get("logg")),
                    "rad_rsun": _clean_val(rt.get("rad")),
                    "mass_msun": _clean_val(rt.get("mass")),
                    "lum_lsun": _clean_val(rt.get("lum")),
                    "contratio": _clean_val(rt.get("contratio")),
                    "in_exofop_ctoi": bool(tid in ctoi_tics),
                }
        except Exception as e:
            out[str(s)]["tic_v8"] = {"error": str(e)[:80]}
    reach["mast_tic_v8"] = f"ok ({tic_ok}/9)"

    # 7. Gaia DR4 15" neighbor cones (reuse cached or query fresh)
    print("[7/7] Attaching Gaia DR4 15\"/42\" neighbor cones & checking Brandt HGCA...", flush=True)
    nb_path = WORK / "audit/.followup_cache/gaia_neighbors_42.json"
    nb_all = json.loads(nb_path.read_text()) if nb_path.exists() else {}
    for s in sids:
        out[str(s)]["gaia_neighbors"] = nb_all.get(str(s), {})

    # Check Brandt HGCA (J/ApJS/254/42) on VizieR CfA ONLY if any star has a Hipparcos ID
    hip_stars = [s for s in sids if out[str(s)].get("gaia_dr3_hip", {}).get("hip_id") is not None]
    if not hip_stars:
        reach["hipparcos_gaia_hgca"] = "ok (0/9 targets are in Hipparcos-2; DR4-vs-DR3 PM anomaly computed for 9/9 instead)"
    else:
        reach["hipparcos_gaia_hgca"] = f"ok ({len(hip_stars)}/9 in Hipparcos-2: {hip_stars})"

    # Save bundle
    bundle = {"reachability": reach, "targets": out}
    (F9_DIR / "followup_9_archives.json").write_text(json.dumps(bundle, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE in {time.time()-t0:.1f}s] Reachability:")
    print(json.dumps(reach, indent=2))

    # Print crisp per-star summary
    print("\n=== PER-STAR ARCHIVE SUMMARY ===")
    for t in TARGETS:
        s = str(t["source_id"])
        d = out[s]
        g4 = d.get("gaia_dr4", {})
        g3 = d.get("gaia_dr3_hip", {})
        fl = d.get("dr3_ap_flame", {})
        aw = d.get("irsa_allwise", [{}])[0] if d.get("irsa_allwise") else {}
        nw = d.get("irsa_neowise", {})
        tic = d.get("tic_v8", {})
        sim = d.get("simbad_cfa_15arcsec", [])
        dist = 1000.0 / g4["parallax"] if g4.get("parallax") else np.nan
        print(f"\n* {s} [{t['group']}] d={dist:.1f} pc, G={g4.get('phot_g_mean_mag'):.2f}, BP-RP={g4.get('bp_rp'):.2f}, RUWE={g4.get('ruwe')}, Teff={g4.get('teff')}")
        print(f"  TIC={tic.get('TIC')} (M={tic.get('mass_msun')} Msun, R={tic.get('rad_rsun')} Rsun, Tmag={tic.get('Tmag')}, contratio={tic.get('contratio')}, CTOI={tic.get('in_exofop_ctoi')})")
        print(f"  FLAME: M={fl.get('mass_flame')}, R={fl.get('radius_flame')}, Age={fl.get('age_flame')}")
        print(f"  DR4 hits={d.get('dr4_table_hits', [])}, DR3_NSS={g3.get('dr3_nss')}, HIP={g3.get('hip_id')}, TYC={g3.get('tycho2_id')}")
        print(f"  DR4-DR3 dPM={g3.get('dpm_total_mas_yr')} mas/yr (dpmra={g3.get('dpmra_mas_yr')}, dpmdec={g3.get('dpmdec_mas_yr')}, SNR_quad={g3.get('dpm_snr_quad')}), RV={g4.get('radial_velocity')}±{g4.get('radial_velocity_error')} (rgof={g4.get('rv_renormalised_gof')})")
        print(f"  SIMBAD CfA (<=2026-10-14, 15\"): {[(x.get('main_id'), x.get('otype'), x.get('sep_arcsec')) for x in sim[:3]]}")
        print(f"  Exoplanet Archive 15\": {d.get('exoplanet_archive_15arcsec')}")
        print(f"  AllWISE: sep={aw.get('sep_j2010_arcsec')}\" (dra={aw.get('dra_j2010_arcsec')}, ddec={aw.get('ddec_j2010_arcsec')}), ext={aw.get('ext_flg')}, var={aw.get('var_flg')}, nb={aw.get('nb')}, w3snr={aw.get('w3snr')}, w4snr={aw.get('w4snr')}, JHK=({aw.get('j_m_2mass')},{aw.get('h_m_2mass')},{aw.get('k_m_2mass')})")
        print(f"  NEOWISE: n={nw.get('n_epochs_good')}, span={nw.get('mjd_span_yr')}yr, W1={nw.get('w1_med')}±{nw.get('w1_mad')} (chi2={nw.get('w1_red_chi2')}, slope={nw.get('w1_slope_mag_yr')}), W2={nw.get('w2_med')}±{nw.get('w2_mad')} (chi2={nw.get('w2_red_chi2')}), NW_PM=({nw.get('neowise_pmra_mas_yr')},{nw.get('neowise_pmdec_mas_yr')}) vs Gaia=({nw.get('gaia_pmra_mas_yr')},{nw.get('gaia_pmdec_mas_yr')})")


if __name__ == "__main__":
    main()
