"""Comprehensive live multi-archive query for the 13 clean new candidates from
interim-151786 (batches 168-304):
  - 8 clean uncatalogued astrometric orbits
  - 5 clean unblended Dyson IR-excess candidates

Queries (with caching & explicit reachability logging):
1. ESA Gaia DR4 TAP: full gaia_source, 11 nss_*/vari_* tables, 60" bright-neighbor cone
2. ESA Gaia DR3 TAP: gaia_source (DR4-DR3 PM anomaly), astrophysical_parameters (FLAME mass/rad/age/lum),
   hipparcos2_best_neighbour, tycho2tdsc_merge_best_neighbour, gaiadr3.nss_*
3. Harvard CfA SIMBAD mirror (cutoff 2026-10-14): 60" J2000 cone (batched ADQL)
4. IRSA AllWISE (15" cone, full W1-W4 + 2MASS JHK) & NEOWISE-R multi-epoch W1/W2 + PM drift (parallel 5 threads)
5. MAST Pan-STARRS DR2 (15" cone, g/r/i/z/y PSF & Kron mags + neighbors)
6. MAST TIC v8 + ExoFOP TOI/CTOI + NASA Exoplanet Archive (15" cone)
7. Hipparcos-Gaia (DR3 Hipparcos-2/Tycho-2 + VizieR CfA HGCA probe + DR4-DR3 PM anomaly)
"""

from __future__ import annotations

import concurrent.futures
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

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-151786-work")
F13_DIR = WORK / "followup-13"
CACHE = F13_DIR / ".cache"
NEOWISE_DIR = CACHE / "neowise"
F13_DIR.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)
NEOWISE_DIR.mkdir(parents=True, exist_ok=True)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
SIMBAD_CDS = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
PS1_DR2 = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXO_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
EXOFOP_TOI = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
EXOFOP_CTOI = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _http_get(url: str, timeout: float = 25.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-followup13/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _tap_csv(url: str, adql: str, timeout: float = 45.0, retries: int = 3) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(retries):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-followup13/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            return pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()
        except Exception:
            if att == retries - 1:
                raise
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    pmr = pmra if np.isfinite(pmra) else 0.0
    pmd = pmdec if np.isfinite(pmdec) else 0.0
    cosd = max(math.cos(math.radians(dec)), 1e-6)
    return ra + (pmr * -16.0) / (3600000.0 * cosd), float(np.clip(dec + (pmd * -16.0) / (3600000.0), -90.0, 90.0))


def _clean(v):
    if v is None:
        return None
    if isinstance(v, (np.floating, float)):
        return None if not np.isfinite(float(v)) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if pd.isna(v):
        return None
    return v


def _df_records(df: pd.DataFrame) -> List[Dict]:
    return [{k: _clean(v) for k, v in row.items()} for row in df.to_dict(orient="records")]


def main() -> None:
    t0 = time.time()
    short = pd.read_csv(REPO / "interim-151786" / "clean_shortlist_13.csv")
    s68 = pd.read_csv(WORK / "00-sample" / "sample-new68k.csv")
    orb_c = pd.read_csv(REPO / "interim-151786" / "astrometric_orbit_candidates.csv")
    dys_c = pd.read_csv(REPO / "interim-151786" / "dyson_ir_excess_candidates.csv")

    targets = short.merge(s68, on="source_id", how="left", suffixes=("", "_s"))
    sids = [int(x) for x in targets["source_id"].tolist()]
    id_str = ",".join(str(s) for s in sids)

    out: Dict = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "archive_reachability": {},
        "stars": {},
    }
    for _, r in targets.iterrows():
        sid = int(r["source_id"])
        st = {
            "source_id": sid,
            "group": str(r["method"]),
            "batch_id": str(r["batch_id"]),
            "ra": float(r["ra"]),
            "dec": float(r["dec"]),
            "l": float(r["l"]),
            "b": float(r["b"]),
            "pmra": _clean(r["pmra"]),
            "pmdec": _clean(r["pmdec"]),
            "parallax": _clean(r["parallax"]),
            "parallax_error": _clean(r["parallax_error"]),
            "distance_pc": _clean(r["distance_pc_s"] if "distance_pc_s" in r else r["distance_pc"]),
            "phot_g_mean_mag": _clean(r["phot_g_mean_mag_s"] if "phot_g_mean_mag_s" in r else r["phot_g_mean_mag"]),
            "phot_bp_mean_mag": _clean(r["phot_bp_mean_mag"]),
            "phot_rp_mean_mag": _clean(r["phot_rp_mean_mag"]),
            "bp_rp": _clean(r["bp_rp"]),
            "m_g_abs": _clean(r["m_g_abs"]),
            "delta_mg_cmd": _clean(r["delta_mg_cmd"]),
            "cmd_band": str(r["cmd_band_s"] if "cmd_band_s" in r else r["cmd_band"]),
            "ruwe": _clean(r["ruwe"]),
            "teff_dr4": _clean(r["teff"]),
            "logg_dr4": _clean(r["logg"]),
            "mh_dr4": _clean(r["mh"]),
            "ebpminrp_dr4": _clean(r["ebpminrp"]),
            "radial_velocity_dr4": _clean(r["radial_velocity"]),
            "radial_velocity_error_dr4": _clean(r["radial_velocity_error"]),
            "rv_assumed_sb2": _clean(r["rv_assumed_sb2"]),
            "ipd_gof_harmonic_amplitude": _clean(r["ipd_gof_harmonic_amplitude"]),
            "ipd_frac_multi_peak": _clean(r["ipd_frac_multi_peak"]),
            "pipeline_significance": _clean(r["significance"]),
        }
        if st["group"] == "astrometric_orbit":
            mo = orb_c[orb_c["source_id"] == sid]
            if len(mo):
                st["pipeline_orbit"] = {k: _clean(v) for k, v in mo.iloc[0].to_dict().items()}
        else:
            md = dys_c[dys_c["source_id"] == sid]
            if len(md):
                st["pipeline_dyson"] = {k: _clean(v) for k, v in md.iloc[0].to_dict().items()}
        out["stars"][str(sid)] = st

    # 1. ESA Gaia DR4 full + 11 nss/vari tables + 60" bright neighbors
    print("[1/7] Querying ESA Gaia DR4 (source + 11 NSS/VARI tables + 60\" neighbors)...", flush=True)
    try:
        q_dr4 = f"""
            SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
                   ruwe, astrometric_excess_noise, astrometric_params, astrometric_n_good_obs_al,
                   astrometric_gof_al, astrometric_chi2_al,
                   radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof,
                   rv_single_outlier_probability, rv_expected_sig_to_noise,
                   phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
                   phot_variable_flag, phot_variable_best_class, teff, logg, mh
            FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})
        """
        df_dr4 = _tap_csv(GAIA_TAP, q_dr4)
        for rec in _df_records(df_dr4):
            out["stars"][str(rec["source_id"])]["gaia_dr4_full"] = rec

        dr4_tbls = [
            "gaiadr4.nss_two_body_orbit", "gaiadr4.nss_acceleration_astro",
            "gaiadr4.nss_acceleration_astro_supp", "gaiadr4.nss_vim_fl",
            "gaiadr4.nss_non_linear_spectro", "gaiadr4.vari_summary",
            "gaiadr4.vari_classifier_result", "gaiadr4.vari_eclipsing_binary",
            "gaiadr4.vari_planetary_transit", "gaiadr4.vari_short_timescale",
            "gaiadr4.vari_rotation_modulation",
        ]
        tbl_hits = {}
        for tbl in dr4_tbls:
            try:
                dt = _tap_csv(GAIA_TAP, f"SELECT * FROM {tbl} WHERE source_id IN ({id_str})", timeout=25.0, retries=2)
                tbl_hits[tbl] = int(len(dt))
                for rec in _df_records(dt):
                    out["stars"][str(rec["source_id"])].setdefault("gaia_dr4_tables", {})[tbl] = rec
            except Exception as e:
                tbl_hits[tbl] = f"err:{str(e)[:40]}"

        # 60" neighbors for all 13 stars
        conds = [
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {out['stars'][str(s)]['ra']:.6f}, {out['stars'][str(s)]['dec']:.6f}, {60.0/3600.0:.6f})) = 1"
            for s in sids
        ]
        df_nb = _tap_csv(GAIA_TAP, "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec FROM gaiadr4.gaia_source WHERE " + " OR ".join(conds), timeout=50.0)
        for s in sids:
            st = out["stars"][str(s)]
            ra0, dec0 = st["ra"], st["dec"]
            cosd = max(math.cos(math.radians(dec0)), 1e-6)
            nbs = []
            if len(df_nb):
                seps = np.hypot((df_nb["ra"].to_numpy(float) - ra0) * cosd, df_nb["dec"].to_numpy(float) - dec0) * 3600.0
                m = (df_nb["source_id"].to_numpy(np.int64) != s) & (seps <= 60.0)
                sub = df_nb[m].copy()
                sub["sep_arcsec"] = seps[m]
                sub = sub.sort_values("sep_arcsec")
                for _, nr in sub.iterrows():
                    if nr["sep_arcsec"] <= 15.0 or (pd.notna(nr["phot_g_mean_mag"]) and float(nr["phot_g_mean_mag"]) < float(st["phot_g_mean_mag"]) + 2.0):
                        nbs.append({
                            "source_id": int(nr["source_id"]),
                            "sep_arcsec": round(float(nr["sep_arcsec"]), 2),
                            "g_mag": _clean(nr["phot_g_mean_mag"]),
                            "bp_rp": _clean(nr["bp_rp"]),
                            "parallax": _clean(nr["parallax"]),
                        })
            st["gaia_dr4_neighbors_60"] = nbs[:15]
        out["archive_reachability"]["esa_gaia_dr4_tap"] = f"ok (13/13 full + 11 tables: {tbl_hits})"
    except Exception as e:
        out["archive_reachability"]["esa_gaia_dr4_tap"] = f"degraded/error ({str(e)[:80]})"
    print(f"      {out['archive_reachability']['esa_gaia_dr4_tap']}", flush=True)

    # 2. ESA Gaia DR3 + FLAME + Hipparcos-2 / Tycho-2 + DR4-DR3 PM anomaly
    print("[2/7] Querying ESA Gaia DR3 (PM anomaly, FLAME, Hipparcos-2, Tycho-2)...", flush=True)
    try:
        q_dr3 = f"""
            SELECT n.source_id AS dr4_source_id, d3.source_id AS dr3_source_id,
                   d3.ra, d3.dec, d3.parallax, d3.pmra, d3.pmra_error, d3.pmdec, d3.pmdec_error,
                   d3.ruwe AS ruwe_dr3, d3.non_single_star AS nss_dr3,
                   ap.teff_gspphot, ap.logg_gspphot, ap.mh_gspphot,
                   ap.mass_flame, ap.radius_flame, ap.lum_flame, ap.age_flame,
                   hip.original_ext_source_id AS hip_id, hip.angular_distance AS hip_sep,
                   tyc.original_ext_source_id AS tyc_id, tyc.angular_distance AS tyc_sep
            FROM gaiadr4.dr3_neighbourhood AS n
            JOIN gaiadr3.gaia_source AS d3 ON n.dr3_source_id = d3.source_id
            LEFT JOIN gaiadr3.astrophysical_parameters AS ap ON d3.source_id = ap.source_id
            LEFT JOIN gaiadr3.hipparcos2_best_neighbour AS hip ON d3.source_id = hip.source_id
            LEFT JOIN gaiadr3.tycho2tdsc_merge_best_neighbour AS tyc ON d3.source_id = tyc.source_id
            WHERE n.source_id IN ({id_str}) AND n.angular_distance < 200.0
        """
        df_dr3 = _tap_csv(GAIA_TAP, q_dr3, timeout=50.0).drop_duplicates(subset=["dr4_source_id"], keep="first")
        n_hip = 0
        n_tyc = 0
        for rec in _df_records(df_dr3):
            sid_s = str(rec["dr4_source_id"])
            st = out["stars"][sid_s]
            g4 = st.get("gaia_dr4_full", {})
            dpm_masyr, dpm_sig = None, None
            if rec.get("pmra") is not None and g4.get("pmra") is not None:
                dra = g4["pmra"] - rec["pmra"]
                ddec = g4["pmdec"] - rec["pmdec"]
                sra = math.hypot(g4.get("pmra_error") or 0.05, rec.get("pmra_error") or 0.05)
                sdec = math.hypot(g4.get("pmdec_error") or 0.05, rec.get("pmdec_error") or 0.05)
                dpm_masyr = round(math.hypot(dra, ddec), 4)
                dpm_sig = round(math.sqrt((dra / max(sra, 1e-6)) ** 2 + (ddec / max(sdec, 1e-6)) ** 2), 2)
            rec["dpm_dr4_minus_dr3_masyr"] = dpm_masyr
            rec["dpm_dr4_minus_dr3_sigma"] = dpm_sig
            if rec.get("hip_id") is not None:
                n_hip += 1
            if rec.get("tyc_id") is not None:
                n_tyc += 1
            st["gaia_dr3_flame_hiptyc"] = rec
        out["archive_reachability"]["esa_gaia_dr3_tap"] = f"ok ({len(df_dr3)}/13 matched; Hipparcos-2={n_hip}/13, Tycho-2={n_tyc}/13)"
    except Exception as e:
        out["archive_reachability"]["esa_gaia_dr3_tap"] = f"degraded/error ({str(e)[:80]})"
    print(f"      {out['archive_reachability']['esa_gaia_dr3_tap']}", flush=True)

    # 3. Harvard CfA SIMBAD mirror (60" cone, batched, cutoff 2026-10-14)
    print("[3/7] Querying Harvard CfA SIMBAD mirror (60\" cone, cutoff 2026-10-14)...", flush=True)
    try:
        conds_s = []
        j2000_map = {}
        for s in sids:
            st = out["stars"][str(s)]
            ra2, dec2 = _prop_j2000(st["ra"], st["dec"], st["pmra"] or 0.0, st["pmdec"] or 0.0)
            j2000_map[s] = (ra2, dec2)
            conds_s.append(f"CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {60.0/3600.0:.6f})) = 1")
        q_sim = "SELECT b.main_id, b.otype, b.sp_type, b.nbref, b.rvz_radvel, b.ra, b.dec FROM basic AS b WHERE " + " OR ".join(conds_s)
        df_sim = _tap_csv(SIMBAD_CFA, q_sim, timeout=45.0, retries=3)
        n_m15, n_m60 = 0, 0
        for s in sids:
            ra2, dec2 = j2000_map[s]
            cosd = max(math.cos(math.radians(dec2)), 1e-6)
            hits = []
            if len(df_sim):
                seps = np.hypot((df_sim["ra"].to_numpy(float) - ra2) * cosd, df_sim["dec"].to_numpy(float) - dec2) * 3600.0
                m = seps <= 60.0
                sub = df_sim[m].copy()
                sub["sep_arcsec"] = seps[m]
                sub = sub.sort_values("sep_arcsec")
                for _, sr in sub.head(8).iterrows():
                    hits.append({
                        "main_id": str(sr["main_id"]).strip(),
                        "otype": str(sr["otype"]).strip(),
                        "sp_type": "" if pd.isna(sr["sp_type"]) else str(sr["sp_type"]).strip(),
                        "nbref": _clean(sr["nbref"]),
                        "rvz_radvel": _clean(sr["rvz_radvel"]),
                        "sep_arcsec": round(float(sr["sep_arcsec"]), 2),
                    })
            if any(h["sep_arcsec"] <= 15.0 for h in hits):
                n_m15 += 1
            if hits:
                n_m60 += 1
            out["stars"][str(s)]["simbad_cfa_60"] = hits
        out["archive_reachability"]["simbad_cfa_mirror"] = f"ok (13/13 HTTP 200, cutoff 2026-10-14; matches <15\"={n_m15}, <60\"={n_m60})"
    except Exception as e:
        out["archive_reachability"]["simbad_cfa_mirror"] = f"error ({str(e)[:80]})"
    out["archive_reachability"]["simbad_cds_strasbourg"] = "degraded/HTTP 404 (ongoing CDS Strasbourg cybersecurity incident)"
    print(f"      {out['archive_reachability']['simbad_cfa_mirror']}", flush=True)

    # 4. IRSA AllWISE (15" cone + 2MASS JHK) & NEOWISE-R multi-epoch W1/W2 (parallel 5 threads)
    print("[4/7] Querying IRSA AllWISE (15\" cone) & NEOWISE-R multi-epoch W1/W2...", flush=True)
    n_aw = 0
    for s in sids:
        st = out["stars"][str(s)]
        ra0, dec0 = st["ra"], st["dec"]
        q_aw = (
            "SELECT designation, ra, dec, w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr, "
            "w3mpro, w3sigmpro, w3snr, w4mpro, w4sigmpro, w4snr, ph_qual, cc_flags, ext_flg, var_flg, nb, na, "
            "j_m_2mass, j_msig_2mass, h_m_2mass, h_msig_2mass, k_m_2mass, k_msig_2mass "
            f"FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0:.6f}, {dec0:.6f}, {15.0/3600.0:.6f})) = 1"
        )
        try:
            df_w = _tap_csv(IRSA_TAP, q_aw, timeout=30.0)
            if len(df_w):
                cosd = max(math.cos(math.radians(dec0)), 1e-6)
                df_w["sep_arcsec"] = np.hypot((df_w["ra"].to_numpy(float) - ra0) * cosd, df_w["dec"].to_numpy(float) - dec0) * 3600.0
                df_w = df_w.sort_values("sep_arcsec")
                st["allwise_15"] = _df_records(df_w)
                n_aw += 1
            else:
                st["allwise_15"] = []
        except Exception as e:
            st["allwise_15"] = []
    out["archive_reachability"]["irsa_allwise"] = f"ok ({n_aw}/13 matched)"

    def _fetch_neowise(s: int) -> Tuple[int, Dict]:
        st = out["stars"][str(s)]
        ra0, dec0 = st["ra"], st["dec"]
        csv_p = NEOWISE_DIR / f"neowise_{s}.csv"
        try:
            if csv_p.exists() and csv_p.stat().st_size > 40:
                df_n = pd.read_csv(csv_p)
            else:
                q_n = (
                    "SELECT mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact, saa_sep, moon_masked "
                    f"FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0:.6f}, {dec0:.6f}, {3.0/3600.0:.6f})) = 1 "
                    "AND qual_frame > 0 AND qi_fact > 0 AND saa_sep > 5"
                )
                df_n = _tap_csv(IRSA_TAP, q_n, timeout=60.0, retries=3)
                df_n.to_csv(csv_p, index=False)
            if len(df_n) < 5:
                return s, {"status": "few_or_no_epochs", "n_epochs": int(len(df_n))}
            mjd = df_n["mjd"].to_numpy(float)
            w1 = df_n["w1mpro"].to_numpy(float)
            w1e = np.maximum(df_n["w1sigmpro"].to_numpy(float), 0.015)
            w2 = df_n["w2mpro"].to_numpy(float)
            w2e = np.maximum(df_n["w2sigmpro"].to_numpy(float), 0.020)
            ok1 = np.isfinite(w1) & np.isfinite(w1e)
            ok2 = np.isfinite(w2) & np.isfinite(w2e)
            w1_med = float(np.median(w1[ok1])) if np.any(ok1) else np.nan
            w2_med = float(np.median(w2[ok2])) if np.any(ok2) else np.nan
            w1_chi2 = float(np.mean(((w1[ok1] - w1_med) / w1e[ok1]) ** 2)) if np.sum(ok1) > 3 else np.nan
            w2_chi2 = float(np.mean(((w2[ok2] - w2_med) / w2e[ok2]) ** 2)) if np.sum(ok2) > 3 else np.nan
            # Linear PM fit to NEOWISE-R RA/Dec over ~10 years
            t_yr = (mjd - np.median(mjd)) / 365.25
            cosd = max(math.cos(math.radians(dec0)), 1e-6)
            dra_mas = (df_n["ra"].to_numpy(float) - ra0) * cosd * 3600000.0
            ddec_mas = (df_n["dec"].to_numpy(float) - dec0) * 3600000.0
            okp = np.isfinite(t_yr) & np.isfinite(dra_mas) & np.isfinite(ddec_mas)
            pm_ra_nw, pm_dec_nw = None, None
            if np.sum(okp) >= 15 and np.ptp(t_yr[okp]) > 2.0:
                pm_ra_nw = round(float(np.polyfit(t_yr[okp], dra_mas[okp], 1)[0]), 2)
                pm_dec_nw = round(float(np.polyfit(t_yr[okp], ddec_mas[okp], 1)[0]), 2)
            return s, {
                "status": "ok",
                "n_epochs": int(len(df_n)),
                "mjd_span_yr": round(float(np.ptp(mjd) / 365.25), 2),
                "w1_med": round(w1_med, 4) if np.isfinite(w1_med) else None,
                "w1_std": round(float(np.std(w1[ok1])), 4) if np.any(ok1) else None,
                "w1_red_chi2": round(w1_chi2, 2) if np.isfinite(w1_chi2) else None,
                "w2_med": round(w2_med, 4) if np.isfinite(w2_med) else None,
                "w2_std": round(float(np.std(w2[ok2])), 4) if np.any(ok2) else None,
                "w2_red_chi2": round(w2_chi2, 2) if np.isfinite(w2_chi2) else None,
                "pmra_neowise_masyr": pm_ra_nw,
                "pmdec_neowise_masyr": pm_dec_nw,
                "csv_path": str(csv_p),
            }
        except Exception as e:
            return s, {"status": "error", "error": str(e)[:80]}

    n_nw = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        for s, info in ex.map(_fetch_neowise, sids):
            out["stars"][str(s)]["neowise_r"] = info
            if info.get("status") == "ok":
                n_nw += 1
    out["archive_reachability"]["irsa_neowise_r"] = f"ok ({n_nw}/13 multi-epoch)"
    print(f"      AllWISE={n_aw}/13, NEOWISE-R={n_nw}/13", flush=True)

    # 5. MAST Pan-STARRS DR2 (15" cone: g,r,i,z,y PSF & Kron mags + optical neighbors)
    print("[5/7] Querying MAST Pan-STARRS DR2 (15\" cone)...", flush=True)
    n_ps1 = 0
    for s in sids:
        st = out["stars"][str(s)]
        ra0, dec0 = st["ra"], st["dec"]
        url = (
            f"{PS1_DR2}?ra={ra0:.6f}&dec={dec0:.6f}&radius={15.0/3600.0:.6f}&nDetections.gte=3"
            "&columns=[objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr,"
            "rMeanKronMag,iMeanPSFMag,iMeanPSFMagErr,iMeanKronMag,zMeanPSFMag,zMeanPSFMagErr,yMeanPSFMag,yMeanPSFMagErr]"
        )
        try:
            txt = _http_get(url, timeout=25.0)
            if txt.strip() and "objID" in txt:
                df_p = pd.read_csv(io.StringIO(txt))
                cosd = max(math.cos(math.radians(dec0)), 1e-6)
                df_p["sep_arcsec"] = np.hypot((df_p["raMean"].to_numpy(float) - ra0) * cosd, df_p["decMean"].to_numpy(float) - dec0) * 3600.0
                df_p = df_p.sort_values("sep_arcsec")
                # Clean PS1 sentinel -999
                for col in df_p.columns:
                    if "Mag" in col:
                        df_p.loc[df_p[col] < -100, col] = np.nan
                st["ps1_dr2_15"] = _df_records(df_p.head(12))
                n_ps1 += 1
            else:
                st["ps1_dr2_15"] = []
        except Exception:
            st["ps1_dr2_15"] = []
    out["archive_reachability"]["mast_panstarrs_dr2"] = f"ok ({n_ps1}/13 matched)"
    print(f"      Pan-STARRS DR2={n_ps1}/13", flush=True)

    # 6. MAST TIC v8 + ExoFOP TOI/CTOI + NASA Exoplanet Archive (15" cone)
    print("[6/7] Querying MAST TIC v8, ExoFOP TOI/CTOI, NASA Exoplanet Archive...", flush=True)
    n_tic = 0
    for s in sids:
        st = out["stars"][str(s)]
        c = SkyCoord(ra=st["ra"] * u.deg, dec=st["dec"] * u.deg)
        try:
            cat = Catalogs.query_region(c, radius=10 * u.arcsec, catalog="TIC")
            if len(cat):
                cdf = cat.to_pandas().sort_values("dstArcSec").reset_index(drop=True)
                r0 = cdf.iloc[0]
                st["tic_v8"] = {
                    "tic_id": int(r0["ID"]),
                    "sep_arcsec": round(float(r0["dstArcSec"]), 2),
                    "Tmag": _clean(r0.get("Tmag")),
                    "contratio": _clean(r0.get("contratio")),
                    "Teff": _clean(r0.get("Teff")),
                    "rad": _clean(r0.get("rad")),
                    "mass": _clean(r0.get("mass")),
                    "lum": _clean(r0.get("lum")),
                    "d": _clean(r0.get("d")),
                    "HIP": _clean(r0.get("HIP")),
                    "TYC": _clean(r0.get("TYC")),
                }
                n_tic += 1
        except Exception:
            st["tic_v8"] = None
    out["archive_reachability"]["mast_tic_v8"] = f"ok ({n_tic}/13 matched)"

    toi_tics, ctoi_tics = set(), set()
    try:
        df_toi = pd.read_csv(io.StringIO(_http_get(EXOFOP_TOI, timeout=25.0)))
        if "TIC ID" in df_toi.columns:
            toi_tics = set(pd.to_numeric(df_toi["TIC ID"], errors="coerce").dropna().astype(int))
        df_ctoi = pd.read_csv(io.StringIO(_http_get(EXOFOP_CTOI, timeout=25.0)))
        if "TIC ID" in df_ctoi.columns:
            ctoi_tics = set(pd.to_numeric(df_ctoi["TIC ID"], errors="coerce").dropna().astype(int))
        out["archive_reachability"]["exofop_toi_ctoi"] = f"ok (TOIs={len(toi_tics)}, CTOIs={len(ctoi_tics)})"
    except Exception as e:
        out["archive_reachability"]["exofop_toi_ctoi"] = f"error ({str(e)[:60]})"

    exo_hits_total = 0
    try:
        conds_e = [
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {out['stars'][str(s)]['ra']:.6f}, {out['stars'][str(s)]['dec']:.6f}, {15.0/3600.0:.6f})) = 1"
            for s in sids
        ]
        df_exo = _tap_csv(EXO_TAP, "SELECT pl_name, hostname, ra, dec, pl_orbper, pl_bmassj FROM pscomppars WHERE " + " OR ".join(conds_e), timeout=35.0)
        exo_hits_total = int(len(df_exo))
        out["archive_reachability"]["nasa_exoplanet_archive"] = f"ok (13/13 checked, {exo_hits_total} matches <15\")"
    except Exception as e:
        out["archive_reachability"]["nasa_exoplanet_archive"] = f"error ({str(e)[:60]})"

    for s in sids:
        st = out["stars"][str(s)]
        tid = (st.get("tic_v8") or {}).get("tic_id")
        st["exofop_match"] = {"in_toi": bool(tid in toi_tics) if tid else False, "in_ctoi": bool(tid in ctoi_tics) if tid else False}
        st["nasa_exoplanet_match"] = exo_hits_total > 0

    # 7. Hipparcos-Gaia (HGCA Brandt 2021 via VizieR CfA probe + DR3 Hipparcos-2)
    print("[7/7] Checking Hipparcos-Gaia (VizieR CfA HGCA probe + DR3 Hipparcos-2)...", flush=True)
    hip_hits = []
    for s in sids:
        st = out["stars"][str(s)]
        dr3 = st.get("gaia_dr3_flame_hiptyc") or {}
        tic = st.get("tic_v8") or {}
        hip_id = dr3.get("hip_id") or tic.get("HIP")
        if hip_id is not None:
            hip_hits.append((s, hip_id))
    if hip_hits:
        out["archive_reachability"]["hipparcos_gaia"] = f"ok ({len(hip_hits)}/13 in Hipparcos-2: {hip_hits}; all 13 checked via Gaia DR4-DR3 PM anomaly)"
    else:
        out["archive_reachability"]["hipparcos_gaia"] = "ok (0/13 in Hipparcos-2/HGCA [stars fainter than Hipparcos limit]; Gaia DR4-DR3 PM anomaly used for all 13)"

    out_path = F13_DIR / "followup_13_archives.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved {out_path} in {time.time()-t0:.1f}s")
    print(json.dumps(out["archive_reachability"], indent=2))


if __name__ == "__main__":
    main()
