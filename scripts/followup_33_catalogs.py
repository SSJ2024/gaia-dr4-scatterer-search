"""Fast threaded live catalog, neighbor-cone, and TESS-sector query for the 33 clean unexplained stars.

Queries (with per-stage caching and ThreadPoolExecutor):
1. ESA Gaia DR4 TAP: full gaia_source diagnostics, vari_planetary_transit + all vari_*/nss_*
   tables, and 15-arcsec Gaia DR4 neighbor cone search around every star.
2. SIMBAD (official CfA Harvard mirror simbad.harvard.edu, plus status log for CDS primary):
   6-arcsec J2000 cone search returning main_id, otype, sp_type, nbref.
3. VizieR (official CfA Harvard mirror vizier.cfa.harvard.edu, plus status log for CDS TAP):
   - AAVSO VSX (B/vsx/vsx, 5")
   - ASAS-SN Variable Stars (II/366/catv2021, 5")
   - ZTF Catalog of Periodic Variable Stars (J/ApJS/249/18/table2, 5")
   - OGLE Eclipsing Binaries (J/AcA/66/405/ecl, 5", noting Dec > 0 deg northern footprint)
   - TIC v8.2 (IV/39/tic82, 5")
   - Pan-STARRS DR1 (II/349/ps1, 15" Dyson / 6" others)
   - AllWISE full catalog (II/328/allwise, 15" Dyson / 6" others)
4. MAST TESScut sector API: exact TESS sectors covering each star.
"""

from __future__ import annotations

import concurrent.futures
import io
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

WORK_DIR = Path("/home/antigravity/interim-33500-work/followup-33")
CACHE_DIR = WORK_DIR / ".cache"
WORK_DIR.mkdir(parents=True, exist_ok=True)
CACHE_DIR.mkdir(parents=True, exist_ok=True)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CDS = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
VIZIER_CDS = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TESSCUT_URL = "https://mast.stsci.edu/tesscut/api/v0.1/sector"


def _http_get(url: str, timeout: float = 20.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-followup33/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _http_post(url: str, data: Dict[str, str], timeout: float = 30.0) -> str:
    enc = urllib.parse.urlencode(data).encode("utf-8")
    req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-followup33/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    dt = -16.0
    pmr = pmra if np.isfinite(pmra) else 0.0
    pmd = pmdec if np.isfinite(pmdec) else 0.0
    cosd = max(np.cos(np.deg2rad(dec)), 1e-6)
    return ra + (pmr * dt) / (3600000.0 * cosd), float(np.clip(dec + (pmd * dt) / 3600000.0, -90.0, 90.0))


def _parse_vizier_tsv(txt: str) -> pd.DataFrame:
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [h.strip() for h in lines[0].split("\t")]
    data_lines = []
    for ln in lines[3:]:
        if set(ln.replace("\t", "").strip()) <= {"-", " "}:
            continue
        data_lines.append(ln)
    if not data_lines:
        return pd.DataFrame(columns=header)
    tsv_body = "\n".join(["\t".join(header)] + data_lines)
    return pd.read_csv(io.StringIO(tsv_body), sep="\t")


def _query_vizier_cone(source_cat: str, ra: float, dec: float, rad_arcsec: float) -> pd.DataFrame:
    params = {
        "-source": source_cat,
        "-c": f"{ra:.6f} {dec:+.6f}",
        "-c.rs": f"{rad_arcsec:.1f}",
        "-out.add": "_r",
        "-out.max": "30",
        "-sort": "_r",
    }
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)
    txt = _http_get(url, timeout=20.0)
    return _parse_vizier_tsv(txt)


def main() -> None:
    t_all = time.time()
    u = pd.read_csv("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search/interim-33500/unexplained_forensic_241.csv")
    c33 = u[u["diagnostic_category"] == "genuinely_unexplained_clean"].copy().reset_index(drop=True)
    rows_list = [row for _, row in c33.iterrows()]
    sids = [int(r["source_id"]) for r in rows_list]
    ids_str = ",".join(str(s) for s in sids)
    print(f"[Catalogs] Querying live catalogs for {len(c33)} clean unexplained stars...", flush=True)

    db_reachability: Dict[str, str] = {}

    # 0. Primary CDS endpoints probe (to log explicitly)
    for name, url, q in [
        ("simbad_cds_primary", SIMBAD_CDS, "SELECT TOP 1 main_id FROM basic"),
        ("vizier_cds_tap_primary", VIZIER_CDS, 'SELECT TOP 1 Name FROM "B/vsx/vsx"'),
    ]:
        try:
            _http_post(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=6.0)
            db_reachability[name] = "ok"
        except Exception as e:
            db_reachability[name] = f"unreachable ({type(e).__name__}: {str(e)[:80]})"

    # 1. ESA Gaia DR4 TAP extra columns + vari/nss tables
    print("[1/5] ESA Gaia DR4 TAP extra columns & vari/nss tables...", flush=True)
    extra_csv = WORK_DIR / "gaia_dr4_extra_33.csv"
    if extra_csv.exists() and extra_csv.stat().st_size > 200:
        df_gaia_extra = pd.read_csv(extra_csv)
    else:
        q_extra = f"""
            SELECT source_id,
                   radial_velocity, radial_velocity_error, rv_nb_transits,
                   rv_renormalised_gof, rv_single_outlier_probability, rv_assumed_sb2,
                   astrometric_excess_noise, astrometric_gof_al, astrometric_chi2_al,
                   astrometric_n_good_obs_al, astrometric_sigma5d_max,
                   ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase,
                   ipd_frac_multi_peak, ipd_frac_odd_win, ipd_frac_high_gof,
                   classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar,
                   ag, ebpminrp, teff, logg, mh
            FROM gaiadr4.gaia_source
            WHERE source_id IN ({ids_str})
        """
        df_gaia_extra = pd.read_csv(io.StringIO(_http_post(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_extra}, timeout=45.0)))
        df_gaia_extra.to_csv(extra_csv, index=False)
    db_reachability["gaia_dr4_source_extra"] = f"ok ({len(df_gaia_extra)}/33 rows)"

    gaia_tables = [
        ("gaia_vari_planetary_transit", f"SELECT * FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({ids_str})"),
        ("gaia_vari_eclipsing_binary", f"SELECT source_id, frequency, global_ranking FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids_str})"),
        ("gaia_vari_classifier_result", f"SELECT source_id, classifier_best_class_name FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids_str})"),
        ("gaia_vari_rotation_modulation", f"SELECT source_id, best_rotation_period FROM gaiadr4.vari_rotation_modulation WHERE source_id IN ({ids_str})"),
        ("gaia_vari_microlensing", f"SELECT source_id FROM gaiadr4.vari_microlensing WHERE source_id IN ({ids_str})"),
        ("gaia_vari_yso", f"SELECT source_id FROM gaiadr4.vari_yso WHERE source_id IN ({ids_str})"),
        ("gaia_nss_two_body_orbit", f"SELECT source_id, solution_type, period FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids_str})"),
        ("gaia_nss_non_linear_spectro", f"SELECT source_id, solution_type FROM gaiadr4.nss_non_linear_spectro WHERE source_id IN ({ids_str})"),
        ("gaia_nss_vim_fl", f"SELECT source_id, solution_type FROM gaiadr4.nss_vim_fl WHERE source_id IN ({ids_str})"),
    ]
    gaia_table_hits: Dict[int, List[str]] = {}
    gt_cache = CACHE_DIR / "gaia_tables.json"
    if gt_cache.exists():
        gt_d = json.loads(gt_cache.read_text())
        db_reachability.update(gt_d["reach"])
        gaia_table_hits = {int(k): v for k, v in gt_d["hits"].items()}
    else:
        gt_reach = {}
        for tname, tq in gaia_tables:
            for attempt in range(3):
                try:
                    txt = _http_post(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": tq}, timeout=30.0)
                    df_t = pd.read_csv(io.StringIO(txt))
                    gt_reach[tname] = f"ok ({len(df_t)} hits)"
                    for _, row in df_t.iterrows():
                        gaia_table_hits.setdefault(int(row["source_id"]), []).append(f"{tname}:{row.to_dict()}")
                    break
                except Exception as e:
                    if attempt == 2:
                        gt_reach[tname] = f"failed ({type(e).__name__}: {str(e)[:60]})"
                    time.sleep(2.0)
            time.sleep(0.4)
        db_reachability.update(gt_reach)
        gt_cache.write_text(json.dumps({"reach": gt_reach, "hits": {str(k): v for k, v in gaia_table_hits.items()}}, indent=2))
    print(f"  Gaia DR4 tables done ({time.time()-t_all:.1f}s)", flush=True)

    # 2. Gaia DR4 15-arcsec neighbor cones (4 threads)
    print("[2/5] ESA Gaia DR4 15-arcsec neighbor cone search (33 stars, threaded)...", flush=True)
    nb_cache = CACHE_DIR / "gaia_neighbors.json"
    if nb_cache.exists():
        gaia_neighbors = json.loads(nb_cache.read_text())
    else:
        def _q_nb(row):
            sid = int(row["source_id"])
            ra, dec = float(row["ra"]), float(row["dec"])
            q_nb = f"""
                SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax,
                       classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar,
                       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600.0 AS sep_arcsec
                FROM gaiadr4.gaia_source
                WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {15.0/3600.0:.7f}))
            """
            for attempt in range(3):
                try:
                    txt = _http_post(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_nb}, timeout=30.0)
                    df_nb = pd.read_csv(io.StringIO(txt))
                    df_nb = df_nb[df_nb["source_id"].astype(np.int64) != sid].sort_values("sep_arcsec")
                    return str(sid), [
                        {
                            "neighbor_source_id": int(r["source_id"]),
                            "sep_arcsec": round(float(r["sep_arcsec"]), 2),
                            "g_mag": None if pd.isna(r["phot_g_mean_mag"]) else round(float(r["phot_g_mean_mag"]), 2),
                            "bp_rp": None if pd.isna(r["bp_rp"]) else round(float(r["bp_rp"]), 2),
                            "p_gal": None if pd.isna(r["classprob_dsc_combmod_galaxy"]) else round(float(r["classprob_dsc_combmod_galaxy"]), 3),
                            "p_qso": None if pd.isna(r["classprob_dsc_combmod_quasar"]) else round(float(r["classprob_dsc_combmod_quasar"]), 3),
                        }
                        for _, r in df_nb.iterrows()
                    ]
                except Exception as e:
                    if attempt == 2:
                        return str(sid), [{"error": str(e)[:80]}]
                    time.sleep(2.0)
            return str(sid), []

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            gaia_neighbors = dict(ex.map(_q_nb, rows_list))
        nb_cache.write_text(json.dumps(gaia_neighbors, indent=2))
    nb_ok = sum(1 for v in gaia_neighbors.values() if not (v and isinstance(v[0], dict) and "error" in v[0]))
    db_reachability["gaia_dr4_15arcsec_neighbors"] = f"ok ({nb_ok}/33 stars)"
    print(f"  Gaia DR4 neighbor cones: {nb_ok}/33 ok ({time.time()-t_all:.1f}s)", flush=True)

    # 3. SIMBAD CfA mirror (4 threads with retries)
    print("[3/5] SIMBAD CfA (simbad.harvard.edu, 6-arcsec J2000 cone, threaded)...", flush=True)
    sim_cache = CACHE_DIR / "simbad_cfa.json"
    if sim_cache.exists():
        simbad_results = json.loads(sim_cache.read_text())
    else:
        def _q_sim(row):
            sid = int(row["source_id"])
            ra2000, dec2000 = _prop_j2000(float(row["ra"]), float(row["dec"]), float(row["pmra"]), float(row["pmdec"]))
            q_sim = f"""
                SELECT b.main_id, b.otype, b.sp_type, b.nbref, b.rvz_radvel,
                       DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2000:.6f}, {dec2000:.6f})) * 3600.0 AS sep_arcsec
                FROM basic AS b
                WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2000:.6f}, {dec2000:.6f}, {6.0/3600.0:.6f})) = 1
                ORDER BY sep_arcsec ASC
            """
            for attempt in range(3):
                try:
                    txt = _http_post(SIMBAD_CFA, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_sim}, timeout=20.0)
                    df_s = pd.read_csv(io.StringIO(txt))
                    if len(df_s) > 0:
                        r0 = df_s.iloc[0]
                        return str(sid), {
                            "status": "matched",
                            "main_id": str(r0["main_id"]),
                            "otype": str(r0["otype"]),
                            "sp_type": "" if pd.isna(r0["sp_type"]) else str(r0["sp_type"]),
                            "nbref": 0 if pd.isna(r0["nbref"]) else int(r0["nbref"]),
                            "sep_arcsec": round(float(r0["sep_arcsec"]), 2),
                            "n_matches": int(len(df_s)),
                        }
                    return str(sid), {"status": "no_match"}
                except Exception as e:
                    if attempt == 2:
                        return str(sid), {"status": f"error:{type(e).__name__}:{str(e)[:60]}"}
                    time.sleep(1.5)
            return str(sid), {"status": "error"}

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            simbad_results = dict(ex.map(_q_sim, rows_list))
        sim_cache.write_text(json.dumps(simbad_results, indent=2))
    sim_ok = sum(1 for v in simbad_results.values() if v.get("status") in ("matched", "no_match"))
    sim_hits = sum(1 for v in simbad_results.values() if v.get("status") == "matched")
    db_reachability["simbad_cfa_mirror"] = f"ok ({sim_ok}/33 queried, {sim_hits} matched)"
    print(f"  SIMBAD CfA: {db_reachability['simbad_cfa_mirror']} ({time.time()-t_all:.1f}s)", flush=True)

    # 4. VizieR CfA mirror (6 threads per catalog, cached per catalog!)
    print("[4/5] VizieR CfA (VSX, ASAS-SN, ZTF, OGLE, TIC, Pan-STARRS, AllWISE; threaded)...", flush=True)
    viz_specs = [
        ("vsx", "B/vsx/vsx", 5.0),
        ("asassn", "II/366/catv2021", 5.0),
        ("ztf_var", "J/ApJS/249/18/table2", 5.0),
        ("ogle_ecl", "J/AcA/66/405/ecl", 5.0),
        ("tic82", "IV/39/tic82", 5.0),
        ("ps1", "II/349/ps1", 15.0),
        ("allwise", "II/328/allwise", 15.0),
    ]
    viz_results: Dict[str, Dict[str, List[Dict]]] = {str(s): {} for s in sids}
    for vtag, vcat, vrad in viz_specs:
        vc_path = CACHE_DIR / f"viz_{vtag}.json"
        if vc_path.exists():
            cat_map = json.loads(vc_path.read_text())
        else:
            def _q_viz(row):
                sid = int(row["source_id"])
                rad = vrad if (vtag not in ("ps1", "allwise") or "dyson" in str(row["methods_flagged"])) else 6.0
                ra2000, dec2000 = _prop_j2000(float(row["ra"]), float(row["dec"]), float(row["pmra"]), float(row["pmdec"]))
                for attempt in range(3):
                    try:
                        df_v = _query_vizier_cone(vcat, ra2000, dec2000, rad)
                        if len(df_v) == 0:
                            return str(sid), []
                        if vtag == "vsx":
                            keep = [c for c in ["_r", "Name", "Type", "Period", "max", "min"] if c in df_v.columns]
                        elif vtag == "asassn":
                            keep = [c for c in ["_r", "ASASSN-V", "Type", "Per", "Amp", "Prob"] if c in df_v.columns]
                        elif vtag == "ztf_var":
                            keep = [c for c in ["_r", "ID", "Type", "Per", "gAmp", "rAmp"] if c in df_v.columns]
                        elif vtag == "tic82":
                            keep = [c for c in ["_r", "TIC", "Teff", "Rad", "Mass", "contratio", "Tmag"] if c in df_v.columns]
                        elif vtag == "ps1":
                            keep = [c for c in ["_r", "objID", "gmag", "rmag", "imag", "zmag", "ymag", "rKmag", "iKmag"] if c in df_v.columns]
                        elif vtag == "allwise":
                            keep = [c for c in ["_r", "AllWISE", "W1mag", "e_W1mag", "W2mag", "e_W2mag", "W3mag", "e_W3mag", "W4mag", "e_W4mag", "W3snr", "W4snr", "ccf", "ex", "var", "qph", "nb", "na", "Jmag", "Hmag", "Kmag"] if c in df_v.columns]
                        else:
                            keep = list(df_v.columns[:8])
                        return str(sid), df_v[keep].head(10).replace({np.nan: None}).to_dict(orient="records")
                    except Exception as e:
                        if attempt == 2:
                            return str(sid), [{"error": f"{type(e).__name__}:{str(e)[:60]}"}]
                        time.sleep(1.5)
                return str(sid), []

            with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
                cat_map = dict(ex.map(_q_viz, rows_list))
            vc_path.write_text(json.dumps(cat_map, indent=2))
        v_ok = sum(1 for v in cat_map.values() if not (v and isinstance(v[0], dict) and "error" in v[0]))
        v_hits = sum(1 for v in cat_map.values() if v and not (isinstance(v[0], dict) and "error" in v[0]))
        for sid_s, recs in cat_map.items():
            viz_results[sid_s][vtag] = recs
        db_reachability[f"vizier_cfa_{vtag}"] = f"ok ({v_ok}/33 queried, {v_hits} with matches)"
        print(f"  VizieR {vtag}: {db_reachability[f'vizier_cfa_{vtag}']} ({time.time()-t_all:.1f}s)", flush=True)

    # 5. MAST TESScut sector availability (6 threads)
    print("[5/5] MAST TESScut sector availability (threaded)...", flush=True)
    tc_cache = CACHE_DIR / "tess_sectors.json"
    if tc_cache.exists():
        tess_sectors = json.loads(tc_cache.read_text())
    else:
        def _q_tess(row):
            sid = int(row["source_id"])
            ra, dec = float(row["ra"]), float(row["dec"])
            for attempt in range(2):
                try:
                    js = json.loads(_http_get(f"{TESSCUT_URL}?ra={ra:.6f}&dec={dec:.6f}", timeout=15.0))
                    return str(sid), sorted(set(int(r["sector"]) for r in js.get("results", [])))
                except Exception:
                    time.sleep(1.0)
            return str(sid), [-1]

        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            tess_sectors = dict(ex.map(_q_tess, rows_list))
        tc_cache.write_text(json.dumps(tess_sectors, indent=2))
    t_ok = sum(1 for v in tess_sectors.values() if v != [-1])
    db_reachability["mast_tesscut_sectors"] = f"ok ({t_ok}/33 queried)"
    print(f"  MAST TESScut: {db_reachability['mast_tesscut_sectors']} ({time.time()-t_all:.1f}s)", flush=True)

    out_bundle = {
        "db_reachability": db_reachability,
        "gaia_table_hits": {str(k): v for k, v in gaia_table_hits.items()},
        "gaia_neighbors_15arcsec": gaia_neighbors,
        "simbad_cfa": simbad_results,
        "vizier_cfa": viz_results,
        "tess_sectors": tess_sectors,
    }
    (WORK_DIR / "followup_33_catalogs.json").write_text(json.dumps(out_bundle, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved {WORK_DIR / 'followup_33_catalogs.json'} in {time.time()-t_all:.1f}s", flush=True)
    print(json.dumps(db_reachability, indent=2), flush=True)


if __name__ == "__main__":
    main()
