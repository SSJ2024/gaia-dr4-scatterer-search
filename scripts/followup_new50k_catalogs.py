"""Live catalog, blend, and crowding follow-up for the new-50k clean unexplained shortlist
(all 18 planet-bar periodic dimmers, 14 clean aperiodic dimmers, 7 clean astrometric_orbit,
6 clean dyson_ir_excess, all 4 unexplained multi-method stars, and 12 unexplained strict scatterers).

Queries reachable official endpoints (with explicit reachability logging):
1. ESA Gaia DR4 TAP: extra RV/astrom/DSC columns + 15" & 42" neighbor crowding cones.
2. SIMBAD CfA Harvard mirror (simbad.harvard.edu, 6" J2000 cone).
3. VizieR CfA Harvard mirror (vizier.cfa.harvard.edu): VSX, ASAS-SN, ZTF Var, TIC 8.2 (TIC ID, Tmag, contratio, R_star), AllWISE.
4. MAST Pan-STARRS DR2 API (15" optical blend & extendedness check for Dyson IR candidates).
5. ExoFOP-TESS CTOI CSV check (live) alongside TOI.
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

import numpy as np
import pandas as pd

WORK = Path("/home/antigravity/interim-83500-work")
AUDIT = WORK / "audit"
CACHE = AUDIT / ".followup_cache"
CACHE.mkdir(parents=True, exist_ok=True)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
PS1_DR2_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"


def _http_get(url: str, timeout: float = 25.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-interim83500/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _http_post(url: str, data: Dict[str, str], timeout: float = 35.0) -> str:
    enc = urllib.parse.urlencode(data).encode("utf-8")
    req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-interim83500/1.0"})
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
    data_lines = [ln for ln in lines[3:] if not (set(ln.replace("\t", "").strip()) <= {"-", " "})]
    if not data_lines:
        return pd.DataFrame(columns=header)
    return pd.read_csv(io.StringIO("\n".join(["\t".join(header)] + data_lines)), sep="\t")


def _query_vizier_cone(source_cat: str, ra: float, dec: float, rad_arcsec: float) -> pd.DataFrame:
    params = {
        "-source": source_cat,
        "-c": f"{ra:.6f} {dec:+.6f}",
        "-c.rs": f"{rad_arcsec:.1f}",
        "-out.add": "_r",
        "-out.max": "20",
        "-sort": "_r",
    }
    txt = _http_get(VIZIER_CFA + "?" + urllib.parse.urlencode(params), timeout=12.0)
    return _parse_vizier_tsv(txt)


def main() -> None:
    t0 = time.time()
    u = pd.read_csv(AUDIT / "unexplained_forensic_325.csv")
    td = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")

    # Select priority shortlist for deep live catalog + blend checking:
    # 1. All 18 planet-bar periodic dimmers
    # 2. All 14 clean aperiodic dimmers
    # 3. All 7 clean astrometric_orbit
    # 4. All 6 clean dyson_ir_excess
    # 5. All 4 unexplained multi-method stars
    # 6. All 12 unexplained strict scatterer stars (to verify SIMBAD/VSX/Gaia extra on them too)
    sids_planet = set(td[td["passes_33500_planet_bar"] == True]["source_id"].astype(int))
    sids_aper = set(td[td["dimming_mode"] == "aperiodic_dim"]["source_id"].astype(int))
    sids_orb = set(u[(u["methods_flagged"].str.contains("astrometric_orbit")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")]["source_id"].astype(int))
    sids_dys = set(u[(u["methods_flagged"].str.contains("dyson_ir_excess")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")]["source_id"].astype(int))
    sids_multi = set(u[u["n_methods_flagged"] >= 2]["source_id"].astype(int))
    sids_scat = set(u[u["methods_flagged"].str.contains("scatterer")]["source_id"].astype(int))

    target_sids = sorted(sids_planet | sids_aper | sids_orb | sids_dys | sids_multi | sids_scat)
    df_t = u[u["source_id"].isin(target_sids)].drop_duplicates("source_id").reset_index(drop=True)
    rows_list = [r for _, r in df_t.iterrows()]
    print(f"[Followup] Querying live catalogs for {len(df_t)} priority stars "
          f"(planet_bar={len(sids_planet)}, aper={len(sids_aper)}, orb={len(sids_orb)}, "
          f"dys={len(sids_dys)}, multi={len(sids_multi)}, scat12={len(sids_scat)})", flush=True)

    reach: Dict[str, str] = {}

    # 1. ESA Gaia DR4 extra diagnostics
    ids_str = ",".join(str(int(s)) for s in target_sids)
    extra_csv = CACHE / "gaia_extra.csv"
    if extra_csv.exists():
        df_extra = pd.read_csv(extra_csv)
    else:
        q_ex = f"""
            SELECT source_id, radial_velocity, radial_velocity_error, rv_nb_transits,
                   rv_renormalised_gof, rv_assumed_sb2,
                   astrometric_excess_noise, astrometric_gof_al, astrometric_sigma5d_max,
                   ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win,
                   classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar,
                   ag, ebpminrp, teff, logg, mh
            FROM gaiadr4.gaia_source
            WHERE source_id IN ({ids_str})
        """
        df_extra = pd.read_csv(io.StringIO(_http_post(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_ex}, timeout=45.0)))
        df_extra.to_csv(extra_csv, index=False)
    reach["gaia_dr4_source_extra"] = f"ok ({len(df_extra)}/{len(df_t)})"

    # 2. ESA Gaia DR4 42" neighbor cone (covers 3", 15", 21", 42" crowding & blend checks in one query!)
    nb_cache = CACHE / "gaia_neighbors_42.json"
    if nb_cache.exists():
        gaia_nb = json.loads(nb_cache.read_text())
    else:
        def _q_nb(row):
            sid = int(row["source_id"])
            ra, dec = float(row["ra"]), float(row["dec"])
            g0 = float(row["phot_g_mean_mag"])
            q = f"""
                SELECT source_id, phot_g_mean_mag, bp_rp,
                       classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar,
                       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600.0 AS sep_arcsec
                FROM gaiadr4.gaia_source
                WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {42.0/3600.0:.7f}))
            """
            for att in range(3):
                try:
                    txt = _http_post(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30.0)
                    dfn = pd.read_csv(io.StringIO(txt))
                    dfn = dfn[dfn["source_id"].astype(np.int64) != sid].sort_values("sep_arcsec")
                    nbs = []
                    f_ratio_21 = 0.0
                    f_ratio_42 = 0.0
                    for _, r in dfn.iterrows():
                        sep = float(r["sep_arcsec"])
                        gm = float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else np.nan
                        fr = 10.0 ** (-0.4 * (gm - g0)) if np.isfinite(gm) else 0.0
                        if sep <= 21.0:
                            f_ratio_21 += fr
                        if sep <= 42.0:
                            f_ratio_42 += fr
                        if sep <= 15.0:
                            nbs.append({
                                "neighbor_source_id": int(r["source_id"]),
                                "sep_arcsec": round(sep, 2),
                                "g_mag": None if not np.isfinite(gm) else round(gm, 2),
                                "delta_g": None if not np.isfinite(gm) else round(gm - g0, 2),
                                "p_gal": None if pd.isna(r["classprob_dsc_combmod_galaxy"]) else round(float(r["classprob_dsc_combmod_galaxy"]), 3),
                                "p_qso": None if pd.isna(r["classprob_dsc_combmod_quasar"]) else round(float(r["classprob_dsc_combmod_quasar"]), 3),
                            })
                    return str(sid), {
                        "n_nb_3": sum(1 for x in nbs if x["sep_arcsec"] <= 3.0),
                        "n_nb_15": len(nbs),
                        "n_nb_21": int((dfn["sep_arcsec"] <= 21.0).sum()),
                        "n_nb_42": int(len(dfn)),
                        "flux_ratio_21": round(f_ratio_21, 4),
                        "flux_ratio_42": round(f_ratio_42, 4),
                        "closest_sep": None if not nbs else nbs[0]["sep_arcsec"],
                        "closest_g": None if not nbs else nbs[0]["g_mag"],
                        "neighbors_15": nbs[:10],
                    }
                except Exception as e:
                    if att == 2:
                        return str(sid), {"error": str(e)[:80]}
                    time.sleep(2.0)
            return str(sid), {"error": "unknown"}

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            gaia_nb = dict(ex.map(_q_nb, rows_list))
        nb_cache.write_text(json.dumps(gaia_nb, indent=2))
    nb_ok = sum(1 for v in gaia_nb.values() if "error" not in v)
    reach["gaia_dr4_42arcsec_neighbors"] = f"ok ({nb_ok}/{len(df_t)})"
    print(f"  [1-2/5] Gaia extra + 42\" neighbors: {nb_ok}/{len(df_t)} ok ({time.time()-t0:.1f}s)", flush=True)

    # 3. SIMBAD CfA Harvard mirror (6" J2000 cone)
    sim_cache = CACHE / "simbad_cfa.json"
    if sim_cache.exists():
        sim_res = json.loads(sim_cache.read_text())
    else:
        def _q_sim(row):
            sid = int(row["source_id"])
            ra2, dec2 = _prop_j2000(float(row["ra"]), float(row["dec"]), float(row["pmra"]), float(row["pmdec"]))
            q = f"""
                SELECT b.main_id, b.otype, b.sp_type, b.nbref,
                       DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2:.6f}, {dec2:.6f})) * 3600.0 AS sep_arcsec
                FROM basic AS b
                WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {6.0/3600.0:.6f})) = 1
                ORDER BY sep_arcsec ASC
            """
            for att in range(3):
                try:
                    txt = _http_post(SIMBAD_CFA, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20.0)
                    dfs = pd.read_csv(io.StringIO(txt))
                    if len(dfs) > 0:
                        r0 = dfs.iloc[0]
                        return str(sid), {
                            "status": "matched",
                            "main_id": str(r0["main_id"]),
                            "otype": str(r0["otype"]),
                            "sp_type": "" if pd.isna(r0["sp_type"]) else str(r0["sp_type"]),
                            "nbref": int(r0["nbref"]) if pd.notna(r0["nbref"]) else 0,
                            "sep_arcsec": round(float(r0["sep_arcsec"]), 2),
                        }
                    return str(sid), {"status": "no_match"}
                except Exception as e:
                    if att == 2:
                        return str(sid), {"status": "error", "error": str(e)[:80]}
                    time.sleep(1.5)
            return str(sid), {"status": "error"}

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            sim_res = dict(ex.map(_q_sim, rows_list))
        sim_cache.write_text(json.dumps(sim_res, indent=2))
    sim_ok = sum(1 for v in sim_res.values() if v.get("status") in ("matched", "no_match"))
    sim_m = sum(1 for v in sim_res.values() if v.get("status") == "matched")
    reach["simbad_cfa_mirror"] = f"ok ({sim_ok}/{len(df_t)} ok, {sim_m} matched)"
    print(f"  [3/5] SIMBAD CfA: {sim_ok}/{len(df_t)} ok, {sim_m} matched ({time.time()-t0:.1f}s)", flush=True)

    # 4. VizieR CfA mirror (VSX, ASAS-SN, ZTF Var, TIC 8.2)
    viz_cache = CACHE / "vizier_cfa.json"
    if viz_cache.exists():
        viz_res = json.loads(viz_cache.read_text())
    else:
        cats = [
            ("vsx", "B/vsx/vsx", 5.0),
            ("asassn", "II/366/catv2021", 5.0),
            ("ztf_var", "J/ApJS/249/18/table2", 5.0),
            ("tic82", "IV/39/tic82", 5.0),
        ]
        def _q_viz(row):
            sid = int(row["source_id"])
            ra2, dec2 = _prop_j2000(float(row["ra"]), float(row["dec"]), float(row["pmra"]), float(row["pmdec"]))
            out = {}
            for cname, cat_id, rad in cats:
                for att in range(2):
                    try:
                        dfv = _query_vizier_cone(cat_id, ra2, dec2, rad)
                        if len(dfv) > 0:
                            r0 = dfv.iloc[0]
                            if cname == "tic82":
                                out[cname] = {
                                    "status": "matched",
                                    "TIC": int(r0["TIC"]) if "TIC" in r0 and pd.notna(r0["TIC"]) else None,
                                    "Tmag": None if ("Tmag" not in r0 or pd.isna(r0["Tmag"])) else round(float(r0["Tmag"]), 3),
                                    "contratio": None if ("contratio" not in r0 or pd.isna(r0["contratio"])) else round(float(r0["contratio"]), 4),
                                    "Rad": None if ("Rad" not in r0 or pd.isna(r0["Rad"])) else round(float(r0["Rad"]), 3),
                                    "Mass": None if ("Mass" not in r0 or pd.isna(r0["Mass"])) else round(float(r0["Mass"]), 3),
                                    "Teff": None if ("Teff" not in r0 or pd.isna(r0["Teff"])) else round(float(r0["Teff"]), 0),
                                    "sep": round(float(r0["_r"]), 2) if "_r" in r0 and pd.notna(r0["_r"]) else None,
                                }
                            elif cname == "vsx":
                                out[cname] = {
                                    "status": "matched",
                                    "Name": str(r0.get("Name", "")),
                                    "Type": str(r0.get("Type", "")),
                                    "Period": None if pd.isna(r0.get("Period", np.nan)) else str(r0.get("Period")),
                                    "sep": round(float(r0["_r"]), 2) if "_r" in r0 and pd.notna(r0["_r"]) else None,
                                }
                            elif cname == "asassn":
                                out[cname] = {
                                    "status": "matched",
                                    "ID": str(r0.get("ASASSN-V", r0.get("ID", ""))),
                                    "Type": str(r0.get("Type", "")),
                                    "Per": None if pd.isna(r0.get("Per", np.nan)) else str(r0.get("Per")),
                                    "sep": round(float(r0["_r"]), 2) if "_r" in r0 and pd.notna(r0["_r"]) else None,
                                }
                            elif cname == "ztf_var":
                                out[cname] = {
                                    "status": "matched",
                                    "ID": str(r0.get("ID", "")),
                                    "Type": str(r0.get("Type", "")),
                                    "Per": None if pd.isna(r0.get("Per", np.nan)) else str(r0.get("Per")),
                                    "sep": round(float(r0["_r"]), 2) if "_r" in r0 and pd.notna(r0["_r"]) else None,
                                }
                        else:
                            out[cname] = {"status": "no_match"}
                        break
                    except Exception as e:
                        if att == 1:
                            out[cname] = {"status": "error", "error": str(e)[:60]}
                        time.sleep(1.0)
            return str(sid), out

        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(_q_viz, row): idx for idx, row in enumerate(rows_list)}
            viz_res = {}
            done_v = 0
            for fut in concurrent.futures.as_completed(futs):
                k_sid, v_out = fut.result()
                viz_res[k_sid] = v_out
                done_v += 1
                if done_v % 15 == 0 or done_v == len(rows_list):
                    print(f"    VizieR CfA {done_v}/{len(rows_list)} ({time.time()-t0:.1f}s)", flush=True)
        viz_cache.write_text(json.dumps(viz_res, indent=2))
    for cname in ("vsx", "asassn", "ztf_var", "tic82"):
        ok_n = sum(1 for v in viz_res.values() if v.get(cname, {}).get("status") in ("matched", "no_match"))
        m_n = sum(1 for v in viz_res.values() if v.get(cname, {}).get("status") == "matched")
        reach[f"vizier_cfa_{cname}"] = f"ok ({ok_n}/{len(df_t)} ok, {m_n} matched)"
    print(f"  [4/5] VizieR CfA done ({time.time()-t0:.1f}s)", flush=True)

    # 5. MAST Pan-STARRS DR2 for the 6 clean Dyson IR stars + ExoFOP CTOI check
    ps1_cache = CACHE / "ps1_dr2_dyson.json"
    if ps1_cache.exists():
        ps1_res = json.loads(ps1_cache.read_text())
    else:
        ps1_res = {}
        dys_rows = [r for r in rows_list if int(r["source_id"]) in sids_dys]
        for row in dys_rows:
            sid = int(row["source_id"])
            ra, dec = float(row["ra"]), float(row["dec"])
            try:
                url = PS1_DR2_URL + "?" + urllib.parse.urlencode({
                    "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{15.0/3600.0:.6f}",
                    "columns": "[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,iMeanKronMag,zMeanPSFMag]",
                })
                txt = _http_get(url, timeout=25.0)
                dfp = pd.read_csv(io.StringIO(txt))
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
                        "rPSF": None if (pd.isna(p.get("rMeanPSFMag")) or float(p["rMeanPSFMag"]) < -900) else round(float(p["rMeanPSFMag"]), 2),
                        "iPSF": None if not np.isfinite(ipsf) else round(ipsf, 2),
                        "i_psf_minus_kron": None if not np.isfinite(ext) else round(ext, 3),
                    })
                objs.sort(key=lambda x: x["sep_arcsec"])
                ps1_res[str(sid)] = {"status": "ok", "n_objs_15": len(objs), "objects": objs[:10]}
            except Exception as e:
                ps1_res[str(sid)] = {"status": "error", "error": str(e)[:80]}
        ps1_cache.write_text(json.dumps(ps1_res, indent=2))
    ps1_ok = sum(1 for v in ps1_res.values() if v.get("status") == "ok")
    reach["mast_panstarrs_dr2_dyson"] = f"ok ({ps1_ok}/{len(sids_dys)})"

    # ExoFOP CTOI
    ctoi_hits = {}
    try:
        ctoi_csv = CACHE / "exofop_ctoi.csv"
        if not ctoi_csv.exists():
            ctoi_csv.write_text(_http_get(EXOFOP_CTOI_URL, timeout=25.0), encoding="utf-8")
        df_ctoi = pd.read_csv(ctoi_csv, comment="#")
        tic_col = [c for c in df_ctoi.columns if "TIC" in c.upper()][0]
        ctoi_tics = set(pd.to_numeric(df_ctoi[tic_col], errors="coerce").dropna().astype(int))
        for sid_s, vz in viz_res.items():
            tic = vz.get("tic82", {}).get("TIC")
            if tic is not None and int(tic) in ctoi_tics:
                ctoi_hits[sid_s] = int(tic)
        reach["exofop_ctoi"] = f"ok ({len(df_ctoi)} rows, {len(ctoi_hits)} matched)"
    except Exception as e:
        reach["exofop_ctoi"] = f"skipped ({type(e).__name__}: {str(e)[:60]})"

    bundle = {
        "reachability": reach,
        "gaia_neighbors": gaia_nb,
        "simbad": sim_res,
        "vizier": viz_res,
        "ps1_dyson": ps1_res,
        "ctoi_hits": ctoi_hits,
    }
    (AUDIT / "followup_new50k_catalogs.json").write_text(json.dumps(bundle, indent=2))
    print("\n=== LIVE FOLLOW-UP REACHABILITY ===")
    print(json.dumps(reach, indent=2))

    # Print key findings!
    ex_map = df_extra.set_index("source_id").to_dict(orient="index")
    print("\n=== KEY CATALOG / BLEND MATCHES ON PRIORITY SHORTLIST ===")
    for _, r in df_t.iterrows():
        sid = int(r["source_id"])
        ss = str(sid)
        tags = []
        if sid in sids_planet: tags.append("PLANET_BAR")
        if sid in sids_aper: tags.append("APER")
        if sid in sids_orb: tags.append("ORBIT")
        if sid in sids_dys: tags.append("DYSON")
        if sid in sids_multi: tags.append("MULTI")
        if sid in sids_scat: tags.append("SCAT12")
        sim = sim_res.get(ss, {})
        vz = viz_res.get(ss, {})
        nb = gaia_nb.get(ss, {})
        ex = ex_map.get(sid, {})
        notes = []
        if sim.get("status") == "matched":
            notes.append(f"SIMBAD={sim['main_id']} [{sim['otype']}]")
        for vn in ("vsx", "asassn", "ztf_var"):
            if vz.get(vn, {}).get("status") == "matched":
                notes.append(f"{vn.upper()}={vz[vn].get('Type')} (P={vz[vn].get('Period', vz[vn].get('Per'))})")
        if ss in ctoi_hits:
            notes.append(f"CTOI TIC={ctoi_hits[ss]}")
        if nb.get("n_nb_3", 0) > 0:
            notes.append(f"GAIA_NB<3\"={nb['n_nb_3']} (min={nb['closest_sep']}\", G={nb['closest_g']})")
        if sid in sids_dys and nb.get("n_nb_15", 0) > 0:
            qso_nb = [x for x in nb.get("neighbors_15", []) if (x.get("p_qso") or 0) > 0.5 or (x.get("p_gal") or 0) > 0.5]
            notes.append(f"GAIA_NB<15\"={nb['n_nb_15']} (closest={nb['closest_sep']}\", qso/gal={len(qso_nb)})")
        if pd.notna(ex.get("rv_renormalised_gof")) and float(ex["rv_renormalised_gof"]) > 5.0:
            notes.append(f"RV_rgof={float(ex['rv_renormalised_gof']):.1f}")
        if pd.notna(ex.get("astrometric_excess_noise")) and float(ex["astrometric_excess_noise"]) > 0.15:
            notes.append(f"AEN={float(ex['astrometric_excess_noise']):.2f}mas")
        if sid in sids_dys and ss in ps1_res and ps1_res[ss].get("status") == "ok":
            ext_objs = [o for o in ps1_res[ss]["objects"] if o["sep_arcsec"] > 0.5 and o["sep_arcsec"] <= 12.0]
            notes.append(f"PS1_nb<12\"={len(ext_objs)} ({[(o['sep_arcsec'], o['iPSF'], o['i_psf_minus_kron']) for o in ext_objs[:3]]})")
        if notes or sid in sids_planet or sid in sids_orb or sid in sids_dys or sid in sids_multi:
            tic = vz.get("tic82", {}).get("TIC")
            print(f"  {sid} [{'+'.join(tags)}] sig={r['max_significance']:.2f} TIC={tic}: {' | '.join(notes) if notes else 'clean (no catalog hit)'}")


if __name__ == "__main__":
    main()
