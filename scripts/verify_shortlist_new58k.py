"""Deep archival & epoch verification for all clean shortlist candidates from
new-58k (batches 406-522, interim-260000):
  1. Planet-bar transit_dimming candidates -> full MAST TESS QLP/SPOC lightcurve + blend check
     (using the 4-argument _eval_ephemeris(df_lc, period, t0, dur_d) signature).
  2. Clean astrometric_orbit candidates -> Gaia DR4 epoch LOV chi2 + AL RMS drop + DR4 extra
     (AEN, RV_rgof, DR4-DR3 dPM, dr3_ruwe) + live gaiadr3.nss_acceleration_astro /
     gaiadr3.nss_two_body_orbit + 60" bright-star check. Flags NULL DR4 ruwe with DR3 ruwe > 1.4.
  3. Clean dyson_ir_excess candidates -> live IRSA AllWISE (ext_flg, nb, W3 neighbors <15")
     + MAST Pan-STARRS DR2 (<6") + Gaia DR4 (<6" / <15") + live Caltech IPAC NED TAP (fixed
     prefphytype column, 15" cone) + VizieR-CfA SDSS DR16 / GLADE / HyperLEDA (15" cone)
     + SIMBAD-CfA (15" cone, if responsive).
"""

from __future__ import annotations

import argparse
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

from pipeline.models import build_astrometric_design_matrix, wls_fit
from scripts.tess_and_mast_check_new50k import _load_spoc_sectors
from scripts.tess_top4_analysis import _bin_lightcurve, _eval_ephemeris, _load_qlp_sectors

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
NED_TAP = "https://ned.ipac.caltech.edu/tap/sync"
PS1_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"

GALAXY_OTYPES = {
    "G", "Gal", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "GrG", "CGG",
    "ClG", "SCG", "AGN", "QSO", "Sy1", "Sy2", "SyG", "LIN", "BLL", "Bla",
    "rG", "EmG", "LSB", "BCD", "H2G", "SBG", "bCG", "smm", "IR",
}


def _tap_csv(url: str, adql: str, timeout: float = 60.0, retries: int = 3) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(retries):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-interim260000/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            return pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "dr3_source_id": str}) if txt.strip() else pd.DataFrame()
        except Exception as e:
            if att == retries - 1:
                print(f"  [TAP err {url}] {e}", flush=True)
                return pd.DataFrame()
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def _solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    E = M.copy()
    for _ in range(8):
        E = E - (E - e * np.sin(E) - M) / np.maximum(1.0 - e * np.cos(E), 1e-9)
    return E


def audit_gaia_dr4_dr3_and_neighbors(df_stars: pd.DataFrame, cache_dir: Path) -> Dict[int, Dict]:
    cp = cache_dir / "gaia_dr4_neighbors_shortlist.json"
    if cp.exists():
        return {int(k): v for k, v in json.loads(cp.read_text()).items()}

    sids = sorted(set(int(x) for x in df_stars["source_id"].unique()))
    if not sids:
        return {}
    id_str = ",".join(str(s) for s in sids)

    q_extra = f"""
        SELECT g.source_id, g.ruwe, g.astrometric_excess_noise,
               g.rv_renormalised_gof, g.rv_nb_transits,
               g.pmra AS pmra_dr4, g.pmra_error AS pmra_err_dr4,
               g.pmdec AS pmdec_dr4, g.pmdec_error AS pmdec_err_dr4,
               n.dr3_source_id,
               d3.ruwe AS dr3_ruwe,
               d3.pmra AS pmra_dr3, d3.pmra_error AS pmra_err_dr3,
               d3.pmdec AS pmdec_dr3, d3.pmdec_error AS pmdec_err_dr3
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.dr3_neighbourhood AS n ON g.source_id = n.source_id AND n.angular_distance < 200.0
        LEFT JOIN gaiadr3.gaia_source AS d3 ON n.dr3_source_id = d3.source_id
        WHERE g.source_id IN ({id_str})
    """
    df_ex = _tap_csv(ESA_TAP, q_extra, timeout=60.0)
    ex_map: Dict[int, Dict] = {}
    dr3_to_dr4: Dict[int, int] = {}
    if len(df_ex):
        df_ex = df_ex.drop_duplicates(subset=["source_id"], keep="first")
        for _, r in df_ex.iterrows():
            sid = int(r["source_id"])
            dr3_sid = int(r["dr3_source_id"]) if pd.notna(r["dr3_source_id"]) else None
            if dr3_sid is not None:
                dr3_to_dr4[dr3_sid] = sid
            dpm_sig = np.nan
            dpm_masyr = np.nan
            if pd.notna(r["pmra_dr3"]) and pd.notna(r["pmra_dr4"]):
                dra = float(r["pmra_dr4"]) - float(r["pmra_dr3"])
                ddec = float(r["pmdec_dr4"]) - float(r["pmdec_dr3"])
                sra = math.hypot(float(r["pmra_err_dr4"]), float(r["pmra_err_dr3"]))
                sdec = math.hypot(float(r["pmdec_err_dr4"]), float(r["pmdec_err_dr3"]))
                dpm_masyr = math.hypot(dra, ddec)
                dpm_sig = math.sqrt((dra / max(sra, 1e-6)) ** 2 + (ddec / max(sdec, 1e-6)) ** 2)
            ex_map[sid] = {
                "dr3_source_id": dr3_sid,
                "dr3_ruwe": round(float(r["dr3_ruwe"]), 3) if pd.notna(r["dr3_ruwe"]) else None,
                "aen_mas": round(float(r["astrometric_excess_noise"]), 4) if pd.notna(r["astrometric_excess_noise"]) else None,
                "rv_rgof": round(float(r["rv_renormalised_gof"]), 2) if pd.notna(r["rv_renormalised_gof"]) else None,
                "rv_nb": int(r["rv_nb_transits"]) if pd.notna(r["rv_nb_transits"]) else 0,
                "dpm_masyr": round(dpm_masyr, 4) if np.isfinite(dpm_masyr) else None,
                "dpm_sigma": round(dpm_sig, 2) if np.isfinite(dpm_sig) else None,
                "dr3_nss_solution": "",
            }

    if dr3_to_dr4:
        dr3_str = ",".join(str(x) for x in sorted(dr3_to_dr4.keys()))
        for tbl in ("gaiadr3.nss_two_body_orbit", "gaiadr3.nss_acceleration_astro"):
            q_nss = f"SELECT source_id, nss_solution_type FROM {tbl} WHERE source_id IN ({dr3_str})"
            df_n3 = _tap_csv(ESA_TAP, q_nss, timeout=45.0)
            if len(df_n3):
                for _, r in df_n3.iterrows():
                    d3id = int(r["source_id"])
                    d4id = dr3_to_dr4.get(d3id)
                    if d4id in ex_map:
                        tag = f"{tbl.split('.')[-1]}:{r['nss_solution_type']}"
                        prev = ex_map[d4id]["dr3_nss_solution"]
                        ex_map[d4id]["dr3_nss_solution"] = f"{prev};{tag}" if prev else tag

    rows_list = df_stars.drop_duplicates(subset=["source_id"]).to_dict(orient="records")
    nb_map: Dict[int, Dict] = {}
    for start in range(0, len(rows_list), 15):
        chunk = rows_list[start : start + 15]
        conds = [
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {60.0/3600.0:.6f})) = 1"
            for r in chunk
        ]
        q_nb = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(conds)
        df_nb = _tap_csv(ESA_TAP, q_nb, timeout=60.0)
        n_ra = df_nb["ra"].to_numpy(float) if len(df_nb) else np.array([])
        n_dec = df_nb["dec"].to_numpy(float) if len(df_nb) else np.array([])
        n_g = df_nb["phot_g_mean_mag"].to_numpy(float) if len(df_nb) else np.array([])
        n_sid = df_nb["source_id"].to_numpy(np.int64) if len(df_nb) else np.array([])
        for r in chunk:
            sid = int(r["source_id"])
            ra0, dec0, g0 = float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])
            cosd = max(math.cos(math.radians(dec0)), 1e-6)
            if len(df_nb):
                seps = np.hypot((n_ra - ra0) * cosd, n_dec - dec0) * 3600.0
                m = (n_sid != sid) & (seps <= 60.0)
            else:
                seps = np.array([])
                m = np.array([], dtype=bool)
            nb15 = int(np.sum(m & (seps <= 15.0))) if len(df_nb) else 0
            nb6 = int(np.sum(m & (seps <= 6.0))) if len(df_nb) else 0
            m_brt = m & ((n_g < 9.5) | ((seps <= 25.0) & (n_g < g0 + 1.0))) if len(df_nb) else np.array([], dtype=bool)
            closest_sep, closest_g = None, None
            if len(df_nb) and np.any(m & (seps <= 15.0)):
                idx15 = np.where(m & (seps <= 15.0))[0]
                bi = int(idx15[np.argmin(seps[idx15])])
                closest_sep = round(float(seps[bi]), 2)
                closest_g = round(float(n_g[bi]), 2) if np.isfinite(n_g[bi]) else None
            brt_sep, brt_g = None, None
            if len(df_nb) and np.any(m_brt):
                idxb = np.where(m_brt)[0]
                bi = int(idxb[np.argmin(n_g[idxb])])
                brt_sep = round(float(seps[bi]), 2)
                brt_g = round(float(n_g[bi]), 2)
            info = dict(ex_map.get(sid, {}))
            info.update({
                "gaia_nb_6arcsec": nb6,
                "gaia_nb_15arcsec": nb15,
                "closest_15_sep": closest_sep,
                "closest_15_g": closest_g,
                "bright_nb_60_sep": brt_sep,
                "bright_nb_60_g": brt_g,
            })
            nb_map[sid] = info

    # Quick SIMBAD-CfA health probe for Dyson 15" galaxy check
    sim_up = False
    try:
        probe_url = SIMBAD_CFA + "?request=doQuery&lang=adql&format=csv&query=SELECT+TOP+1+main_id+FROM+basic"
        req_p = urllib.request.Request(probe_url, headers={"User-Agent": "gaia-dr4-interim260000/1.0"})
        with urllib.request.urlopen(req_p, timeout=12.0) as rp:
            sim_up = (rp.status == 200)
    except Exception:
        sim_up = False
    nb_map[-1] = {"simbad_cfa_up": sim_up}

    cp.write_text(json.dumps({str(k): v for k, v in nb_map.items()}, indent=2) + "\n", encoding="utf-8")
    return nb_map


def audit_clean_orbits(work_root: Path, df_orb: pd.DataFrame, nb_map: Dict[int, Dict]) -> pd.DataFrame:
    rows = []
    for bid, grp in df_orb.groupby("batch_id"):
        df_tr = pd.read_parquet(work_root / "batches" / str(bid) / "processed" / "transits_clean.parquet")
        for _, r in grp.iterrows():
            sid = int(r["source_id"])
            g = df_tr[(df_tr["source_id"] == sid) & df_tr["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
            if len(g) < 15:
                continue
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
            max_abs_res = float(np.max(np.abs(res1)))

            P = float(r["orb_period_d"])
            e = float(np.clip(r["eccentricity"] if pd.notna(r["eccentricity"]) else 0.0, 0.0, 0.92))
            M = (2.0 * np.pi * (t - t[0]) / max(P, 1e-3)) % (2.0 * np.pi)
            E = _solve_kepler(M, e)
            cx = np.cos(E) - e
            cy = math.sqrt(max(1.0 - e * e, 1e-6)) * np.sin(E)
            pr = np.deg2rad(psi)
            X_orb = np.column_stack([X1, cx * np.sin(pr), cy * np.sin(pr), cx * np.cos(pr), cy * np.cos(pr)])
            _, res_orb, chi2_orb, _ = wls_fit(X_orb, w, sw)
            rms_after = float(np.std(res_orb))
            rms_drop_pct = 100.0 * (rms_before - rms_after) / max(rms_before, 1e-9)

            dchi2_full = max(chi2_1 - chi2_orb, 1e-9)
            max_v_frac = 0.0
            for v_id in np.unique(vis):
                m_sub = vis != v_id
                if np.sum(m_sub) < 14:
                    continue
                _, _, c1_s, _ = wls_fit(X1[m_sub], w[m_sub], sw[m_sub])
                _, _, co_s, _ = wls_fit(X_orb[m_sub], w[m_sub], sw[m_sub])
                d_s = max(c1_s - co_s, 0.0)
                frac = max(0.0, (dchi2_full - d_s) / dchi2_full)
                if frac > max_v_frac:
                    max_v_frac = frac

            nb = nb_map.get(sid, {})
            brt_g = nb.get("bright_nb_60_g")
            brt_sep = nb.get("bright_nb_60_sep")
            dr3_nss = nb.get("dr3_nss_solution", "")
            dr3_ruwe = nb.get("dr3_ruwe")
            dr4_ruwe = float(r["ruwe"]) if pd.notna(r["ruwe"]) else None
            is_diffraction = bool(brt_g is not None and brt_g < 8.5 and brt_sep is not None and brt_sep < 30.0 and max_abs_res > 2.0)
            is_single_visit = bool(max_v_frac >= 0.50 or rms_drop_pct < 5.0)
            is_high_dr3_ruwe = bool(dr3_ruwe is not None and dr3_ruwe > 1.4 and (dr4_ruwe is None or dr4_ruwe > 1.4))
            if dr3_nss:
                verdict_orb = "explained_gaia_dr3_nss"
            elif is_high_dr3_ruwe:
                verdict_orb = "uncatalogued_high_dr3_ruwe_binary"
            elif is_diffraction:
                verdict_orb = "diffraction_artefact"
            elif is_single_visit:
                verdict_orb = "single_visit_outlier"
            else:
                verdict_orb = "clean_uncatalogued_orbit"

            rows.append({
                "source_id": sid,
                "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 3),
                "distance_pc": round(float(r["distance_pc"]), 1),
                "cmd_band": str(r["cmd_band"]),
                "significance": round(float(r["max_significance"]), 2),
                "period_d": round(P, 2),
                "eccentricity": round(e, 3),
                "a0_mas": round(float(r["a0_mas"]), 4),
                "a0_au": round(float(r["a0_au"]), 4),
                "ruwe": round(dr4_ruwe, 3) if dr4_ruwe is not None else None,
                "dr3_ruwe": dr3_ruwe,
                "aen_mas": nb.get("aen_mas"),
                "rv_rgof": nb.get("rv_rgof"),
                "dpm_sigma": nb.get("dpm_sigma"),
                "dr3_nss_solution": dr3_nss,
                "al_rms_before_mas": round(rms_before, 4),
                "al_rms_after_mas": round(rms_after, 4),
                "al_rms_drop_pct": round(rms_drop_pct, 1),
                "max_visit_chi2_frac": round(max_v_frac, 3),
                "max_abs_res_mas": round(max_abs_res, 3),
                "bright_nb_60_sep": brt_sep,
                "bright_nb_60_g": brt_g,
                "orbit_audit_verdict": verdict_orb,
            })
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values(["orbit_audit_verdict", "significance"], ascending=[True, False]).reset_index(drop=True)


def audit_clean_dyson(df_dys: pd.DataFrame, nb_map: Dict[int, Dict]) -> pd.DataFrame:
    rows = []
    for _, r in df_dys.iterrows():
        sid = int(r["source_id"])
        ra, dec = float(r["ra"]), float(r["dec"])
        gmag = float(r["phot_g_mean_mag"])

        # 1. IRSA AllWISE 15" cone
        q_w = (
            "SELECT designation, ra, dec, w1mpro, w3mpro, w3snr, w4mpro, w4snr, ext_flg, nb, cc_flags, ph_qual "
            f"FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {15.0/3600.0:.6f})) = 1"
        )
        df_w = _tap_csv(IRSA_TAP, q_w, timeout=30.0)
        ext_flg, nb_w, w3snr, w4snr = None, None, None, None
        n_w_other_15 = 0
        other_w3_bright = False
        if len(df_w):
            cosd = max(math.cos(math.radians(dec)), 1e-6)
            seps = np.hypot((df_w["ra"].to_numpy(float) - ra) * cosd, df_w["dec"].to_numpy(float) - dec) * 3600.0
            df_w["sep"] = seps
            df_w = df_w.sort_values("sep").reset_index(drop=True)
            r0 = df_w.iloc[0]
            ext_flg = int(r0["ext_flg"]) if pd.notna(r0["ext_flg"]) else None
            nb_w = int(r0["nb"]) if pd.notna(r0["nb"]) else None
            w3snr = round(float(r0["w3snr"]), 1) if pd.notna(r0["w3snr"]) else None
            w4snr = round(float(r0["w4snr"]), 1) if pd.notna(r0["w4snr"]) else None
            w3_0 = float(r0["w3mpro"]) if pd.notna(r0["w3mpro"]) else 99.0
            others = df_w.iloc[1:]
            n_w_other_15 = int(len(others))
            if len(others):
                if np.any((others["w3snr"].fillna(0) >= 3.0) & (others["w3mpro"].fillna(99) <= w3_0 + 2.0)):
                    other_w3_bright = True

        # 2. MAST Pan-STARRS DR2 6" optical blend check
        ps1_nb_6 = 0
        ps1_closest_sep = None
        ps1_closest_r = None
        try:
            url = f"{PS1_URL}?ra={ra:.6f}&dec={dec:.6f}&radius={6.0/3600.0:.6f}&nDetections.gte=3&columns=[objID,raMean,decMean,rMeanPSFMag,iMeanPSFMag,nDetections]"
            req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-interim260000/1.0"})
            with urllib.request.urlopen(req, timeout=20.0) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            if txt.strip() and "objID" in txt:
                df_p = pd.read_csv(io.StringIO(txt))
                if len(df_p):
                    cosd = max(math.cos(math.radians(dec)), 1e-6)
                    seps = np.hypot((df_p["raMean"].to_numpy(float) - ra) * cosd, df_p["decMean"].to_numpy(float) - dec) * 3600.0
                    m_oth = seps > 1.0
                    ps1_nb_6 = int(np.sum(m_oth))
                    if ps1_nb_6 > 0:
                        idx = np.where(m_oth)[0]
                        bi = int(idx[np.argmin(seps[idx])])
                        ps1_closest_sep = round(float(seps[bi]), 2)
                        rmag = float(df_p.iloc[bi]["rMeanPSFMag"])
                        ps1_closest_r = round(rmag, 2) if (np.isfinite(rmag) and rmag > 0) else None
        except Exception:
            pass

        # 3a. Live Caltech IPAC NED TAP 15" cone (fixed prefphytype column!)
        gal_hit_15 = ""
        try:
            q_ned = (
                "SELECT prefname, prefphytype, ra, dec, z FROM objdir "
                f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {15.0/3600.0:.6f})) = 1"
            )
            df_ned = _tap_csv(NED_TAP, q_ned, timeout=25.0, retries=2)
            if len(df_ned) and "prefphytype" in df_ned.columns:
                cosd = max(math.cos(math.radians(dec)), 1e-6)
                n_seps = np.hypot((df_ned["ra"].to_numpy(float) - ra) * cosd, df_ned["dec"].to_numpy(float) - dec) * 3600.0
                df_ned["sep"] = n_seps
                for _, nr in df_ned.sort_values("sep").iterrows():
                    pt = str(nr["prefphytype"]).strip()
                    if pt in ("G", "GPair", "GTrpl", "GGroup", "QSO", "AGN", "IrS", "UvS", "RadioS", "XrayS"):
                        gal_hit_15 = f"NED:{str(nr['prefname']).strip()} [{pt}] ({nr['sep']:.2f}\")"
                        break
        except Exception:
            pass

        # 3b. VizieR-CfA SDSS DR16 (V/154/sdss16, cl=3 galaxy) + GLADE (VII/281/glade2) + HyperLEDA (VII/237/pgc) within 15"
        if not gal_hit_15:
            try:
                from astroquery.vizier import Vizier
                vz = Vizier(columns=["SDSS16", "RA_ICRS", "DE_ICRS", "cl", "rmag", "zsp"], row_limit=20)
                vz.VIZIER_SERVER = "vizier.cfa.harvard.edu"
                vres = vz.query_region(SkyCoord(ra=ra * u.deg, dec=dec * u.deg), radius=15.0 * u.arcsec, catalog="V/154/sdss16")
                if len(vres):
                    vt = vres[0].to_pandas()
                    if "cl" in vt.columns:
                        gals = vt[vt["cl"] == 3].copy()
                        if len(gals):
                            cosd = max(math.cos(math.radians(dec)), 1e-6)
                            g_seps = np.hypot((gals["RA_ICRS"].to_numpy(float) - ra) * cosd, gals["DE_ICRS"].to_numpy(float) - dec) * 3600.0
                            gals["sep"] = g_seps
                            gals = gals[~((gals["sep"] < 1.5) & (gals["rmag"].fillna(99) < 15.0))]
                            if len(gals):
                                gr0 = gals.sort_values("sep").iloc[0]
                                gal_hit_15 = f"SDSS16:{str(gr0['SDSS16']).strip()} [gal r={gr0['rmag']:.1f}] ({gr0['sep']:.2f}\")"
            except Exception:
                pass

        if not gal_hit_15:
            try:
                from astroquery.vizier import Vizier
                vz2 = Vizier(columns=["*"], row_limit=10)
                vz2.VIZIER_SERVER = "vizier.cfa.harvard.edu"
                for gcat, glabel in (("VII/281/glade2", "GLADE"), ("VII/237/pgc", "HyperLEDA")):
                    vres2 = vz2.query_region(SkyCoord(ra=ra * u.deg, dec=dec * u.deg), radius=15.0 * u.arcsec, catalog=gcat)
                    if len(vres2) and len(vres2[0]) > 0:
                        gal_hit_15 = f"{glabel}:{gcat} match (<15\")"
                        break
            except Exception:
                pass

        # 3c. SIMBAD-CfA 15" cone (only if probe succeeded)
        if not gal_hit_15 and nb_map.get(-1, {}).get("simbad_cfa_up", False):
            q_s = (
                "SELECT main_id, otype, ra, dec FROM basic "
                f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {15.0/3600.0:.6f})) = 1"
            )
            df_s = _tap_csv(SIMBAD_CFA, q_s, timeout=15.0, retries=1)
            time.sleep(0.3)
            if len(df_s):
                cosd = max(math.cos(math.radians(dec)), 1e-6)
                s_seps = np.hypot((df_s["ra"].to_numpy(float) - ra) * cosd, df_s["dec"].to_numpy(float) - dec) * 3600.0
                df_s["sep"] = s_seps
                for _, sr in df_s.sort_values("sep").iterrows():
                    ot = str(sr["otype"]).strip()
                    if ot in GALAXY_OTYPES:
                        gal_hit_15 = f"SIMBAD:{str(sr['main_id']).strip()} [{ot}] ({sr['sep']:.2f}\")"
                        break

        nb = nb_map.get(sid, {})
        g_nb6 = nb.get("gaia_nb_6arcsec", 0)
        g_nb15 = nb.get("gaia_nb_15arcsec", 0)
        is_blended = bool(
            (ext_flg is not None and ext_flg > 0)
            or (nb_w is not None and nb_w > 1)
            or other_w3_bright
            or (g_nb6 > 0)
            or (ps1_nb_6 > 0)
            or bool(gal_hit_15)
        )
        if gal_hit_15:
            verdict_dys = "background_galaxy_in_wise_beam"
        elif is_blended:
            verdict_dys = "wise_or_optical_blend"
        else:
            verdict_dys = "clean_dyson_ir_excess"

        rows.append({
            "source_id": sid,
            "allwise_designation": str(r["allwise_designation"]),
            "phot_g_mean_mag": round(gmag, 3),
            "distance_pc": round(float(r["distance_pc"]), 1),
            "b_deg": round(float(r["b"]), 1),
            "significance": round(float(r["max_significance"]), 2),
            "z_w1_w3": round(float(r["z_w1_w3"]), 2) if pd.notna(r["z_w1_w3"]) else None,
            "z_w1_w4": round(float(r["z_w1_w4"]), 2) if pd.notna(r["z_w1_w4"]) else None,
            "gamma_ir": round(float(r["gamma_ir"]), 5) if pd.notna(r["gamma_ir"]) else None,
            "t_dyson_k": round(float(r["t_dyson_k"]), 0) if pd.notna(r["t_dyson_k"]) else None,
            "ph_qual": str(r["ph_qual"]),
            "ext_flg": ext_flg,
            "allwise_nb": nb_w,
            "w3snr": w3snr,
            "w4snr": w4snr,
            "other_w3_15": n_w_other_15,
            "other_w3_bright": other_w3_bright,
            "gaia_nb_6": g_nb6,
            "gaia_nb_15": g_nb15,
            "ps1_nb_6": ps1_nb_6,
            "ps1_closest_sep": ps1_closest_sep,
            "ps1_closest_r": ps1_closest_r,
            "simbad_gal_15": gal_hit_15,
            "ruwe": round(float(r["ruwe"]), 3) if pd.notna(r["ruwe"]) else None,
            "dr3_ruwe": nb.get("dr3_ruwe"),
            "rv_rgof": nb.get("rv_rgof"),
            "dpm_sigma": nb.get("dpm_sigma"),
            "dyson_audit_verdict": verdict_dys,
        })
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values(["dyson_audit_verdict", "significance"], ascending=[True, False]).reset_index(drop=True)


def verify_one_tess(row: pd.Series, nb: Dict, ctoi_tics: set, fits_dir: Path) -> Dict:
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

    star_dir = fits_dir / f"gaia_{sid}"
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
    lag_sml = _lag_sml(ev_blind)
    bl_ntr = int(ev_blind.get("n_transits_covered") or 0)
    bl_csig = float(ev_blind.get("centroid_shift_sig") or 0.0)

    if sde_bl >= 7.5 and bl_snr >= 7.0 and bl_dep > 300:
        if bl_sec >= 4.0 or bl_dep >= 25000:
            verdict = "tess_eclipsing_binary"
            note = f"TESS blind BLS P={bl_p:.6f}d dep={bl_dep:.0f}ppm (SDE={sde_bl:.1f}, SNR={bl_snr:.1f}, sec={bl_sec:.1f}sig, LAG/SML={lag_sml})"
        elif lag_sml is not None and lag_sml >= 1.5:
            verdict = "refuted_by_tess_blend"
            note = f"TESS aperture blend P={bl_p:.6f}d dep={bl_dep:.0f}ppm (SDE={sde_bl:.1f}, SNR={bl_snr:.1f}, n_tr={bl_ntr}, LAG/SML={lag_sml}, cshift={bl_csig:.1f}sig)"
        else:
            verdict = "tess_planet_candidate_check"
            note = f"TESS blind BLS P={bl_p:.6f}d dep={bl_dep:.0f}ppm (SDE={sde_bl:.1f}, SNR={bl_snr:.1f}, n_tr={bl_ntr}, sec={bl_sec:.1f}sig, contratio={base['contratio']}, LAG/SML={lag_sml}, cshift={bl_csig:.1f}sig)"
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
        "blind_n_tr": bl_ntr,
        "blind_sec_snr": round(bl_sec, 2),
        "blind_lag_sml": lag_sml,
        "blind_cshift_sig": round(bl_csig, 2),
        "tess_verdict": verdict,
        "tess_note": note,
    })
    return base


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-260000-work"))
    ap.add_argument("--tag", type=str, default="new58k")
    args = ap.parse_args()

    t0 = time.time()
    work = args.work_root
    audit = work / "audit"
    fits_dir = audit / "tess_check" / "fits"
    cache = audit / ".followup_cache"
    fits_dir.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)

    u = pd.read_csv(audit / f"unexplained_forensic_{args.tag}.csv")
    td_ep = pd.read_csv(audit / "clean_transit_epoch_diagnostics.csv")

    pb = td_ep[td_ep["passes_33500_planet_bar"] == True].copy().reset_index(drop=True) if len(td_ep) else pd.DataFrame()
    orbs = u[(u["methods_flagged"].str.contains("astrometric_orbit")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy().reset_index(drop=True)
    dys = u[(u["methods_flagged"].str.contains("dyson_ir_excess")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy().reset_index(drop=True)

    print(f"[Verify] Shortlist pools: planet_bar={len(pb)}, clean_orbits={len(orbs)}, clean_dyson={len(dys)}", flush=True)

    parts = [df[["source_id", "ra", "dec", "phot_g_mean_mag"]] for df in (pb, orbs, dys) if len(df)]
    all_st = pd.concat(parts, ignore_index=True).drop_duplicates("source_id") if parts else pd.DataFrame()
    print(f"[1/4] Querying ESA Gaia DR4 extra + DR3 RUWE/dPM + DR3 NSS + 60\" neighbors for {len(all_st)} stars...", flush=True)
    nb_map = audit_gaia_dr4_dr3_and_neighbors(all_st, cache)
    print(f"      Done in {time.time()-t0:.1f}s (simbad_cfa_up={nb_map.get(-1, {}).get('simbad_cfa_up', False)})", flush=True)

    print(f"[2/4] Auditing {len(orbs)} clean astrometric_orbit stars at epoch level...", flush=True)
    df_orb_aud = audit_clean_orbits(work, orbs, nb_map)
    df_orb_aud.to_csv(audit / "clean_orbits_audit.csv", index=False)
    print("=== CLEAN ORBITS AUDIT ===")
    if len(df_orb_aud):
        print(df_orb_aud[["source_id", "phot_g_mean_mag", "distance_pc", "significance", "period_d", "a0_au", "ruwe", "dr3_ruwe", "rv_rgof", "dpm_sigma", "dr3_nss_solution", "al_rms_drop_pct", "max_visit_chi2_frac", "orbit_audit_verdict"]].to_string(index=False))

    print(f"\n[3/4] Auditing {len(dys)} clean dyson_ir_excess stars (AllWISE + PS1 DR2 + Gaia 15\" + NED + SDSS16/GLADE/HyperLEDA + SIMBAD-CfA)...", flush=True)
    df_dys_aud = audit_clean_dyson(dys, nb_map)
    df_dys_aud.to_csv(audit / "clean_dyson_audit.csv", index=False)
    print("=== CLEAN DYSON AUDIT ===")
    if len(df_dys_aud):
        print(df_dys_aud[["source_id", "phot_g_mean_mag", "distance_pc", "b_deg", "significance", "ph_qual", "ext_flg", "allwise_nb", "other_w3_bright", "gaia_nb_6", "ps1_nb_6", "simbad_gal_15", "dpm_sigma", "dyson_audit_verdict"]].to_string(index=False))

    print(f"\n[4/4] Running MAST TESS QLP/SPOC verification on {len(pb)} planet-bar candidates...", flush=True)
    ctoi_tics = set()
    try:
        req = urllib.request.Request(EXOFOP_CTOI_URL, headers={"User-Agent": "gaia-dr4-interim260000/1.0"})
        with urllib.request.urlopen(req, timeout=20.0) as resp:
            df_ct = pd.read_csv(io.StringIO(resp.read().decode("utf-8", errors="replace")))
            if "TIC ID" in df_ct.columns:
                ctoi_tics = set(pd.to_numeric(df_ct["TIC ID"], errors="coerce").dropna().astype(int))
    except Exception:
        pass

    cache_tess = cache / "tess_planet_bar_cache.json"
    tmap: Dict[str, Dict] = json.loads(cache_tess.read_text()) if cache_tess.exists() else {}

    tess_rows = []
    for idx, row in pb.iterrows():
        sid = int(row["source_id"])
        if str(sid) in tmap:
            tr = tmap[str(sid)]
        else:
            tr = verify_one_tess(row, nb_map.get(sid, {}), ctoi_tics, fits_dir)
            tmap[str(sid)] = tr
            cache_tess.write_text(json.dumps(tmap, indent=2) + "\n", encoding="utf-8")
        tess_rows.append(tr)
        print(f"  [TESS {idx+1:2d}/{len(pb)}] {sid} (TIC {tr['tic_id']}): {tr['tess_verdict']} | {tr['tess_note']}", flush=True)

    df_tess = pd.DataFrame(tess_rows)
    df_tess.to_csv(audit / "tess_planet_bar_verification.csv", index=False)
    print("\n=== TESS PLANET-BAR VERIFICATION SUMMARY ===")
    if len(df_tess):
        print(df_tess["tess_verdict"].value_counts().to_dict())
    print(f"Total verification elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
