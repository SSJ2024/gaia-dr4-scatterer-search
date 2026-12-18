"""Deep archival & epoch verification for the 51 clean shortlist candidates from
new-68.5k (batches 168-304):
  - 22 planet-bar transit_dimming candidates -> full MAST TESS QLP/SPOC lightcurve + blend check
  - 13 clean astrometric_orbit candidates    -> Gaia DR4 epoch LOV chi2 + AL RMS + 60" bright-star & DR4-DR3 dPM check
  - 16 clean dyson_ir_excess candidates      -> live IRSA AllWISE (ext_flg, nb, W3 neighbors <15") + MAST Pan-STARRS DR2 + Gaia 15" check

Reuses the exact TESS verification routines from scripts/tess_top4_analysis.py and
scripts/tess_and_mast_check_new50k.py.
"""

from __future__ import annotations

import concurrent.futures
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
from astropy.timeseries import BoxLeastSquares
from astroquery.mast import Catalogs, Observations

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.models import build_astrometric_design_matrix, wls_fit
from scripts.tess_and_mast_check_new50k import _load_spoc_sectors
from scripts.tess_top4_analysis import _eval_ephemeris, _load_qlp_sectors, _scan_single_transits

WORK = Path("/home/antigravity/interim-151786-work")
RES = WORK / "results"
AUDIT = WORK / "audit"
TESS_DIR = AUDIT / "tess_check"
FITS_DIR = TESS_DIR / "fits"
FITS_DIR.mkdir(parents=True, exist_ok=True)
CACHE = AUDIT / ".followup_cache"
CACHE.mkdir(parents=True, exist_ok=True)

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
PS1_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"


def _tap_csv(url: str, adql: str, timeout: float = 45.0, retries: int = 3) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(retries):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-interim151786/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            return pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()
        except Exception:
            if att == retries - 1:
                return pd.DataFrame()
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def _solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    E = M.copy()
    for _ in range(8):
        E = E - (E - e * np.sin(E) - M) / np.maximum(1.0 - e * np.cos(E), 1e-9)
    return E


def audit_gaia_dr4_and_neighbors(df_stars: pd.DataFrame) -> Dict[int, Dict]:
    """Query ESA Gaia DR4 extra columns (RV rgof, AEN), DR3 PM anomaly, and 60" bright / 15" neighbors."""
    cp = CACHE / "gaia_dr4_neighbors_51.json"
    if cp.exists():
        return {int(k): v for k, v in json.loads(cp.read_text()).items()}

    sids = [int(x) for x in df_stars["source_id"].unique()]
    id_str = ",".join(str(s) for s in sids)

    # 1. Extra DR4 columns + DR3 PM comparison
    q_extra = f"""
        SELECT g.source_id, g.ruwe, g.astrometric_excess_noise,
               g.rv_renormalised_gof, g.rv_nb_transits, g.rv_amplitude_robust,
               g.pmra AS pmra_dr4, g.pmra_error AS pmra_err_dr4,
               g.pmdec AS pmdec_dr4, g.pmdec_error AS pmdec_err_dr4,
               d3.pmra AS pmra_dr3, d3.pmra_error AS pmra_err_dr3,
               d3.pmdec AS pmdec_dr3, d3.pmdec_error AS pmdec_err_dr3
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.dr3_neighbourhood AS n ON g.source_id = n.source_id AND n.angular_distance < 200.0
        LEFT JOIN gaiadr3.gaia_source AS d3 ON n.dr3_source_id = d3.source_id
        WHERE g.source_id IN ({id_str})
    """
    df_ex = _tap_csv(ESA_TAP, q_extra, timeout=60.0)
    ex_map: Dict[int, Dict] = {}
    if len(df_ex):
        df_ex = df_ex.drop_duplicates(subset=["source_id"], keep="first")
        for _, r in df_ex.iterrows():
            sid = int(r["source_id"])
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
                "aen_mas": round(float(r["astrometric_excess_noise"]), 4) if pd.notna(r["astrometric_excess_noise"]) else None,
                "rv_rgof": round(float(r["rv_renormalised_gof"]), 2) if pd.notna(r["rv_renormalised_gof"]) else None,
                "rv_nb": int(r["rv_nb_transits"]) if pd.notna(r["rv_nb_transits"]) else 0,
                "dpm_masyr": round(dpm_masyr, 4) if np.isfinite(dpm_masyr) else None,
                "dpm_sigma": round(dpm_sig, 2) if np.isfinite(dpm_sig) else None,
            }

    # 2. 60" Gaia DR4 neighbors in batches of 15 stars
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
                m = np.array([], dtype=bool)
            nb15 = int(np.sum(m & (seps <= 15.0))) if len(df_nb) else 0
            nb6 = int(np.sum(m & (seps <= 6.0))) if len(df_nb) else 0
            # Bright neighbor capable of causing diffraction spike / TESS blend: G < 9.5 within 60" OR G < g0+1 within 25"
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
                # pick brightest (lowest G)
                bi = int(idxb[np.argmin(n_g[idxb])])
                brt_sep = round(float(seps[bi]), 2)
                brt_g = round(float(n_g[bi]), 2)
            info = ex_map.get(sid, {})
            info.update({
                "gaia_nb_6arcsec": nb6,
                "gaia_nb_15arcsec": nb15,
                "closest_15_sep": closest_sep,
                "closest_15_g": closest_g,
                "bright_nb_60_sep": brt_sep,
                "bright_nb_60_g": brt_g,
            })
            nb_map[sid] = info

    cp.write_text(json.dumps({str(k): v for k, v in nb_map.items()}, indent=2) + "\n", encoding="utf-8")
    return nb_map


def audit_clean_orbits(df_orb: pd.DataFrame, nb_map: Dict[int, Dict]) -> pd.DataFrame:
    """Epoch-level leave-one-visit-out chi2 & AL RMS reduction audit on clean unexplained orbits."""
    rows = []
    for bid, grp in df_orb.groupby("batch_id"):
        df_tr = pd.read_parquet(WORK / "batches" / str(bid) / "processed" / "transits_clean.parquet")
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

            # Leave-one-visit-out delta-chi2 fraction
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
            # Classify clean orbit vs artefact
            brt_g = nb.get("bright_nb_60_g")
            brt_sep = nb.get("bright_nb_60_sep")
            is_diffraction = bool(brt_g is not None and brt_g < 8.5 and brt_sep is not None and brt_sep < 30.0 and max_abs_res > 2.0)
            is_single_visit = bool(max_v_frac >= 0.50 or rms_drop_pct < 5.0)
            verdict_orb = "diffraction_artefact" if is_diffraction else ("single_visit_outlier" if is_single_visit else "clean_uncatalogued_orbit")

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
                "ruwe": round(float(r["ruwe"]), 3) if pd.notna(r["ruwe"]) else None,
                "aen_mas": nb.get("aen_mas"),
                "rv_rgof": nb.get("rv_rgof"),
                "dpm_sigma": nb.get("dpm_sigma"),
                "al_rms_before_mas": round(rms_before, 4),
                "al_rms_after_mas": round(rms_after, 4),
                "al_rms_drop_pct": round(rms_drop_pct, 1),
                "max_visit_chi2_frac": round(max_v_frac, 3),
                "max_abs_res_mas": round(max_abs_res, 3),
                "bright_nb_60_sep": brt_sep,
                "bright_nb_60_g": brt_g,
                "orbit_audit_verdict": verdict_orb,
            })
    return pd.DataFrame(rows).sort_values(["orbit_audit_verdict", "significance"], ascending=[True, False]).reset_index(drop=True)


def audit_clean_dyson(df_dys: pd.DataFrame, nb_map: Dict[int, Dict]) -> pd.DataFrame:
    """Check IRSA AllWISE (ext_flg, nb, nearby W3 <15") + MAST Pan-STARRS DR2 optical blends (<6") on clean Dyson stars."""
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
        ext_flg, nb_w, w3snr, w4snr, w_sep = None, None, None, None, None
        n_w_other_15 = 0
        other_w3_bright = False
        if len(df_w):
            cosd = max(math.cos(math.radians(dec)), 1e-6)
            seps = np.hypot((df_w["ra"].to_numpy(float) - ra) * cosd, df_w["dec"].to_numpy(float) - dec) * 3600.0
            df_w["sep"] = seps
            df_w = df_w.sort_values("sep").reset_index(drop=True)
            r0 = df_w.iloc[0]
            w_sep = round(float(r0["sep"]), 2)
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
            req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-interim151786/1.0"})
            with urllib.request.urlopen(req, timeout=20.0) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            if txt.strip() and "objID" in txt:
                df_p = pd.read_csv(io.StringIO(txt))
                if len(df_p):
                    cosd = max(math.cos(math.radians(dec)), 1e-6)
                    seps = np.hypot((df_p["raMean"].to_numpy(float) - ra) * cosd, df_p["decMean"].to_numpy(float) - dec) * 3600.0
                    # Exclude primary star (<1.0")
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

        nb = nb_map.get(sid, {})
        g_nb6 = nb.get("gaia_nb_6arcsec", 0)
        g_nb15 = nb.get("gaia_nb_15arcsec", 0)
        is_blended = bool(
            (ext_flg is not None and ext_flg > 0)
            or (nb_w is not None and nb_w > 1)
            or other_w3_bright
            or (g_nb6 > 0)
            or (ps1_nb_6 > 0)
        )
        verdict_dys = "wise_or_optical_blend" if is_blended else "clean_dyson_ir_excess"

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
            "ruwe": round(float(r["ruwe"]), 3) if pd.notna(r["ruwe"]) else None,
            "dpm_sigma": nb.get("dpm_sigma"),
            "dyson_audit_verdict": verdict_dys,
        })
    return pd.DataFrame(rows).sort_values(["dyson_audit_verdict", "significance"], ascending=[True, False]).reset_index(drop=True)


def verify_one_tess_planet(row: pd.Series, nb: Dict, ctoi_tics: set) -> Dict:
    sid = int(row["source_id"])
    ra = float(row["ra"])
    dec = float(row["dec"])
    p_gaia = float(row["period_d"])
    t0_gaia = float(row["t0_btjd"])
    dur_hr = float(row["dur_hr"])
    dur_d = dur_hr / 24.0
    dep_gaia = float(row["depth_frac"])
    span_g = float(row["dip_span_d"])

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
    df_lc = pd.DataFrame()
    sec_stats: List[Dict] = []
    source_prod = "none"

    if tic_id is not None:
        try:
            obs = Observations.query_criteria(
                coordinates=f"{ra} {dec}", radius="0.005 deg",
                obs_collection="HLSP", provenance_name="QLP",
            )
            if len(obs) > 0:
                prods = Observations.get_product_list(obs)
                fits_p = prods[
                    [str(fn).endswith(".fits") and f"{tic_id:016d}" in str(fn) for fn in prods["productFilename"]]
                ]
                if len(fits_p) > 0:
                    if len(fits_p) > 6:
                        fits_p = fits_p[:6]
                    man = Observations.download_products(fits_p, download_dir=str(FITS_DIR), mrp_only=False)
                    files = [str(p) for p in man["Local Path"] if str(p).endswith(".fits") and Path(str(p)).exists()]
                    if files:
                        df_lc, sec_stats = _load_qlp_sectors(files)
                        source_prod = "QLP"
        except Exception:
            pass

        if len(df_lc) == 0:
            try:
                obs_s = Observations.query_criteria(
                    coordinates=f"{ra} {dec}", radius="0.005 deg",
                    obs_collection="TESS", dataproduct_type="timeseries",
                )
                if len(obs_s) > 0:
                    prods_s = Observations.get_product_list(obs_s)
                    fits_s = prods_s[[str(fn).endswith("_lc.fits") for fn in prods_s["productFilename"]]]
                    if len(fits_s) > 0:
                        if len(fits_s) > 4:
                            fits_s = fits_s[:4]
                        man_s = Observations.download_products(fits_s, download_dir=str(FITS_DIR), mrp_only=False)
                        files_s = [str(p) for p in man_s["Local Path"] if str(p).endswith(".fits") and Path(str(p)).exists()]
                        if files_s:
                            df_lc, sec_stats = _load_spoc_sectors(files_s)
                            source_prod = "SPOC"
            except Exception:
                pass

    res: Dict = {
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
        "tess_prod": source_prod,
        "tess_n_sectors": len(sec_stats),
        "tess_n_pts": int(len(df_lc)),
        "tess_med_cdpp_ppm": round(float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats])), 0) if sec_stats else None,
    }

    if len(df_lc) < 50:
        res["tess_verdict"] = "no_tess_lc"
        res["tess_note"] = f"No TESS QLP/SPOC LC on MAST (TIC {tic_id}, T={res['tmag']})"
        return res

    t = df_lc["time"].to_numpy(float)
    f = df_lc["flux"].to_numpy(float)
    fe = df_lc["flux_err"].to_numpy(float)

    ev_exact = _eval_ephemeris(t, f, fe, p_gaia, t0_gaia, dur_d)
    p_lo = max(0.35, p_gaia - 0.04)
    p_hi = p_gaia + 0.04
    best_loc = {"snr": -99.0, "depth_ppm": 0.0, "period": p_gaia}
    for P_try in np.linspace(p_lo, p_hi, 81):
        ev = _eval_ephemeris(t, f, fe, float(P_try), t0_gaia, dur_d)
        if ev["snr"] > best_loc["snr"]:
            best_loc = {"snr": ev["snr"], "depth_ppm": ev["depth_ppm"], "period": round(float(P_try), 6)}

    # Blind BLS across [0.4, min(15, 0.5*span)]
    span_t = float(np.ptp(t))
    bls_p_max = min(15.0, max(2.0, 0.48 * span_t))
    p_grid = np.exp(np.linspace(math.log(0.40), math.log(bls_p_max), 2500))
    bls = BoxLeastSquares(t, f, dy=fe)
    pw = bls.power(p_grid, np.array([0.05, 0.09, 0.14]), objective="snr")
    bi = int(np.argmax(pw.power))
    blind_snr = float(pw.power[bi])
    blind_p = float(pw.period[bi])
    blind_t0 = float(pw.transit_time[bi])
    blind_dur = float(pw.duration[bi])
    blind_dep_ppm = float(pw.depth[bi] * 1e6)

    ev_blind = _eval_ephemeris(t, f, fe, blind_p, blind_t0, blind_dur)
    ev_sec = _eval_ephemeris(t, f, fe, blind_p, blind_t0 + 0.5 * blind_p, blind_dur)
    ev_2p = _eval_ephemeris(t, f, fe, 2.0 * blind_p, blind_t0, blind_dur)
    ev_2p_sec = _eval_ephemeris(t, f, fe, 2.0 * blind_p, blind_t0 + blind_p, blind_dur)

    # Check single transits
    s_tr = _scan_single_transits(t, f, fe, dur_d=max(dur_d, 0.08))
    max_single_snr = float(s_tr[0]["snr"]) if s_tr else 0.0

    # Expected SNR in TESS at Gaia depth (including contratio dilution)
    dil = 1.0 / (1.0 + (contratio if np.isfinite(contratio) else 0.0))
    exp_dep_ppm = dep_gaia * 1e6 * dil
    exp_snr = exp_dep_ppm / max(ev_exact["depth_err_ppm"], 1.0) if np.isfinite(ev_exact["depth_err_ppm"]) and ev_exact["depth_err_ppm"] > 0 else 0.0

    # Verdict logic
    if blind_snr >= 7.0 and blind_dep_ppm > 300:
        # Check if EB (deep secondary or >3% depth) or planet candidate
        has_sec = (ev_sec["snr"] >= 4.0 and ev_sec["depth_ppm"] >= 0.20 * blind_dep_ppm) or (
            ev_2p_sec["snr"] >= 5.0 and ev_2p_sec["depth_ppm"] >= 0.30 * ev_2p["depth_ppm"]
        )
        if has_sec or blind_dep_ppm >= 25000:
            verdict = "tess_eclipsing_binary"
            note = f"TESS blind BLS P={blind_p:.6f}d dep={blind_dep_ppm:.0f}ppm ({blind_snr:.1f}sig), sec={ev_sec['depth_ppm']:.0f}ppm ({ev_sec['snr']:.1f}sig)"
        else:
            verdict = "tess_candidate_needs_vetting"
            note = f"TESS blind BLS P={blind_p:.6f}d dep={blind_dep_ppm:.0f}ppm ({blind_snr:.1f}sig), sec={ev_sec['snr']:.1f}sig, contratio={res['contratio']}"
    elif ev_exact["snr"] >= 5.0 or best_loc["snr"] >= 6.0:
        verdict = "tess_ephemeris_signal_check"
        note = f"TESS exact={ev_exact['snr']:.1f}sig, loc={best_loc['snr']:.1f}sig at P={best_loc['period']}"
    elif exp_snr >= 4.0:
        verdict = "refuted_by_tess"
        note = f"Expected TESS SNR={exp_snr:.1f}sig at diluted {exp_dep_ppm:.0f}ppm; observed exact={ev_exact['snr']:.1f}sig, blind={blind_snr:.1f}sig"
    else:
        verdict = "inconclusive_tess_noise"
        note = f"TESS precision low (exp_snr={exp_snr:.1f}sig, CDPP={res['tess_med_cdpp_ppm']}ppm); exact={ev_exact['snr']:.1f}sig, blind={blind_snr:.1f}sig"

    res.update({
        "exact_dep_ppm": round(ev_exact["depth_ppm"], 0),
        "exact_snr": round(ev_exact["snr"], 2),
        "exp_tess_snr": round(exp_snr, 1),
        "loc_best_p": best_loc["period"],
        "loc_best_snr": round(best_loc["snr"], 2),
        "blind_p_d": round(blind_p, 6),
        "blind_dep_ppm": round(blind_dep_ppm, 0),
        "blind_snr": round(blind_snr, 2),
        "blind_sec_snr": round(ev_sec["snr"], 2),
        "max_single_snr": round(max_single_snr, 2),
        "tess_verdict": verdict,
        "tess_note": note,
    })
    return res


def main() -> None:
    t0 = time.time()
    u = pd.read_csv(AUDIT / "unexplained_forensic_490.csv")
    td_ep = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")

    pb = td_ep[td_ep["passes_33500_planet_bar"] == True].copy().reset_index(drop=True)
    orbs = u[(u["methods_flagged"].str.contains("astrometric_orbit")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy().reset_index(drop=True)
    dys = u[(u["methods_flagged"].str.contains("dyson_ir_excess")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy().reset_index(drop=True)

    print(f"[Verify] Shortlist pools: planet_bar={len(pb)}, clean_orbits={len(orbs)}, clean_dyson={len(dys)}", flush=True)

    # 1. ESA Gaia DR4 + DR3 + 60" neighbors for all 51 stars
    all51 = pd.concat([pb[["source_id", "ra", "dec", "phot_g_mean_mag"]], orbs[["source_id", "ra", "dec", "phot_g_mean_mag"]], dys[["source_id", "ra", "dec", "phot_g_mean_mag"]]], ignore_index=True).drop_duplicates("source_id")
    print(f"[1/4] Querying ESA Gaia DR4 extra + DR3 dPM + 60\" neighbors for {len(all51)} stars...", flush=True)
    nb_map = audit_gaia_dr4_and_neighbors(all51)
    print(f"      Done in {time.time()-t0:.1f}s", flush=True)

    # 2. Epoch-level orbit audit on 13 clean orbits
    print(f"[2/4] Auditing {len(orbs)} clean astrometric_orbit stars at epoch level...", flush=True)
    df_orb_aud = audit_clean_orbits(orbs, nb_map)
    df_orb_aud.to_csv(AUDIT / "clean_orbits_13_audit.csv", index=False)
    print("=== CLEAN ORBITS AUDIT ===")
    print(df_orb_aud[["source_id", "phot_g_mean_mag", "distance_pc", "significance", "period_d", "a0_au", "ruwe", "rv_rgof", "dpm_sigma", "al_rms_drop_pct", "max_visit_chi2_frac", "orbit_audit_verdict"]].to_string(index=False))

    # 3. Live IRSA AllWISE + MAST Pan-STARRS DR2 audit on 16 clean Dyson stars
    print(f"\n[3/4] Auditing {len(dys)} clean dyson_ir_excess stars (AllWISE + PS1 DR2 + Gaia 15\")...", flush=True)
    df_dys_aud = audit_clean_dyson(dys, nb_map)
    df_dys_aud.to_csv(AUDIT / "clean_dyson_16_audit.csv", index=False)
    print("=== CLEAN DYSON AUDIT ===")
    print(df_dys_aud[["source_id", "phot_g_mean_mag", "distance_pc", "b_deg", "significance", "ph_qual", "ext_flg", "allwise_nb", "other_w3_bright", "gaia_nb_6", "ps1_nb_6", "dpm_sigma", "dyson_audit_verdict"]].to_string(index=False))

    # 4. Archival MAST TESS QLP/SPOC verification on all 22 planet-bar candidates
    print(f"\n[4/4] Running MAST TESS QLP/SPOC verification on {len(pb)} planet-bar candidates...", flush=True)
    ctoi_tics = set()
    try:
        req = urllib.request.Request(EXOFOP_CTOI_URL, headers={"User-Agent": "gaia-dr4-interim151786/1.0"})
        with urllib.request.urlopen(req, timeout=20.0) as resp:
            df_ct = pd.read_csv(io.StringIO(resp.read().decode("utf-8", errors="replace")))
            if "TIC ID" in df_ct.columns:
                ctoi_tics = set(pd.to_numeric(df_ct["TIC ID"], errors="coerce").dropna().astype(int))
    except Exception:
        pass

    tess_rows = []
    for idx, row in pb.iterrows():
        sid = int(row["source_id"])
        tr = verify_one_tess_planet(row, nb_map.get(sid, {}), ctoi_tics)
        tess_rows.append(tr)
        print(f"  [TESS {idx+1:2d}/{len(pb)}] {sid} (TIC {tr['tic_id']}): {tr['tess_verdict']} | {tr['tess_note']}", flush=True)

    df_tess = pd.DataFrame(tess_rows)
    df_tess.to_csv(AUDIT / "tess_planet_bar_22_verification.csv", index=False)
    print("\n=== TESS PLANET-BAR VERIFICATION SUMMARY ===")
    print(df_tess["tess_verdict"].value_counts().to_dict())
    print(f"Total verification elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
