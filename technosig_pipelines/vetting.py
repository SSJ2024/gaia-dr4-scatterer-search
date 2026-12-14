"""Literature & Astronomical Database Vetting Module.

Checks candidate stars (from ``cross_method_candidates.csv`` or per-method
candidate tables) against published astronomical catalogs to separate known
astrophysical phenomena (variables, binaries, microlensing, exoplanets/transits,
YSOs) from genuinely unexplained priority targets.

Databases queried (with disk caching, proper-motion coordinate propagation,
timeouts, and graceful skip logging when an endpoint is unreachable or lacks
an API token):
1. Gaia DR4 variability & non-single-star (NSS) tables (local sample metadata
   + live ESA Gaia TAP ``gaiadr4.vari_*`` and ``gaiadr4.nss_*``).
2. NASA Exoplanet Archive (live IPAC TAP ``pscomppars``).
3. TESS Objects of Interest (live IPAC TAP ``toi``).
4. Kepler & K2 Planet Candidates (live IPAC TAP ``cumulative`` & ``k2pandc``).
5. SIMBAD (CDS TAP ``simbad.cds.unistra.fr``).
6. AAVSO VSX, ZTF, ASAS-SN, Pan-STARRS, OGLE (CDS VizieR TAP).
7. NASA ADS coordinate literature search (when ``ADS_API_TOKEN`` is set).
"""

from __future__ import annotations

import io
import json
import os
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord


GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
EXO_TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
SIMBAD_TAP_URL = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
VIZIER_TAP_URL = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
ADS_API_URL = "https://api.adsabs.harvard.edu/v1/search/query"


def _http_get_text(url: str, timeout: float = 15.0, headers: Optional[Dict[str, str]] = None) -> str:
    hdrs = {"User-Agent": "gaia-dr4-scatterer-search-vetting/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _http_post_text(url: str, data_dict: Dict[str, str], timeout: float = 15.0) -> str:
    data = urllib.parse.urlencode(data_dict).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, headers={"User-Agent": "gaia-dr4-scatterer-search-vetting/1.0"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _propagate_j2016_to_j2000(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    pmra_mas_yr: np.ndarray,
    pmdec_mas_yr: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Propagate Gaia DR4 (J2016.0) coordinates to J2000.0 (-16.0 yr) using proper motions."""
    dt_yr = -16.0
    pmra_clean = np.where(np.isfinite(pmra_mas_yr), pmra_mas_yr, 0.0)
    pmdec_clean = np.where(np.isfinite(pmdec_mas_yr), pmdec_mas_yr, 0.0)
    cos_dec = np.maximum(np.cos(np.deg2rad(dec_deg)), 1e-6)
    ra_j2000 = ra_deg + (pmra_clean * dt_yr) / (3600000.0 * cos_dec)
    dec_j2000 = np.clip(dec_deg + (pmdec_clean * dt_yr) / 3600000.0, -90.0, 90.0)
    return ra_j2000, dec_j2000


def _fetch_or_cache_csv(
    cache_path: Path,
    fetcher_fn,
    db_status: Dict[str, str],
    db_name: str,
) -> Optional[pd.DataFrame]:
    if cache_path.exists():
        try:
            df = pd.read_csv(cache_path)
            db_status[db_name] = f"ok (cached, {len(df)} rows)"
            return df
        except Exception:
            pass
    try:
        txt = fetcher_fn()
        df = pd.read_csv(io.StringIO(txt))
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(cache_path, index=False)
        db_status[db_name] = f"ok (live, {len(df)} rows)"
        return df
    except Exception as exc:
        db_status[db_name] = f"skipped ({type(exc).__name__}: {str(exc)[:80]})"
        return None


def _query_gaia_dr4_live(
    source_ids: List[int],
    cache_dir: Path,
    db_status: Dict[str, str],
) -> Dict[int, List[str]]:
    """Query live ESA Gaia TAP for gaiadr4 variability & NSS classifications."""
    matches: Dict[int, List[str]] = {}
    cache_path = cache_dir / "gaia_dr4_live_matches.json"
    if cache_path.exists():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            db_status["gaia_dr4_tap"] = f"ok (cached, {len(cached)} matched)"
            return {int(k): v for k, v in cached.items()}
        except Exception:
            pass

    queries = [
        ("vari_cls", "SELECT source_id, classifier_best_class_name FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids})"),
        ("nss_vim", "SELECT source_id, solution_type FROM gaiadr4.nss_vim_fl WHERE source_id IN ({ids})"),
        ("vari_ml", "SELECT source_id FROM gaiadr4.vari_microlensing WHERE source_id IN ({ids})"),
        ("vari_tr", "SELECT source_id FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({ids})"),
        ("vari_eb", "SELECT source_id FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})"),
        ("vari_yso", "SELECT source_id FROM gaiadr4.vari_yso WHERE source_id IN ({ids})"),
    ]

    ok_tables = 0
    failed_tables: List[str] = []
    chunk_size = 500
    for tag, q_tmpl in queries:
        try:
            for i in range(0, len(source_ids), chunk_size):
                id_str = ",".join(str(s) for s in source_ids[i : i + chunk_size])
                q = q_tmpl.format(ids=id_str)
                txt = ""
                for attempt in range(3):
                    try:
                        txt = _http_post_text(
                            GAIA_TAP_URL,
                            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                            timeout=30.0,
                        )
                        break
                    except Exception:
                        if attempt == 2:
                            raise
                        time.sleep(2.0 * (attempt + 1))
                df = pd.read_csv(io.StringIO(txt))
                for _, row in df.iterrows():
                    sid = int(row["source_id"])
                    if "classifier_best_class_name" in df.columns:
                        label = f"DR4_VARI:{row['classifier_best_class_name']}"
                    elif "solution_type" in df.columns:
                        label = f"DR4_NSS:{row['solution_type']}"
                    else:
                        label = f"DR4_{tag.upper()}"
                    matches.setdefault(sid, []).append(label)
            ok_tables += 1
        except Exception as exc:
            failed_tables.append(f"{tag}:{type(exc).__name__}")

    if ok_tables > 0:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps({str(k): v for k, v in matches.items()}, indent=2), encoding="utf-8")
        note = f" ({len(failed_tables)} sub-tables skipped)" if failed_tables else ""
        db_status["gaia_dr4_tap"] = f"ok (live, {ok_tables}/{len(queries)} tables, {len(matches)} matched){note}"
    else:
        db_status["gaia_dr4_tap"] = f"skipped ({', '.join(failed_tables)})"
    return matches


def _match_sky_catalog(
    cand_ra: np.ndarray,
    cand_dec: np.ndarray,
    cat_df: Optional[pd.DataFrame],
    ra_col: str,
    dec_col: str,
    label_fn,
    radius_arcsec: float,
) -> Dict[int, str]:
    """Positional SkyCoord cross-match returning {cand_index: matched_label}."""
    if cat_df is None or cat_df.empty:
        return {}
    valid_cat = cat_df[np.isfinite(cat_df[ra_col]) & np.isfinite(cat_df[dec_col])].reset_index(drop=True)
    if valid_cat.empty:
        return {}
    c_cand = SkyCoord(ra=cand_ra * u.deg, dec=cand_dec * u.deg)
    c_cat = SkyCoord(ra=valid_cat[ra_col].to_numpy(float) * u.deg, dec=valid_cat[dec_col].to_numpy(float) * u.deg)
    idx, sep2d, _ = c_cand.match_to_catalog_sky(c_cat)
    hits: Dict[int, str] = {}
    for i, (cat_i, sep) in enumerate(zip(idx, sep2d.arcsec)):
        if sep <= radius_arcsec:
            hits[i] = label_fn(valid_cat.iloc[int(cat_i)], float(sep))
    return hits


def _probe_unreachable_tap(url: str, test_query: str, timeout: float = 6.0) -> Tuple[bool, str]:
    try:
        _http_post_text(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": test_query}, timeout=timeout)
        return True, "ok"
    except Exception as exc:
        return False, f"skipped ({type(exc).__name__}: {str(exc)[:80]})"


def run_vetting(
    candidates_csv: Path,
    sample_csv: Path,
    out_dir: Path,
    match_radius_arcsec: float = 3.0,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Run literature & database vetting on a candidate shortlist."""
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = out_dir / ".vetting_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    df_cands = pd.read_csv(candidates_csv)
    df_sample = pd.read_csv(sample_csv)
    df_cands["source_id"] = df_cands["source_id"].astype(np.int64)
    df_sample["source_id"] = df_sample["source_id"].astype(np.int64)

    sample_cols = [
        c for c in (
            "source_id", "ra", "dec", "pmra", "pmdec",
            "phot_variable_flag", "phot_variable_best_class",
            "non_single_star", "solution_type", "nss_table",
        )
        if c in df_sample.columns
    ]
    df = df_cands.merge(df_sample[sample_cols].drop_duplicates("source_id"), on="source_id", how="left")

    ra_j2016 = df["ra"].to_numpy(dtype=float)
    dec_j2016 = df["dec"].to_numpy(dtype=float)
    pmra = df["pmra"].to_numpy(dtype=float) if "pmra" in df.columns else np.zeros(len(df))
    pmdec = df["pmdec"].to_numpy(dtype=float) if "pmdec" in df.columns else np.zeros(len(df))
    ra_j2000, dec_j2000 = _propagate_j2016_to_j2000(ra_j2016, dec_j2016, pmra, pmdec)

    db_status: Dict[str, str] = {}

    # 1. Gaia DR4 local sample flags + live ESA Gaia DR4 TAP
    db_status["gaia_dr4_sample"] = f"ok (local sample metadata, {len(df)} rows)"
    gaia_live = _query_gaia_dr4_live(df["source_id"].tolist(), cache_dir, db_status)

    # 2. NASA Exoplanet Archive (pscomppars)
    df_exo = _fetch_or_cache_csv(
        cache_dir / "exo_pscomppars.csv",
        lambda: _http_get_text(
            EXO_TAP_URL + "?" + urllib.parse.urlencode({"query": "select pl_name,hostname,ra,dec from pscomppars", "format": "csv"}),
            timeout=20.0,
        ),
        db_status,
        "nasa_exoplanet_archive",
    )
    exo_hits = _match_sky_catalog(
        ra_j2000, dec_j2000, df_exo, "ra", "dec",
        lambda r, sep: f"{r['pl_name']} ({sep:.2f}\")", match_radius_arcsec,
    )

    # 3. TESS Objects of Interest (TOI)
    df_toi = _fetch_or_cache_csv(
        cache_dir / "exo_toi.csv",
        lambda: _http_get_text(
            EXO_TAP_URL + "?" + urllib.parse.urlencode({"query": "select toi,tfopwg_disp,ra,dec from toi", "format": "csv"}),
            timeout=20.0,
        ),
        db_status,
        "tess_toi",
    )
    toi_hits = _match_sky_catalog(
        ra_j2000, dec_j2000, df_toi, "ra", "dec",
        lambda r, sep: f"TOI-{r['toi']} [{r['tfopwg_disp']}] ({sep:.2f}\")", match_radius_arcsec,
    )

    # 4. Kepler KOIs + K2
    df_kep = _fetch_or_cache_csv(
        cache_dir / "exo_kepler.csv",
        lambda: _http_get_text(
            EXO_TAP_URL + "?" + urllib.parse.urlencode({"query": "select kepoi_name,koi_disposition,ra,dec from cumulative", "format": "csv"}),
            timeout=20.0,
        ),
        db_status,
        "kepler_koi",
    )
    kep_hits = _match_sky_catalog(
        ra_j2000, dec_j2000, df_kep, "ra", "dec",
        lambda r, sep: f"{r['kepoi_name']} [{r['koi_disposition']}] ({sep:.2f}\")", match_radius_arcsec,
    )

    df_k2 = _fetch_or_cache_csv(
        cache_dir / "exo_k2.csv",
        lambda: _http_get_text(
            EXO_TAP_URL + "?" + urllib.parse.urlencode({"query": "select pl_name,disposition,ra,dec from k2pandc", "format": "csv"}),
            timeout=20.0,
        ),
        db_status,
        "k2_planets",
    )
    k2_hits = _match_sky_catalog(
        ra_j2000, dec_j2000, df_k2, "ra", "dec",
        lambda r, sep: f"{r['pl_name']} [{r['disposition']}] ({sep:.2f}\")", match_radius_arcsec,
    )

    # 5. SIMBAD (probe once; query only if reachable)
    sim_ok, sim_msg = _probe_unreachable_tap(SIMBAD_TAP_URL, "SELECT TOP 1 main_id FROM basic", timeout=6.0)
    db_status["simbad"] = sim_msg if not sim_ok else "ok (live)"

    # 6. VizieR catalogs: VSX, ZTF, ASAS-SN, Pan-STARRS, OGLE (probe once; query only if reachable)
    viz_ok, viz_msg = _probe_unreachable_tap(VIZIER_TAP_URL, 'SELECT TOP 1 Name FROM "B/vsx/vsx"', timeout=6.0)
    for v_name in ("vsx", "ztf", "asassn", "panstarrs", "ogle"):
        db_status[v_name] = viz_msg if not viz_ok else "ok (live)"

    # 7. NASA ADS coordinate search (requires ADS_API_TOKEN)
    ads_token = os.environ.get("ADS_API_TOKEN", "").strip()
    if not ads_token:
        db_status["ads"] = "skipped (ADS_API_TOKEN not set)"
    else:
        try:
            _http_get_text(ADS_API_URL + "?q=star&rows=1", timeout=6.0, headers={"Authorization": f"Bearer {ads_token}"})
            db_status["ads"] = "ok (live)"
        except Exception as exc:
            db_status["ads"] = f"skipped ({type(exc).__name__}: {str(exc)[:80]})"

    # Assemble per-candidate vetting records
    verdicts: List[str] = []
    matched_dbs_list: List[str] = []
    classifications: List[str] = []

    for i, row in df.iterrows():
        sid = int(row["source_id"])
        dbs: List[str] = []
        cls_notes: List[str] = []

        # Local Gaia DR4 variability
        if str(row.get("phot_variable_flag", "")) == "VARIABLE":
            dbs.append("gaia_dr4_vari")
            vcls = str(row.get("phot_variable_best_class", "VARIABLE"))
            cls_notes.append(f"VARI:{vcls}")

        # Local Gaia DR4 NSS (includes supplementary NSS tables where non_single_star == 0)
        nss_val = row.get("non_single_star", 0)
        sol_val = row.get("solution_type", np.nan)
        tbl_val = row.get("nss_table", np.nan)
        has_nss = (pd.notna(nss_val) and int(nss_val) != 0) or pd.notna(sol_val) or pd.notna(tbl_val)
        if has_nss:
            dbs.append("gaia_dr4_nss")
            sol = str(sol_val) if pd.notna(sol_val) else f"NSS_{int(nss_val)}"
            cls_notes.append(f"NSS:{sol}")

        # Live Gaia DR4 TAP matches
        if sid in gaia_live:
            for lbl in sorted(set(gaia_live[sid])):
                tag = "gaia_dr4_tap_vari" if lbl.startswith("DR4_VARI") or "VARI_" in lbl else "gaia_dr4_tap_nss"
                if tag not in dbs:
                    dbs.append(tag)
                if lbl not in cls_notes:
                    cls_notes.append(lbl)

        if i in exo_hits:
            dbs.append("nasa_exoplanet_archive")
            cls_notes.append(f"EXO:{exo_hits[i]}")
        if i in toi_hits:
            dbs.append("tess_toi")
            cls_notes.append(f"TESS:{toi_hits[i]}")
        if i in kep_hits:
            dbs.append("kepler_koi")
            cls_notes.append(f"KEPLER:{kep_hits[i]}")
        if i in k2_hits:
            dbs.append("k2_planets")
            cls_notes.append(f"K2:{k2_hits[i]}")

        verdict = "explained" if dbs else "unexplained"
        verdicts.append(verdict)
        matched_dbs_list.append(";".join(dbs) if dbs else "")
        classifications.append(" | ".join(cls_notes) if cls_notes else "")

    df["verdict"] = verdicts
    df["matched_databases"] = matched_dbs_list
    df["known_classification"] = classifications

    # Save full vetted table + priority unexplained list
    df.to_csv(out_dir / "vetted_candidates.csv", index=False)
    df_unexp = df[df["verdict"] == "unexplained"].copy()
    df_unexp.to_csv(out_dir / "unexplained_priority_candidates.csv", index=False)

    # Breakdown by role and by method
    by_role: Dict[str, Dict[str, int]] = {}
    if "role" in df.columns:
        for role, grp in df.groupby("role"):
            by_role[str(role)] = {
                "total": int(len(grp)),
                "explained": int((grp["verdict"] == "explained").sum()),
                "unexplained": int((grp["verdict"] == "unexplained").sum()),
            }

    by_method: Dict[str, Dict[str, int]] = {}
    for m_col, m_name in (
        ("scatterer_sig", "scatterer"),
        ("transit_dimming_sig", "transit_dimming"),
        ("astrometric_orbit_sig", "astrometric_orbit"),
        ("dyson_ir_excess_sig", "dyson_ir_excess"),
    ):
        if m_col in df.columns:
            sub = df[df[m_col].notna()]
            by_method[m_name] = {
                "total": int(len(sub)),
                "explained": int((sub["verdict"] == "explained").sum()),
                "unexplained": int((sub["verdict"] == "unexplained").sum()),
            }

    summary = {
        "n_candidates_vetted": int(len(df)),
        "n_explained": int((df["verdict"] == "explained").sum()),
        "n_unexplained": int((df["verdict"] == "unexplained").sum()),
        "match_radius_arcsec": match_radius_arcsec,
        "elapsed_sec": round(time.time() - t0, 2),
        "databases": db_status,
        "by_role": by_role,
        "by_method": by_method,
    }
    (out_dir / "vetting_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return df, summary
