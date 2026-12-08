"""Server-side Gaia DR4 TAP/ADQL target selection, controls, VIM shortlist, and AllWISE cross-match.

Verified against live gaiadr4 TAP_SCHEMA on 8 Dec 2026:
- Deduplicates gaia_source on source_id (ESA Known Issue).
- Does NOT apply a hard RUWE exclusion (manuscript Sec. 3.2, Table 1, Appendix B).
- Explicitly tags the +0.75 mag binary CMD ridge separately to test twin-binary flagging.
- Includes all three dedicated control families (Sec. 8.1, Table 5):
  (a) negative quiet single controls,
  (b) astrophysical positive controls (nss_vim_fl, nss_acceleration_astro VIMA, nss_two_body_orbit,
      vari_flaring_star, vari_microlensing),
  (c) instrumental controls (high scan-angle harmonics in gaiadr4.spurious_signal).
- Cross-matches AllWISE W1-W4 via gaiadr4.dr3_neighbourhood -> gaiadr3.allwise_best_neighbour
  -> gaiadr1.allwise_original_valid (since gaiadr4.allwise_best_neighbour is not yet on ESA TAP).
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

from .config import PilotConfig


# Empirical FGK main-sequence ridge polynomial M_G_ms(BP-RP) for 0.50 <= BP-RP <= 1.65
# Anchored to Mamajek / Gaia DR3 MS (BP-RP=0.55->3.5, 0.82->4.67 G2V, 1.15->6.2, 1.50->7.5)
def main_sequence_mg(bp_rp: np.ndarray) -> np.ndarray:
    c = np.asarray(bp_rp, dtype=np.float64)
    return 1.05 + 4.95 * c - 0.55 * (c ** 2)


import io
import requests
from astropy.io.votable import parse_single_table

AIP_TAP_ASYNC_URL = "https://gaia.aip.de/tap/async"


def run_tap_async(adql: str, label: str = "query", mirror: str = "aip") -> pd.DataFrame:
    t0 = time.time()
    if mirror == "aip":
        sess = requests.Session()
        sess.headers["User-Agent"] = "gaia-dr4-scatterer-search/0.1.2-aip"
        r = sess.post(
            AIP_TAP_ASYNC_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql, "PHASE": "RUN"},
            timeout=120,
            allow_redirects=True,
        )
        r.raise_for_status()
        job_url = r.url.rstrip("/")
        while True:
            ph = sess.get(f"{job_url}/phase", timeout=120).text.strip()
            if ph == "COMPLETED":
                break
            if ph in ("ERROR", "ABORTED"):
                raise RuntimeError(f"AIP TAP job {job_url} ended in {ph}")
            time.sleep(1.5)
        res = sess.get(f"{job_url}/results/result", timeout=120)
        res.raise_for_status()
        tbl = parse_single_table(io.BytesIO(res.content)).to_table()
        df = tbl.to_pandas()
    else:
        job = Gaia.launch_job_async(adql, verbose=False)
        tbl = job.get_results()
        df = tbl.to_pandas()
    # Decode bytes columns cleanly
    for col in df.columns:
        if df[col].dtype == object and len(df) > 0 and isinstance(df[col].iloc[0], (bytes, bytearray)):
            df[col] = df[col].apply(lambda x: x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else x)
    print(f"[TAP:{mirror}:{label}] {len(df):,} rows in {time.time() - t0:.1f}s")
    return df


def query_vim_shortlist() -> pd.DataFrame:
    """Server-side population-level VIM shortlist across DR4 NSS tables (G=9-15, D<200 pc)."""
    queries = {
        "nss_vim_fl": """
            SELECT v.source_id, v.solution_type, 'nss_vim_fl' AS nss_table,
                   g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
                   g.parallax, g.parallax_over_error, g.ruwe,
                   g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
                   v.vim_d_ra, v.vim_d_dec, v.significance
            FROM gaiadr4.nss_vim_fl AS v
            JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
            WHERE g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
              AND g.parallax > 5.0
        """,
        "nss_vima": """
            SELECT a.source_id, a.solution_type, 'nss_acceleration_astro' AS nss_table,
                   g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
                   g.parallax, g.parallax_over_error, g.ruwe,
                   g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
                   a.significance
            FROM gaiadr4.nss_acceleration_astro AS a
            JOIN gaiadr4.gaia_source AS g ON a.source_id = g.source_id
            WHERE a.solution_type LIKE 'VIMA%'
              AND g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
              AND g.parallax > 5.0
        """,
        "nss_vima_supp": """
            SELECT a.source_id, a.solution_type, 'nss_acceleration_astro_supp' AS nss_table,
                   g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
                   g.parallax, g.parallax_over_error, g.ruwe,
                   g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
                   a.significance
            FROM gaiadr4.nss_acceleration_astro_supp AS a
            JOIN gaiadr4.gaia_source AS g ON a.source_id = g.source_id
            WHERE a.solution_type LIKE 'VIMA%'
              AND g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
              AND g.parallax > 5.0
        """,
        "nss_vimo": """
            SELECT o.source_id, o.solution_type, 'nss_two_body_orbit' AS nss_table,
                   g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
                   g.parallax, g.parallax_over_error, g.ruwe,
                   g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
                   o.significance, o.period
            FROM gaiadr4.nss_two_body_orbit AS o
            JOIN gaiadr4.gaia_source AS g ON o.source_id = g.source_id
            WHERE o.solution_type LIKE '%VIM%'
              AND g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
              AND g.parallax > 5.0
        """,
    }
    frames = []
    for name, q in queries.items():
        try:
            df = run_tap_async(q, name)
            if len(df) > 0:
                frames.append(df)
        except Exception as e:
            print(f"[TAP:{name}] warning: {e}")
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["source_id", "nss_table"])
    out["distance_pc"] = 1000.0 / out["parallax"]
    return out.reset_index(drop=True)


def query_positive_and_instrumental_controls(n_flaring: int = 100, n_microlens: int = 25, n_spurious: int = 150) -> pd.DataFrame:
    """Query positive astrophysical controls (flaring, microlensing) and scan-angle controls fast.

    Avoids 2B x 2B server-side joins by using small subqueries / gaia_source indexed columns.
    """
    frames = []

    # Flaring stars: fast single-table query on gaia_source variable classification
    q_flare = f"""
        SELECT TOP {n_flaring}
               g.source_id, 'pos_flaring' AS control_family,
               g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
               g.parallax, g.parallax_over_error, g.ruwe,
               g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
               g.ipd_gof_harmonic_amplitude, g.phot_variable_flag, g.phot_variable_best_class
        FROM gaiadr4.gaia_source AS g
        WHERE g.random_index < 900000000
          AND g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
          AND g.parallax > 5.0
          AND g.parallax_over_error > 10.0
          AND g.bp_rp BETWEEN 0.50 AND 1.80
          AND g.phot_variable_best_class = 'FLARE'
    """
    try:
        frames.append(run_tap_async(q_flare, "pos_flaring"))
    except Exception as e:
        print(f"[TAP:pos_flaring] warning: {e}")

    # Microlensing table has only 1,360 rows total -> fast join
    q_lens = f"""
        SELECT TOP {n_microlens}
               g.source_id, 'pos_microlens' AS control_family,
               g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
               g.parallax, g.parallax_over_error, g.ruwe,
               g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
               g.ipd_gof_harmonic_amplitude, g.phot_variable_flag, g.phot_variable_best_class
        FROM gaiadr4.vari_microlensing AS vm
        JOIN gaiadr4.gaia_source AS g ON vm.source_id = g.source_id
        WHERE g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
          AND g.parallax > 0.5
    """
    try:
        frames.append(run_tap_async(q_lens, "pos_microlens"))
    except Exception as e:
        print(f"[TAP:pos_microlens] warning: {e}")

    # High scan-angle harmonic instrumental controls (selected directly via ipd_gof_harmonic_amplitude
    # in gaia_source, then enriched with gaiadr4.spurious_signal via primary-key IN lookup)
    q_spur = f"""
        SELECT TOP {n_spurious}
               g.source_id, 'inst_scanangle' AS control_family,
               g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
               g.parallax, g.parallax_over_error, g.ruwe,
               g.radial_velocity, g.rv_assumed_sb2, g.external_apparent_grvs,
               g.ipd_gof_harmonic_amplitude, g.phot_variable_flag, g.phot_variable_best_class
        FROM gaiadr4.gaia_source AS g
        WHERE g.random_index < 800000000
          AND g.phot_g_mean_mag BETWEEN 9.0 AND 15.0
          AND g.parallax > 5.0
          AND g.parallax_over_error > 10.0
          AND g.bp_rp BETWEEN 0.50 AND 1.65
          AND g.ipd_gof_harmonic_amplitude > 0.15
    """
    try:
        frames.append(run_tap_async(q_spur, "inst_scanangle"))
    except Exception as e:
        print(f"[TAP:inst_scanangle] warning: {e}")

    valid = [f for f in frames if len(f) > 0]
    if not valid:
        return pd.DataFrame()
    out = pd.concat(valid, ignore_index=True)
    return out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)


def build_fgk_pool_adql(cfg: PilotConfig, max_pool: int = 40000) -> str:
    """Build fast single-table ADQL query on gaiadr4.gaia_source (no 2B x 2.8B join).

    Note: Does NOT apply a RUWE cut (manuscript Sec. 3.2 & Appendix B).
    Retains the +0.75 mag binary CMD ridge (Delta M_G down to -1.1 mag above single-star MS).
    Uses Gaia's uniform random_index < 600,000,000 (~30% all-sky unbiased slice).
    """
    return f"""
        SELECT TOP {max_pool}
               source_id, ra, dec, l, b,
               phot_g_mean_mag, bp_rp, phot_bp_mean_mag, phot_rp_mean_mag,
               parallax, parallax_error, parallax_over_error,
               pmra, pmdec, ruwe, astrometric_params,
               radial_velocity, radial_velocity_error,
               rv_assumed_sb2, fraction_double_lined, external_apparent_grvs,
               ipd_gof_harmonic_amplitude, ipd_frac_multi_peak,
               phot_variable_flag, phot_variable_best_class,
               teff, logg, mh, ebpminrp, blended,
               unreliable_astrometry, unreliable_g_photometry,
               random_index
        FROM gaiadr4.gaia_source
        WHERE random_index < 600000000
          AND phot_g_mean_mag BETWEEN {cfg.g_min} AND {cfg.g_max}
          AND parallax > {cfg.parallax_min_mas}
          AND parallax_over_error > {cfg.parallax_snr_min}
          AND bp_rp BETWEEN {cfg.bp_rp_min} AND {cfg.bp_rp_max}
          AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) BETWEEN 2.2 AND 8.8
    """.strip()


def enrich_flags_and_spurious(source_ids: List[int], chunk_size: int = 1000) -> pd.DataFrame:
    """Fast primary-key IN(...) enrichment from all_source_flags and spurious_signal."""
    frames: List[pd.DataFrame] = []
    for start in range(0, len(source_ids), chunk_size):
        chunk = source_ids[start : start + chunk_size]
        id_str = ",".join(str(int(s)) for s in chunk)
        q = f"""
            SELECT asf.source_id, asf.non_single_star,
                   asf.has_epoch_astrometry, asf.has_epoch_photometry,
                   sp.astro_scanangle_sig35, sp.phot_g_scanangle_sig24,
                   sp.astro_scanangle_ampl3, sp.astro_scanangle_ampl5
            FROM gaiadr4.all_source_flags AS asf
            LEFT JOIN gaiadr4.spurious_signal AS sp ON asf.source_id = sp.source_id
            WHERE asf.source_id IN ({id_str})
        """
        try:
            df_c = run_tap_async(q, f"flags_spur_{start}-{start+len(chunk)}")
            if len(df_c) > 0:
                frames.append(df_c)
        except Exception as e:
            print(f"[TAP:flags_spur_{start}] warning: {e}")
    if not frames:
        return pd.DataFrame(columns=["source_id", "non_single_star", "has_epoch_astrometry", "has_epoch_photometry"])
    return pd.concat(frames, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)


def stratify_pilot_sample(
    df_pool: pd.DataFrame,
    df_vim: pd.DataFrame,
    df_controls: pd.DataFrame,
    target_total: int = 5000,
    cfg: PilotConfig = PilotConfig(),
) -> Tuple[pd.DataFrame, Dict]:
    """Build exact stratified pilot sample of target_total stars including control families.

    Stratification axes: G magnitude x (BP-RP) x |b| x distance, with sky-region tile IDs
    (l_bin, b_bin) per Section 8.2 to prevent spatial calibration leakage.
    Explicitly retains & tags the +0.75 mag binary CMD ridge separately.
    """
    rng = np.random.default_rng(cfg.seed)
    df = df_pool.drop_duplicates(subset=["source_id"]).copy()
    df["distance_pc"] = 1000.0 / df["parallax"]
    df["m_g_abs"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"]) - 10.0
    df["m_g_ms_expected"] = main_sequence_mg(df["bp_rp"].to_numpy())
    # Delta M_G = M_G - M_G_ms (<0 means brighter than MS; binary ridge sits near -0.4 to -1.0)
    df["delta_mg_cmd"] = df["m_g_abs"] - df["m_g_ms_expected"]

    # Keep FGK main sequence + explicitly retained +0.75 mag binary ridge
    in_ms = (df["delta_mg_cmd"] >= -0.35) & (df["delta_mg_cmd"] <= 1.00)
    in_bin_ridge = (df["delta_mg_cmd"] >= -1.10) & (df["delta_mg_cmd"] < -0.35)
    df["cmd_band"] = np.where(in_ms, "fgk_ms", np.where(in_bin_ridge, "binary_ridge_075", "outside"))
    df = df[df["cmd_band"] != "outside"].copy()

    # Stratification labels
    df["g_bin"] = pd.cut(df["phot_g_mean_mag"], bins=cfg.g_bins, include_lowest=True).astype(str)
    df["c_bin"] = pd.cut(df["bp_rp"], bins=cfg.bprp_bins, include_lowest=True).astype(str)
    df["b_bin"] = pd.cut(np.abs(df["b"]), bins=cfg.abs_b_bins, include_lowest=True).astype(str)
    df["d_bin"] = pd.cut(df["distance_pc"], bins=cfg.dist_bins_pc, include_lowest=True).astype(str)
    df["stratum"] = df["g_bin"] + "|" + df["c_bin"] + "|" + df["b_bin"] + "|" + df["d_bin"]
    # Sky-region tile (12 lon x 6 lat = 72 sky regions for Sec. 8.2 spatial stratification)
    df["sky_tile"] = (
        "L" + np.floor(df["l"] / 30.0).astype(int).clip(0, 11).astype(str)
        + "_B" + np.floor((df["b"] + 90.0) / 30.0).astype(int).clip(0, 5).astype(str)
    )

    # 1. Include all DR4 VIM shortlist sources + positive/instrumental controls first
    selected_ids = set()
    parts: List[pd.DataFrame] = []

    if len(df_vim) > 0:
        v = df_vim.drop_duplicates(subset=["source_id"]).copy()
        v["role"] = "pos_vim_" + v["solution_type"].astype(str)
        v["cmd_band"] = "control_vim"
        v["stratum"] = "control_vim"
        v["sky_tile"] = "control"
        parts.append(v)
        selected_ids.update(v["source_id"].astype(int).tolist())

    if len(df_controls) > 0:
        c = df_controls[~df_controls["source_id"].isin(selected_ids)].drop_duplicates(subset=["source_id"]).copy()
        c["role"] = c["control_family"]
        c["distance_pc"] = 1000.0 / c["parallax"]
        c["cmd_band"] = "control"
        c["stratum"] = c["control_family"]
        c["sky_tile"] = "control"
        parts.append(c)
        selected_ids.update(c["source_id"].astype(int).tolist())

    # 2. Dedicated negative quiet single-star controls (300 stars spanning G=9-15)
    df_avail = df[~df["source_id"].isin(selected_ids)].copy()
    nss_ok = (df_avail["non_single_star"].fillna(0) == 0) if "non_single_star" in df_avail.columns else True
    quiet_mask = (
        (df_avail["ruwe"] < 1.15)
        & nss_ok
        & (df_avail["ipd_gof_harmonic_amplitude"].fillna(0) < 0.05)
        & (df_avail["cmd_band"] == "fgk_ms")
        & (~df_avail["blended"].fillna(False).astype(bool))
    )
    df_quiet = df_avail[quiet_mask]
    n_neg = min(300, len(df_quiet))
    if n_neg > 0:
        # Equal across G bins
        neg_idx = []
        per_g = max(1, n_neg // max(df_quiet["g_bin"].nunique(), 1))
        for _, grp in df_quiet.groupby("g_bin"):
            take = min(per_g, len(grp))
            neg_idx.extend(rng.choice(grp.index.to_numpy(), size=take, replace=False).tolist())
        neg_df = df_avail.loc[neg_idx].copy()
        neg_df["role"] = "neg_quiet_control"
        parts.append(neg_df)
        selected_ids.update(neg_df["source_id"].astype(int).tolist())

    # 3. Stratified main pilot draw filling remaining slots up to target_total
    df_rem = df[~df["source_id"].isin(selected_ids)].copy()
    n_need = max(0, target_total - len(selected_ids))
    strata_groups = list(df_rem.groupby("stratum"))
    n_strata = len(strata_groups)
    base_per_stratum = max(1, n_need // max(n_strata, 1))
    picked_idx: List[int] = []
    leftover_idx: List[int] = []

    for _, grp in strata_groups:
        idx = grp.index.to_numpy().copy()
        rng.shuffle(idx)
        take = min(base_per_stratum, len(idx))
        picked_idx.extend(idx[:take].tolist())
        if len(idx) > take:
            leftover_idx.extend(idx[take:].tolist())

    if len(picked_idx) < n_need and leftover_idx:
        rng.shuffle(leftover_idx)
        picked_idx.extend(leftover_idx[: n_need - len(picked_idx)])
    elif len(picked_idx) > n_need:
        rng.shuffle(picked_idx)
        picked_idx = picked_idx[:n_need]

    main_df = df_rem.loc[picked_idx].copy()
    main_df["role"] = np.where(main_df["cmd_band"] == "binary_ridge_075", "pilot_binary_ridge", "pilot_fgk_ms")
    parts.append(main_df)

    # Combine & shuffle batch order while preserving deterministic stratified mix in EVERY batch!
    # That way Batch 001 (and Smoke-100) spans all G bins, colours, distances, and all 3 control families!
    full = pd.concat(parts, ignore_index=True)
    full = full.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    perm = rng.permutation(len(full))
    full = full.iloc[perm].reset_index(drop=True)

    # Assign batch numbers (500 stars per batch -> batch-001 .. batch-010)
    full["batch_id"] = [f"batch-{(i // 500) + 1:03d}" for i in range(len(full))]
    full["in_smoke_100"] = False
    # Make smoke-100 a representative 100-star slice inside batch-001 (includes all roles!)
    smoke_idx: List[int] = []
    b1 = full[full["batch_id"] == "batch-001"]
    for role, grp in b1.groupby("role"):
        k = max(2, int(round(100 * len(grp) / len(b1))))
        smoke_idx.extend(grp.index[: min(k, len(grp))].tolist())
    # Top up or trim to exact 100 within batch-001
    b1_rest = [i for i in b1.index.tolist() if i not in set(smoke_idx)]
    if len(smoke_idx) < 100:
        smoke_idx.extend(b1_rest[: 100 - len(smoke_idx)])
    smoke_idx = smoke_idx[:100]
    full.loc[smoke_idx, "in_smoke_100"] = True

    summary = {
        "n_total": int(len(full)),
        "n_batches_500": int(full["batch_id"].nunique()),
        "n_smoke_100": int(full["in_smoke_100"].sum()),
        "role_counts": {str(k): int(v) for k, v in full["role"].value_counts().items()},
        "cmd_band_counts": {str(k): int(v) for k, v in full["cmd_band"].value_counts().items()},
        "n_ruwe_gt_1p4": int((full["ruwe"] > 1.4).sum()) if "ruwe" in full else 0,
        "g_mag_min_med_max": [
            float(full["phot_g_mean_mag"].min()),
            float(full["phot_g_mean_mag"].median()),
            float(full["phot_g_mean_mag"].max()),
        ],
    }
    return full, summary


def crossmatch_allwise_via_dr3(source_ids: List[int], chunk_size: int = 1000) -> pd.DataFrame:
    """Cross-match Gaia DR4 source_ids to AllWISE W1-W4 via DR3 neighbourhood & AllWISE tables.

    Uses chunked IN (...) queries on ESA TAP (fast, server-side, no user upload needed).
    """
    frames: List[pd.DataFrame] = []
    for start in range(0, len(source_ids), chunk_size):
        chunk = source_ids[start : start + chunk_size]
        id_str = ",".join(str(int(s)) for s in chunk)
        q = f"""
            SELECT n.source_id AS source_id,
                   abn.original_ext_source_id AS allwise_designation,
                   abn.angular_distance AS wise_sep_arcsec,
                   aw.w1mpro, aw.w1mpro_error,
                   aw.w2mpro, aw.w2mpro_error,
                   aw.w3mpro, aw.w3mpro_error,
                   aw.w4mpro, aw.w4mpro_error,
                   aw.ph_qual, aw.cc_flags
            FROM gaiadr4.dr3_neighbourhood AS n
            JOIN gaiadr3.allwise_best_neighbour AS abn ON n.dr3_source_id = abn.source_id
            JOIN gaiadr1.allwise_original_valid AS aw ON abn.allwise_oid = aw.allwise_oid
            WHERE n.source_id IN ({id_str})
              AND n.angular_distance < 200.0
        """
        try:
            df_c = run_tap_async(q, f"allwise_{start}-{start+len(chunk)}")
            if len(df_c) > 0:
                frames.append(df_c)
        except Exception as e:
            print(f"[TAP:allwise_{start}] error: {e}")
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    # Keep closest match per dr4 source_id
    out = out.sort_values("wise_sep_arcsec").drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    return out
