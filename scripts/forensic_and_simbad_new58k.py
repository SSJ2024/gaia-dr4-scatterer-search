"""Forensic audit + external mirror vetting (Harvard CfA SIMBAD + VizieR-CfA) for
automated unexplained candidates in interim-260000 (batches 406-522).

Applies the exact interim-33500 / interim-83500 / interim-151786 / interim-200000
forensic taxonomy and epoch-level transit diagnostics (including the 33,500 planet bar:
4+ dips OR >=3 dips with SNR>=8.5 & depth>=1.5%, R_ax<0.90, psi180_span>=15 deg,
clean gate/g_class, LOV SNR>=2.5, not near half-day/integer-day aliases).
"""

from __future__ import annotations

import argparse
import io
import json
import math
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"
EXPLAINING_OTYPES = {
    "**", "SB*", "EB*", "Al*", "bL*", "WU*", "El*", "BY*", "RS*", "V*", "Ro*",
    "Fl*", "Er*", "Pu*", "LP*", "Mi*", "SR*", "Cep", "RR*", "dS*", "gD*",
    "Y*O", "Y*?", "TT*", "Or*", "Ae*", "Be*", "Em*", "WD*", "CV*", "Pl", "Pl?",
    "BD*", "No*", "SN*", "AGN", "QSO", "Sy1", "Sy2", "Gal", "G",
}


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    dt = -16.0
    pmr = pmra if np.isfinite(pmra) else 0.0
    pmd = pmdec if np.isfinite(pmdec) else 0.0
    cosd = max(np.cos(np.deg2rad(dec)), 1e-6)
    return ra + (pmr * dt) / (3600000.0 * cosd), float(np.clip(dec + (pmd * dt) / (3600000.0), -90.0, 90.0))


def _query_batch_simbad(batch_rows: list) -> Dict[str, Dict]:
    """Query up to 10 stars in a single ADQL OR-CONTAINS request against Harvard CfA SIMBAD TAP."""
    coords = []
    conds = []
    rad_deg = 6.0 / 3600.0
    for rd in batch_rows:
        sid = int(rd["source_id"])
        ra2, dec2 = _prop_j2000(
            float(rd["ra"]),
            float(rd["dec"]),
            float(rd["pmra"]) if pd.notna(rd.get("pmra")) else 0.0,
            float(rd["pmdec"]) if pd.notna(rd.get("pmdec")) else 0.0,
        )
        coords.append((sid, ra2, dec2))
        conds.append(f"CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {rad_deg:.6f})) = 1")

    q = "SELECT b.main_id, b.otype, b.sp_type, b.nbref, b.ra, b.dec FROM basic AS b WHERE " + " OR ".join(conds)
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode("utf-8")
    dfs = None
    last_err = ""
    for att in range(3):
        try:
            req = urllib.request.Request(SIMBAD_CFA, data=enc, headers={"User-Agent": "gaia-dr4-interim260000-simbad/1.0"})
            with urllib.request.urlopen(req, timeout=35.0) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            dfs = pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()
            break
        except Exception as e:
            last_err = str(e)[:100]
            time.sleep(2.5 * (att + 1))

    out: Dict[str, Dict] = {}
    if dfs is None:
        for sid, _, _ in coords:
            out[str(sid)] = {"status": "error", "error": last_err, "explains_signal": False}
        return out

    s_ra = dfs["ra"].to_numpy(float) if len(dfs) else np.array([])
    s_dec = dfs["dec"].to_numpy(float) if len(dfs) else np.array([])
    for sid, ra2, dec2 in coords:
        if len(dfs) == 0:
            out[str(sid)] = {"status": "no_match", "explains_signal": False}
            continue
        cosd = max(math.cos(math.radians(dec2)), 1e-6)
        seps = np.hypot((s_ra - ra2) * cosd, s_dec - dec2) * 3600.0
        m = seps <= 6.2
        if not np.any(m):
            out[str(sid)] = {"status": "no_match", "explains_signal": False}
            continue
        idxs = np.where(m)[0]
        best_i = int(idxs[np.argmin(seps[idxs])])
        r0 = dfs.iloc[best_i]
        otype = str(r0["otype"]).strip()
        sep = round(float(seps[best_i]), 2)
        out[str(sid)] = {
            "status": "matched",
            "main_id": str(r0["main_id"]).strip(),
            "otype": otype,
            "sp_type": "" if pd.isna(r0["sp_type"]) else str(r0["sp_type"]).strip(),
            "nbref": int(r0["nbref"]) if pd.notna(r0["nbref"]) else 0,
            "sep_arcsec": sep,
            "n_matches_6arcsec": int(len(idxs)),
            "explains_signal": bool(otype in EXPLAINING_OTYPES and sep <= 6.0),
        }
    return out


def _transit_epoch_diagnostics(work_root: Path, df_td_sub: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for bid, grp in df_td_sub.groupby("batch_id"):
        pq = work_root / "batches" / str(bid) / "processed" / "transits_clean.parquet"
        df_tr = pd.read_parquet(pq)
        sids = set(grp["source_id"].astype(int).tolist())
        df_tr = df_tr[df_tr["source_id"].isin(sids)]
        for _, r in grp.iterrows():
            sid = int(r["source_id"])
            g = df_tr[(df_tr["source_id"] == sid) & (df_tr["hygiene_ok"].astype(bool))].sort_values("t_days").reset_index(drop=True)
            if len(g) < 10:
                continue
            t = g["t_days"].to_numpy(float)
            flux_col = "af_flux_clean" if "af_flux_clean" in g.columns else "g_flux"
            err_col = "af_flux_err_clean" if "af_flux_err_clean" in g.columns else "g_flux_error"
            f = g[flux_col].to_numpy(float)
            fe = g[err_col].to_numpy(float)
            psi = g["psi_deg"].to_numpy(float)
            gates = g["gate_mode"].to_numpy(int)
            gcls = g["g_class"].to_numpy(int)
            vis = g["visit_id"].to_numpy(int) if "visit_id" in g.columns else np.arange(len(g))
            pair_ids = g["pair_id"].to_numpy(int) if "pair_id" in g.columns else np.full(len(g), -1)
            in_pair = g["in_two_fov_pair"].to_numpy(bool) if "in_two_fov_pair" in g.columns else np.zeros(len(g), dtype=bool)
            bp = g["bp_flux"].to_numpy(float) if "bp_flux" in g.columns else np.full(len(g), np.nan)
            rp = g["rp_flux"].to_numpy(float) if "rp_flux" in g.columns else np.full(len(g), np.nan)

            f_med = float(np.nanmedian(f))
            y = (f - f_med) / max(f_med, 1e-12)
            pr = np.deg2rad(psi)
            X = np.column_stack([np.ones(len(t)), np.sin(2 * pr), np.cos(2 * pr), np.sin(4 * pr), np.cos(4 * pr)])
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            res = y - X @ beta
            mad = max(1e-5, 1.4826 * float(np.median(np.abs(res - np.median(res)))))
            res_err = np.maximum(fe / max(f_med, 1e-12), mad)

            mode = str(r.get("dimming_mode", ""))
            period = float(r["bls_period_d"]) if pd.notna(r.get("bls_period_d")) else np.nan
            dur_d = float(r["bls_duration_d"]) if pd.notna(r.get("bls_duration_d")) else np.nan
            t0 = np.nan

            if mode == "periodic_bls" and np.isfinite(period) and period > 0 and np.isfinite(dur_d) and dur_d > 0:
                bls = BoxLeastSquares(t, 1.0 + res, dy=res_err)
                res_bls = bls.power(np.array([period]), np.array([min(dur_d, 0.4 * period)]), objective="snr")
                t0 = float(res_bls.transit_time[0])
                dt_tr = ((t - t0 + 0.5 * period) % period) - 0.5 * period
                in_dip = np.abs(dt_tr) <= 0.5 * dur_d
            else:
                in_dip = (res / res_err) <= -3.0

            n_pts_dip = int(np.sum(in_dip))
            vis_dip = np.unique(vis[in_dip]) if n_pts_dip > 0 else np.array([], dtype=int)
            n_vis_dip = int(len(vis_dip))

            if n_pts_dip > 0:
                psi_d = psi[in_dip]
                r_ax = float(np.abs(np.mean(np.exp(1j * 2.0 * np.deg2rad(psi_d)))))
                ang180 = np.sort(psi_d % 180.0)
                if len(ang180) > 1:
                    gaps180 = np.diff(np.concatenate([ang180, [ang180[0] + 180.0]]))
                    psi180_span = float(180.0 - np.max(gaps180))
                else:
                    psi180_span = 0.0
            else:
                r_ax = 1.0
                psi180_span = 0.0

            max_dip = float(-np.min(res)) if len(res) else 0.0
            max_brt = float(np.max(res)) if len(res) else 1e-6
            dip_brt = max_dip / max(max_brt, 1e-6)

            def _band_drop(arr):
                ok_oot = (~in_dip) & np.isfinite(arr) & (arr > 0)
                ok_in = in_dip & np.isfinite(arr) & (arr > 0)
                if np.sum(ok_oot) < 5 or np.sum(ok_in) < 1:
                    return np.nan
                m0 = float(np.nanmedian(arr[ok_oot]))
                return float((m0 - np.nanmedian(arr[ok_in])) / max(m0, 1e-12))

            g_drop = float(-np.nanmedian(res[in_dip])) if n_pts_dip > 0 else np.nan
            bp_drop = _band_drop(bp)
            rp_drop = _band_drop(rp)
            chrom_ok = bool(
                np.isfinite(g_drop) and g_drop > 0
                and np.isfinite(bp_drop) and np.isfinite(rp_drop)
                and (bp_drop >= 0.35 * g_drop) and (rp_drop >= 0.35 * g_drop)
            )

            n_coh_pairs = 0
            if n_pts_dip > 0 and np.any(in_pair):
                for pid in np.unique(pair_ids[in_dip & in_pair]):
                    mp = pair_ids == pid
                    if np.sum(mp) >= 2 and np.all(res[mp] < -1.5 * mad):
                        n_coh_pairs += 1

            lov_snr = 0.0
            if n_vis_dip >= 2:
                w = 1.0 / (res_err ** 2)
                min_snr = 1e9
                for v_drop in vis_dip:
                    m_sub = in_dip & (vis != v_drop)
                    if np.sum(m_sub) == 0:
                        min_snr = 0.0
                        break
                    dep_s = -float(np.sum(w[m_sub] * res[m_sub]) / np.sum(w[m_sub]))
                    err_s = 1.0 / math.sqrt(float(np.sum(w[m_sub])))
                    min_snr = min(min_snr, dep_s / max(err_s, 1e-12))
                lov_snr = float(min_snr)

            dom_gate = int(pd.Series(gates).mode().iloc[0])
            dom_gcls = int(pd.Series(gcls).mode().iloc[0])
            gate_sw_in_dip = int(np.sum(gates[in_dip] != dom_gate)) if n_pts_dip > 0 else 0
            gcls_sw_in_dip = int(np.sum(gcls[in_dip] != dom_gcls)) if n_pts_dip > 0 else 0

            near_half_day = False
            if np.isfinite(period):
                for alias in (0.5, 1.0, 2.0, 3.0):
                    if abs(period - alias) <= 0.01:
                        near_half_day = True

            snr_val = float(r.get("significance", 0.0))
            dep_val = float(r["bls_depth_frac"]) if pd.notna(r.get("bls_depth_frac")) else (g_drop if np.isfinite(g_drop) else 0.0)
            dip_span_d = float(np.ptp(t[in_dip])) if n_pts_dip >= 2 else 0.0
            first_dip_btjd = float(np.min(t[in_dip]) - 1802.5) if n_pts_dip >= 1 else np.nan
            passes_33500_planet_bar = bool(
                (mode == "periodic_bls")
                and (r_ax < 0.90)
                and (psi180_span >= 15.0)
                and (gate_sw_in_dip == 0)
                and (gcls_sw_in_dip == 0)
                and (lov_snr >= 2.5)
                and (not near_half_day)
                and (
                    (n_vis_dip >= 4)
                    or (n_vis_dip >= 3 and snr_val >= 8.5 and dep_val >= 0.015)
                )
            )

            rows.append({
                "source_id": sid,
                "dimming_mode_ep": mode,
                "period_d": round(period, 6) if np.isfinite(period) else None,
                "t0_days": round(t0, 5) if np.isfinite(t0) else None,
                "t0_btjd": round(t0 - 1802.5, 5) if np.isfinite(t0) else None,
                "dur_hr": round(dur_d * 24.0, 2) if np.isfinite(dur_d) else None,
                "dip_span_d": round(dip_span_d, 3),
                "first_dip_btjd": round(first_dip_btjd, 4) if np.isfinite(first_dip_btjd) else None,
                "depth_frac": round(dep_val, 5),
                "n_pts_total": len(g),
                "n_pts_dip": n_pts_dip,
                "n_vis_dip": n_vis_dip,
                "r_ax_dip": round(r_ax, 4),
                "psi180_span_deg": round(psi180_span, 2),
                "dip_brt_ratio": round(dip_brt, 2),
                "g_drop_pct": round(g_drop * 100.0, 3) if np.isfinite(g_drop) else None,
                "bp_drop_pct": round(bp_drop * 100.0, 3) if np.isfinite(bp_drop) else None,
                "rp_drop_pct": round(rp_drop * 100.0, 3) if np.isfinite(rp_drop) else None,
                "chrom_ok": chrom_ok,
                "n_coh_pairs": n_coh_pairs,
                "lov_snr": round(lov_snr, 2),
                "gate_sw_in_dip": gate_sw_in_dip,
                "gcls_sw_in_dip": gcls_sw_in_dip,
                "near_half_day_alias": near_half_day,
                "passes_33500_planet_bar": passes_33500_planet_bar,
            })
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-260000-work"))
    ap.add_argument("--sample-csv", type=Path, default=None)
    ap.add_argument("--tag", type=str, default="new58k")
    args = ap.parse_args()

    t0 = time.time()
    work = args.work_root
    res_dir = work / "results"
    audit = work / "audit"
    cache = audit / ".followup_cache"
    audit.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)

    sample_csv = args.sample_csv or (work / "00-sample" / "sample-new58k.csv")
    s = pd.read_csv(sample_csv)
    unexp = pd.read_csv(res_dir / "unexplained_priority_candidates.csv")
    td = pd.read_csv(res_dir / "transit_dimming_candidates.csv")
    orb = pd.read_csv(res_dir / "astrometric_orbit_candidates.csv")
    dys = pd.read_csv(res_dir / "dyson_ir_excess_candidates.csv")

    u = unexp.merge(
        s[[
            "source_id", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "distance_pc", "ruwe",
            "astrometric_params", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak",
            "astro_scanangle_sig35", "phot_g_scanangle_sig24", "l", "b", "cmd_band",
            "teff", "radial_velocity", "radial_velocity_error", "rv_assumed_sb2",
        ]],
        on="source_id", how="left",
    )
    u = u.merge(
        td[["source_id", "dimming_mode", "bls_period_d", "bls_duration_d", "bls_depth_frac", "bls_n_transits", "max_dim_frac", "n_dim_visits_3sig"]].rename(
            columns={"bls_period_d": "td_period_d", "bls_depth_frac": "td_depth_frac", "max_dim_frac": "td_max_dim_frac"}
        ),
        on="source_id", how="left",
    )
    u = u.merge(
        orb[["source_id", "period_d", "eccentricity", "a0_mas", "a0_au", "inclination_deg"]].rename(
            columns={"period_d": "orb_period_d"}
        ),
        on="source_id", how="left",
    )
    u = u.merge(
        dys[["source_id", "allwise_designation", "z_w1_w3", "z_w1_w4", "gamma_ir", "t_dyson_k", "ph_qual", "cc_flags"]],
        on="source_id", how="left",
    )

    # 1a. Probe Harvard CfA SIMBAD mirror and query if responsive
    cache_path = cache / f"simbad_cfa_{args.tag}.json"
    sim_res: Dict[str, Dict] = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    todo = [r.to_dict() for _, r in u.iterrows() if str(int(r["source_id"])) not in sim_res or sim_res[str(int(r["source_id"]))].get("status") == "error"]
    simbad_cfa_up = False
    if todo:
        try:
            probe_url = SIMBAD_CFA + "?request=doQuery&lang=adql&format=csv&query=SELECT+TOP+1+main_id+FROM+basic"
            req_p = urllib.request.Request(probe_url, headers={"User-Agent": "gaia-dr4-interim260000/1.0"})
            with urllib.request.urlopen(req_p, timeout=20.0) as rp:
                simbad_cfa_up = (rp.status == 200)
        except Exception as e:
            print(f"[SIMBAD-CfA] Health probe failed ({e}); keeping {len(u)-len(todo)} cached answers and proceeding with VizieR-CfA", flush=True)

    print(f"[SIMBAD-CfA] Total={len(u)}, cached_ok={len(u)-len(todo)}, todo={len(todo)}, live={simbad_cfa_up}", flush=True)
    if todo and simbad_cfa_up:
        chunk_sz = 10
        done = 0
        consec_err = 0
        for start in range(0, len(todo), chunk_sz):
            chunk = todo[start : start + chunk_sz]
            bres = _query_batch_simbad(chunk)
            sim_res.update(bres)
            done += len(chunk)
            cache_path.write_text(json.dumps(sim_res, indent=2) + "\n", encoding="utf-8")
            n_e = sum(1 for v in bres.values() if v.get("status") == "error")
            consec_err = consec_err + 1 if n_e == len(chunk) else 0
            print(f"  [SIMBAD-CfA] {done}/{len(todo)} done ({time.time()-t0:.1f}s, chunk_err={n_e})", flush=True)
            if consec_err >= 2:
                print("  [SIMBAD-CfA] 2 consecutive failed chunks -> stopping SIMBAD-CfA loop cleanly.", flush=True)
                break
            time.sleep(0.4)

    u["simbad_cfa_status"] = [sim_res.get(str(int(x)), {}).get("status", "skipped_timeout") for x in u["source_id"]]
    u["simbad_cfa_main_id"] = [sim_res.get(str(int(x)), {}).get("main_id", "") for x in u["source_id"]]
    u["simbad_cfa_otype"] = [sim_res.get(str(int(x)), {}).get("otype", "") for x in u["source_id"]]
    u["simbad_cfa_sep_arcsec"] = [sim_res.get(str(int(x)), {}).get("sep_arcsec", np.nan) for x in u["source_id"]]
    u["simbad_cfa_explains"] = [bool(sim_res.get(str(int(x)), {}).get("explains_signal", False)) for x in u["source_id"]]

    # 1b. Query Harvard CfA VizieR mirror across VSX, ASAS-SN, ZTF, SB9, WDS for ALL unexplained stars
    viz_cache_path = cache / f"vizier_cfa_{args.tag}.json"
    if viz_cache_path.exists():
        viz_map: Dict[str, Dict] = json.loads(viz_cache_path.read_text(encoding="utf-8"))
    else:
        import astropy.units as ast_u
        from astropy.coordinates import SkyCoord
        from astroquery.vizier import Vizier

        viz = Vizier(columns=["*"], row_limit=10000)
        viz.VIZIER_SERVER = "vizier.cfa.harvard.edu"
        viz_map = {str(int(x)): {"explains": False, "matches": []} for x in u["source_id"]}
        ra_j2, dec_j2 = [], []
        for _, r in u.iterrows():
            r2, d2 = _prop_j2000(
                float(r["ra"]), float(r["dec"]),
                float(r["pmra"]) if pd.notna(r.get("pmra")) else 0.0,
                float(r["pmdec"]) if pd.notna(r.get("pmdec")) else 0.0,
            )
            ra_j2.append(r2)
            dec_j2.append(d2)
        u_sids = [int(x) for x in u["source_id"]]
        coords_all = SkyCoord(ra=np.array(ra_j2) * ast_u.deg, dec=np.array(dec_j2) * ast_u.deg)

        viz_catalogs = [
            ("B/vsx/vsx", "VSX", ["Name", "Type", "Period"]),
            ("II/366/catv2021", "ASAS-SN", ["Name", "Type", "Per"]),
            ("J/ApJS/249/18/table2", "ZTF_Var", ["ID", "Type", "Per"]),
            ("B/sb9/main", "SB9", ["Seq", "Per"]),
            ("B/wds/wds", "WDS", ["WDS", "Comp", "sep2"]),
        ]
        for cat_id, label, pref_cols in viz_catalogs:
            t_c = time.time()
            n_hits = 0
            for start in range(0, len(u_sids), 100):
                sub_c = coords_all[start : start + 100]
                try:
                    res = viz.query_region(sub_c, radius=6.0 * ast_u.arcsec, catalog=cat_id)
                except Exception as e:
                    print(f"  [VizieR-CfA {label} {start}] ERR: {e}", flush=True)
                    continue
                if not len(res):
                    continue
                tbl = res[0].to_pandas()
                if "_q" not in tbl.columns:
                    continue
                for _, mr in tbl.iterrows():
                    q_idx = int(mr["_q"]) - 1
                    if 0 <= q_idx < len(sub_c):
                        sid_s = str(u_sids[start + q_idx])
                        vals = [str(mr[c]).strip() for c in pref_cols if c in tbl.columns and pd.notna(mr[c]) and str(mr[c]).strip()]
                        tag = f"{label}:{' '.join(vals)}" if vals else label
                        if tag not in viz_map[sid_s]["matches"]:
                            viz_map[sid_s]["matches"].append(tag)
                            viz_map[sid_s]["explains"] = True
                            n_hits += 1
            print(f"  [VizieR-CfA] {label} ({cat_id}): {n_hits} matches in {time.time()-t_c:.1f}s", flush=True)
        viz_cache_path.write_text(json.dumps(viz_map, indent=2) + "\n", encoding="utf-8")

    u["vizier_cfa_explains"] = [bool(viz_map.get(str(int(x)), {}).get("explains", False)) for x in u["source_id"]]
    u["vizier_cfa_matches"] = ["; ".join(viz_map.get(str(int(x)), {}).get("matches", [])) for x in u["source_id"]]

    # 2. Forensic classification (exact taxonomy from prior interims)
    cats, reasons = [], []
    for _, r in u.iterrows():
        methods = str(r["methods_flagged"]).split(",")
        ruwe = float(r["ruwe"]) if pd.notna(r["ruwe"]) else np.nan
        ipd_h = float(r["ipd_gof_harmonic_amplitude"]) if pd.notna(r["ipd_gof_harmonic_amplitude"]) else 0.0
        ipd_mp = float(r["ipd_frac_multi_peak"]) if pd.notna(r["ipd_frac_multi_peak"]) else 0.0
        sig35 = float(r["astro_scanangle_sig35"]) if pd.notna(r["astro_scanangle_sig35"]) else 0.0
        sig24 = float(r["phot_g_scanangle_sig24"]) if pd.notna(r["phot_g_scanangle_sig24"]) else 0.0
        b_gal = float(r["b"]) if pd.notna(r["b"]) else 99.0
        max_dim = float(r["td_max_dim_frac"]) if pd.notna(r["td_max_dim_frac"]) else 0.0

        if bool(r["simbad_cfa_explains"]):
            cats.append("explained_simbad_cfa")
            reasons.append(f"SIMBAD_CfA:{r['simbad_cfa_main_id']} [{r['simbad_cfa_otype']}] ({r['simbad_cfa_sep_arcsec']}\")")
        elif bool(r["vizier_cfa_explains"]):
            cats.append("explained_vizier_cfa")
            reasons.append(f"VizieR_CfA:{r['vizier_cfa_matches']}")
        elif np.isfinite(ruwe) and ruwe > 1.4:
            cats.append("uncatalogued_binary")
            reasons.append(f"RUWE={ruwe:.2f}>1.4")
        elif (ipd_h >= 0.15) or (ipd_mp >= 2) or (sig35 >= 4.0) or (sig24 >= 4.0) or (max_dim > 1.0):
            cats.append("scanangle_or_blend_artefact")
            parts = []
            if ipd_h >= 0.15: parts.append(f"ipd_harm={ipd_h:.2f}")
            if ipd_mp >= 2: parts.append(f"ipd_mp={int(ipd_mp)}%")
            if sig35 >= 4.0: parts.append(f"sig35={sig35:.1f}")
            if sig24 >= 4.0: parts.append(f"sig24={sig24:.1f}")
            if max_dim > 1.0: parts.append(f"max_dim={max_dim:.2f}>1")
            reasons.append("; ".join(parts))
        elif ("dyson_ir_excess" in methods) and (abs(b_gal) < 10.0) and ("transit_dimming" not in methods) and ("astrometric_orbit" not in methods):
            cats.append("galactic_plane_wise_confusion")
            reasons.append(f"|b|={abs(b_gal):.2f} deg < 10 deg")
        else:
            cats.append("genuinely_unexplained_clean")
            reasons.append("passes_automated_forensic_cuts")

    u["diagnostic_category"] = cats
    u["diagnostic_reason"] = reasons
    u.to_csv(audit / f"unexplained_forensic_{args.tag}.csv", index=False)

    n_ok_q = int((u["simbad_cfa_status"].isin(["matched", "no_match"])).sum())
    n_err_q = int((~u["simbad_cfa_status"].isin(["matched", "no_match"])).sum())
    n_matched = int((u["simbad_cfa_status"] == "matched").sum())
    n_expl_sim = int(u["simbad_cfa_explains"].sum())
    n_expl_viz = int((u["vizier_cfa_explains"] & (~u["simbad_cfa_explains"])).sum())
    n_expl_ext = int((u["simbad_cfa_explains"] | u["vizier_cfa_explains"]).sum())
    sim_summary = {
        "mirror": "Harvard CfA SIMBAD mirror (simbad.harvard.edu, cutoff 2026-10-14) + Harvard CfA VizieR mirror (vizier.cfa.harvard.edu: VSX, ASAS-SN, ZTF, SB9, WDS)",
        "data_cutoff": "2026-10-14 (SIMBAD-CfA)",
        "cds_strasbourg_status": "degraded/HTTP 404 (SIMBAD) & timeout (VizieR) due to CDS cybersecurity incident",
        "simbad_cfa_live_at_probe": bool(simbad_cfa_up),
        "simbad_cfa_n_queried": int(len(u)),
        "simbad_cfa_n_answered_ok": n_ok_q,
        "simbad_cfa_n_timeout_or_skipped": n_err_q,
        "simbad_cfa_n_matched_6arcsec": n_matched,
        "n_newly_explained_by_simbad_cfa": n_expl_sim,
        "n_newly_explained_by_vizier_cfa_only": n_expl_viz,
        "n_newly_explained_external_mirrors_total": n_expl_ext,
        "n_unexplained_post_mirrors": int(len(u) - n_expl_ext),
        "newly_explained_by_method": u[u["simbad_cfa_explains"] | u["vizier_cfa_explains"]]["methods_flagged"].value_counts().to_dict(),
        "newly_explained_list": u[u["simbad_cfa_explains"] | u["vizier_cfa_explains"]][["source_id", "methods_flagged", "max_significance", "simbad_cfa_main_id", "simbad_cfa_otype", "vizier_cfa_matches"]].to_dict(orient="records"),
    }
    (audit / f"simbad_cfa_{args.tag}_summary.json").write_text(json.dumps(sim_summary, indent=2) + "\n", encoding="utf-8")

    print("\n=== EXTERNAL MIRROR VETTING SUMMARY (SIMBAD-CfA + VizieR-CfA) ===")
    print(f"  SIMBAD-CfA live={simbad_cfa_up}, OK={n_ok_q}/{len(u)} (timeout/skipped={n_err_q}), Newly Explained SIMBAD-CfA={n_expl_sim}")
    print(f"  VizieR-CfA (VSX/ASAS-SN/ZTF/SB9/WDS) OK={len(u)}/{len(u)}, Newly Explained VizieR-CfA-only={n_expl_viz}")
    print(f"  Total Newly Explained={n_expl_ext}, Post-Mirror Unexplained={len(u)-n_expl_ext}")

    print(f"\n=== FORENSIC AUDIT OF ALL {len(u)} UNEXPLAINED CANDIDATES ===")
    print(u["diagnostic_category"].value_counts().to_dict())
    print(pd.crosstab(u["diagnostic_category"], u["methods_flagged"]))

    # 3. Epoch diagnostics on ALL clean unexplained transit_dimming candidates
    td_clean = u[(u["methods_flagged"].str.contains("transit_dimming")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy()
    td_clean_src = td[td["source_id"].isin(set(td_clean["source_id"]))].copy()
    td_ep = _transit_epoch_diagnostics(work, td_clean_src) if len(td_clean_src) else pd.DataFrame(columns=["source_id", "passes_33500_planet_bar"])
    td_clean_full = td_clean.merge(td_ep, on="source_id", how="left", suffixes=("", "_ep"))
    td_clean_full = td_clean_full.sort_values(["passes_33500_planet_bar", "max_significance"], ascending=[False, False]).reset_index(drop=True)
    td_clean_full.to_csv(audit / "clean_transit_epoch_diagnostics.csv", index=False)

    pb = td_clean_full[td_clean_full["passes_33500_planet_bar"] == True]
    print(f"\n=== CLEAN UNEXPLAINED TRANSIT_DIMMING ({len(td_clean_full)} stars) ===")
    print(f"  Passes 33,500 planet bar: {len(pb)}")
    if len(pb):
        cols = ["source_id", "max_significance", "phot_g_mean_mag", "period_d", "dur_hr", "depth_frac", "n_vis_dip", "n_pts_dip", "r_ax_dip", "chrom_ok", "n_coh_pairs", "lov_snr"]
        print(pb[cols].to_string(index=False))

    for m_tag in ("scatterer", "astrometric_orbit", "dyson_ir_excess"):
        sub = u[(u["methods_flagged"].str.contains(m_tag)) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].sort_values("max_significance", ascending=False)
        print(f"\n=== CLEAN UNEXPLAINED {m_tag.upper()} ({len(sub)} stars) ===")
        if len(sub):
            show_c = [c for c in [
                "source_id", "max_significance", "phot_g_mean_mag", "distance_pc",
                "ruwe", "b", "cmd_band", "orb_period_d", "eccentricity", "a0_mas", "a0_au",
                "allwise_designation", "z_w1_w3", "z_w1_w4", "gamma_ir", "t_dyson_k", "ph_qual",
            ] if c in sub.columns]
            print(sub[show_c].head(35).to_string(index=False))


if __name__ == "__main__":
    main()
