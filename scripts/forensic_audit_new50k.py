"""Forensic audit of all 325 unexplained candidates and all 24 strict scatterer hits
in the new 50,000-star run (batches 68-167).

Separates unexplained candidates using the exact interim-33500 forensic taxonomy:
1. tdi_gate_boundary_artefact (scatterer hits in G in [11.2, 11.7] with multi-gate switching / gate-correlated brightening)
2. uncatalogued_binary (RUWE > 1.4, binary ridge + IPD harmonic/multipeak, etc.)
3. scanangle_or_blend_artefact (ipd_gof_harmonic_amplitude >= 0.15, astro_scanangle_sig35 >= 4,
   phot_g_scanangle_sig24 >= 4, ipd_frac_multi_peak >= 2%, or over-subtracted max_dim_frac > 1.0)
4. galactic_plane_wise_confusion (dyson_ir_excess with |b| < 10 deg)
5. genuinely_unexplained_clean (passes all automated forensic cuts -> sent to live catalog + epoch/TESS follow-up)

Also computes detailed epoch-level diagnostics (n_visits_in_dip, R_ax_dip, psi180_span,
coherent 106.5-min pairs, BP/RP chromaticity, LOV SNR, gate/g_class switching, dip/brt)
for all clean unexplained transit_dimming candidates and all 24 strict scatterer hits.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

WORK = Path("/home/antigravity/interim-83500-work")
RES = WORK / "results"
OUT_AUDIT = WORK / "audit"
OUT_AUDIT.mkdir(parents=True, exist_ok=True)


def _audit_scatterer_epochs(df_scat24: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for bid, grp in df_scat24.groupby("batch_id"):
        pq = WORK / "batches" / str(bid) / "processed" / "transits_clean.parquet"
        df_tr = pd.read_parquet(pq)
        sids = set(grp["source_id"].astype(int).tolist())
        df_tr = df_tr[df_tr["source_id"].isin(sids)]
        for _, r in grp.iterrows():
            sid = int(r["source_id"])
            g = df_tr[(df_tr["source_id"] == sid) & (df_tr["hygiene_ok"].astype(bool))].copy()
            if len(g) == 0:
                continue
            gates = g["gate_mode"].to_numpy(int)
            u_g, c_g = np.unique(gates, return_counts=True)
            gate_dict = {int(k): int(v) for k, v in zip(u_g, c_g)}
            n_gates = len(u_g)
            has_gate0 = 0 in gate_dict
            has_gate12 = 12 in gate_dict
            frac_g12 = gate_dict.get(12, 0) / len(g)
            frac_g0 = gate_dict.get(0, 0) / len(g)
            gcls = g["g_class"].to_numpy(int)
            n_gcls = len(np.unique(gcls))
            # Check flux & AL residual difference between Gate 12 and Gate 0 (ungated)
            f = g["g_flux"].to_numpy(float)
            f_med = float(np.nanmedian(f))
            f_rel = (f - f_med) / max(f_med, 1e-12)
            # Check top brightened epochs (> +2.5 sigma above median)
            fe = g["g_flux_error"].to_numpy(float)
            z_brt = (f - f_med) / np.maximum(fe, 1e-12)
            m_brt = z_brt >= 2.5
            brt_gates = {}
            if np.any(m_brt):
                ugb, cgb = np.unique(gates[m_brt], return_counts=True)
                brt_gates = {int(k): int(v) for k, v in zip(ugb, cgb)}
            # Check if brightened epochs are predominantly one gate or mixed
            mixed_frac = float(g["intra_transit_gate_mixed"].mean()) if "intra_transit_gate_mixed" in g.columns else np.nan
            g0_frel = float(np.nanmedian(f_rel[gates == 0])) if has_gate0 else np.nan
            g12_frel = float(np.nanmedian(f_rel[gates == 12])) if has_gate12 else np.nan
            rows.append({
                "source_id": sid,
                "batch_id": bid,
                "n_ok": len(g),
                "n_gates": n_gates,
                "gate_counts": json.dumps(gate_dict),
                "has_gate0_and_12": bool(has_gate0 and has_gate12),
                "frac_gate12": round(frac_g12, 3),
                "frac_gate0": round(frac_g0, 3),
                "n_gcls": n_gcls,
                "intra_gate_mixed_frac": round(mixed_frac, 3) if np.isfinite(mixed_frac) else None,
                "n_brt_2p5sig": int(np.sum(m_brt)),
                "brt_gate_counts": json.dumps(brt_gates),
                "med_frel_g0": round(g0_frel, 5) if np.isfinite(g0_frel) else None,
                "med_frel_g12": round(g12_frel, 5) if np.isfinite(g12_frel) else None,
                "delta_frel_g12_minus_g0": round(g12_frel - g0_frel, 5) if (np.isfinite(g0_frel) and np.isfinite(g12_frel)) else None,
            })
    return pd.DataFrame(rows)


def _transit_epoch_diagnostics(df_td_sub: pd.DataFrame) -> pd.DataFrame:
    """Compute followup-33-grade epoch diagnostics (n_visits_in_dip, R_ax_dip, psi180_span,
    BP/RP confirmation, coherent pairs, LOV SNR, gate/g_class switch, dip/brt) for transit candidates."""
    rows = []
    for bid, grp in df_td_sub.groupby("batch_id"):
        pq = WORK / "batches" / str(bid) / "processed" / "transits_clean.parquet"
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

            # 2*psi / 4*psi harmonic pre-whitening matching transit_dimming/detector.py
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
                from astropy.timeseries import BoxLeastSquares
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

            # Axial mod-180 deg scan-angle resultant R_ax_dip = |mean(exp(i * 2 * psi))|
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

            # Dip/Brightening asymmetry ratio
            max_dip = float(-np.min(res)) if len(res) else 0.0
            max_brt = float(np.max(res)) if len(res) else 1e-6
            dip_brt = max_dip / max(max_brt, 1e-6)

            # BP / RP chromatic drop in dip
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

            # Coherent 106.5-min two-FoV pairs in dip
            n_coh_pairs = 0
            if n_pts_dip > 0 and np.any(in_pair):
                for pid in np.unique(pair_ids[in_dip & in_pair]):
                    mp = pair_ids == pid
                    if np.sum(mp) >= 2 and np.all(res[mp] < -1.5 * mad):
                        n_coh_pairs += 1

            # Leave-one-visit-out SNR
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

            # Gate / g_class switches inside dip vs dominant OOT
            dom_gate = int(pd.Series(gates).mode().iloc[0])
            dom_gcls = int(pd.Series(gcls).mode().iloc[0])
            gate_sw_in_dip = int(np.sum(gates[in_dip] != dom_gate)) if n_pts_dip > 0 else 0
            gcls_sw_in_dip = int(np.sum(gcls[in_dip] != dom_gcls)) if n_pts_dip > 0 else 0

            # Exact 0.5 d / integer day beat alias check
            near_half_day = False
            if np.isfinite(period):
                for alias in (0.5, 1.0, 2.0, 3.0):
                    if abs(period - alias) <= 0.01:
                        near_half_day = True

            # Apply 33,500 TESS lesson bar: n_vis_dip >= 4 OR (n_vis_dip >= 3 and snr >= 8.5 and depth >= 1.5%)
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
    s = pd.read_csv(WORK / "00-sample/sample-new50k.csv")
    vet = pd.read_csv(RES / "vetted_candidates.csv")
    unexp = pd.read_csv(RES / "unexplained_priority_candidates.csv")
    scat = pd.read_csv(RES / "scatterer_candidates.csv")
    td = pd.read_csv(RES / "transit_dimming_candidates.csv")
    orb = pd.read_csv(RES / "astrometric_orbit_candidates.csv")
    dys = pd.read_csv(RES / "dyson_ir_excess_candidates.csv")

    # 1. Audit all 24 strict scatterer candidates at epoch level
    sc24 = scat.merge(
        s[["source_id", "phot_g_mean_mag", "bp_rp", "distance_pc", "ruwe",
           "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "b"]],
        on="source_id", how="left",
    ).merge(
        vet[["source_id", "verdict", "matched_databases", "known_classification", "n_methods_flagged", "methods_flagged"]],
        on="source_id", how="left",
    )
    sc24_ep = _audit_scatterer_epochs(sc24)
    sc24_full = sc24.merge(sc24_ep, on=["source_id", "batch_id"], how="left")
    sc24_full.to_csv(OUT_AUDIT / "scatterer_24_epoch_audit.csv", index=False)
    print("=== SCATTERER 24 EPOCH GATE AUDIT ===")
    cols_sc = [
        "source_id", "phot_g_mean_mag", "verdict", "track_b_snr",
        "n_gates", "has_gate0_and_12", "frac_gate12", "delta_frel_g12_minus_g0", "brt_gate_counts",
    ]
    print(sc24_full[cols_sc].to_string(index=False))

    # 2. Merge unexplained 325 with sample & per-method metadata
    u = unexp.merge(
        s[[
            "source_id", "phot_g_mean_mag", "bp_rp", "distance_pc", "ruwe",
            "astrometric_params", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak",
            "astro_scanangle_sig35", "phot_g_scanangle_sig24", "l", "b", "cmd_band",
            "teff", "radial_velocity", "radial_velocity_error", "rv_assumed_sb2",
        ]],
        on="source_id", how="left",
    )
    # Attach per-method key fields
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
    u = u.merge(
        sc24_ep[["source_id", "n_gates", "has_gate0_and_12", "gate_counts", "delta_frel_g12_minus_g0"]],
        on="source_id", how="left",
    )

    # Classify each of the 325 unexplained candidates using interim-33500 forensic categories
    cats = []
    reasons = []
    for _, r in u.iterrows():
        methods = str(r["methods_flagged"]).split(",")
        ruwe = float(r["ruwe"]) if pd.notna(r["ruwe"]) else np.nan
        ipd_h = float(r["ipd_gof_harmonic_amplitude"]) if pd.notna(r["ipd_gof_harmonic_amplitude"]) else 0.0
        ipd_mp = float(r["ipd_frac_multi_peak"]) if pd.notna(r["ipd_frac_multi_peak"]) else 0.0
        sig35 = float(r["astro_scanangle_sig35"]) if pd.notna(r["astro_scanangle_sig35"]) else 0.0
        sig24 = float(r["phot_g_scanangle_sig24"]) if pd.notna(r["phot_g_scanangle_sig24"]) else 0.0
        gmag = float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else np.nan
        b_gal = float(r["b"]) if pd.notna(r["b"]) else 99.0
        max_dim = float(r["td_max_dim_frac"]) if pd.notna(r["td_max_dim_frac"]) else 0.0

        # Priority 1: TDI gate-boundary scatterer artefact (G in [11.2, 11.7] with Gate 0/12 switching)
        if "scatterer" in methods and np.isfinite(gmag) and (11.2 <= gmag <= 11.7) and bool(r.get("has_gate0_and_12", False)):
            cats.append("tdi_gate_boundary_artefact")
            reasons.append(f"G={gmag:.2f} on Gate 12/ungated boundary ({r.get('gate_counts')})")
        # Priority 2: Uncatalogued binary (RUWE > 1.4)
        elif (np.isfinite(ruwe) and ruwe > 1.4):
            cats.append("uncatalogued_binary")
            reasons.append(f"RUWE={ruwe:.2f}>1.4")
        # Priority 3: Scan-angle / blended visual double artefact
        elif (ipd_h >= 0.15) or (ipd_mp >= 2) or (sig35 >= 4.0) or (sig24 >= 4.0) or (max_dim > 1.0):
            cats.append("scanangle_or_blend_artefact")
            parts = []
            if ipd_h >= 0.15:
                parts.append(f"ipd_harm={ipd_h:.2f}")
            if ipd_mp >= 2:
                parts.append(f"ipd_mp={int(ipd_mp)}%")
            if sig35 >= 4.0:
                parts.append(f"sig35={sig35:.1f}")
            if sig24 >= 4.0:
                parts.append(f"sig24={sig24:.1f}")
            if max_dim > 1.0:
                parts.append(f"max_dim={max_dim:.2f}>1")
            reasons.append("; ".join(parts))
        # Priority 4: Galactic-plane WISE cirrus / background confusion for dyson_ir_excess
        elif ("dyson_ir_excess" in methods) and (abs(b_gal) < 10.0) and ("transit_dimming" not in methods) and ("astrometric_orbit" not in methods):
            cats.append("galactic_plane_wise_confusion")
            reasons.append(f"|b|={abs(b_gal):.2f} deg < 10 deg")
        else:
            cats.append("genuinely_unexplained_clean")
            reasons.append("passes_automated_forensic_cuts")

    u["diagnostic_category"] = cats
    u["diagnostic_reason"] = reasons

    print("\n=== FORENSIC AUDIT OF ALL 325 UNEXPLAINED CANDIDATES ===")
    print(u["diagnostic_category"].value_counts().to_dict())
    print("\nBreakdown by diagnostic_category x methods_flagged:")
    print(pd.crosstab(u["diagnostic_category"], u["methods_flagged"]))

    # 3. Run epoch diagnostics on ALL clean unexplained transit_dimming candidates
    td_clean = u[(u["methods_flagged"].str.contains("transit_dimming")) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].copy()
    td_clean_src = td[td["source_id"].isin(set(td_clean["source_id"]))].copy()
    td_ep = _transit_epoch_diagnostics(td_clean_src)
    td_clean_full = td_clean.merge(td_ep, on="source_id", how="left", suffixes=("", "_ep"))
    td_clean_full = td_clean_full.sort_values(["passes_33500_planet_bar", "max_significance"], ascending=[False, False]).reset_index(drop=True)
    td_clean_full.to_csv(OUT_AUDIT / "clean_transit_epoch_diagnostics.csv", index=False)

    print(f"\n=== CLEAN UNEXPLAINED TRANSIT_DIMMING ({len(td_clean_full)} stars) ===")
    if len(td_clean_full):
        print("Periodic BLS vs Aperiodic:", td_clean_full["dimming_mode"].value_counts().to_dict())
        print("Axial scan-angle locked (R_ax >= 0.90 or span < 15 deg):", int(((td_clean_full["r_ax_dip"] >= 0.90) | (td_clean_full["psi180_span_deg"] < 15.0)).sum()))
        print("Gate/g_class switch in dip:", int(((td_clean_full["gate_sw_in_dip"] > 0) | (td_clean_full["gcls_sw_in_dip"] > 0)).sum()))
        print("Passes 33,500 planet bar (4+ dips OR >=3 with SNR>=8.5 & dep>=1.5%, R_ax<0.90, clean):", int(td_clean_full["passes_33500_planet_bar"].sum()))
        cols_td = [
            "source_id", "dimming_mode", "max_significance", "phot_g_mean_mag", "cmd_band",
            "period_d", "dur_hr", "depth_frac", "n_vis_dip", "n_pts_dip", "r_ax_dip",
            "psi180_span_deg", "chrom_ok", "n_coh_pairs", "lov_snr", "gate_sw_in_dip",
            "gcls_sw_in_dip", "passes_33500_planet_bar",
        ]
        print(td_clean_full[cols_td].to_string(index=False))

    for m_tag in ("scatterer", "astrometric_orbit", "dyson_ir_excess"):
        sub = u[(u["methods_flagged"].str.contains(m_tag)) & (u["diagnostic_category"] == "genuinely_unexplained_clean")].sort_values("max_significance", ascending=False)
        print(f"\n=== CLEAN UNEXPLAINED {m_tag.upper()} ({len(sub)} stars) ===")
        if len(sub):
            show_c = [c for c in [
                "source_id", "methods_flagged", "max_significance", "phot_g_mean_mag", "distance_pc",
                "ruwe", "b", "cmd_band", "orb_period_d", "eccentricity", "a0_mas", "a0_au",
                "allwise_designation", "z_w1_w3", "z_w1_w4", "gamma_ir", "t_dyson_k", "ph_qual",
            ] if c in sub.columns]
            print(sub[show_c].to_string(index=False))

    u.to_csv(OUT_AUDIT / "unexplained_forensic_325.csv", index=False)
    print(f"\nSaved {OUT_AUDIT / 'unexplained_forensic_325.csv'}")


if __name__ == "__main__":
    main()
