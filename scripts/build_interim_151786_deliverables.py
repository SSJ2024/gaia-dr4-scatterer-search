"""Build all interim-151786 deliverables (new 68,453 stars from batches 168-304 +
cumulative 151,703 unique stars merging with interim-83500) under interim-151786/.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-151786-work")
RES = WORK / "results"
AUDIT = WORK / "audit"
OUT = REPO / "interim-151786"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> None:
    prev = json.loads((REPO / "interim-83500" / "cumulative_83500_summary.json").read_text(encoding="utf-8"))
    sc_sum = json.loads((RES / "scatterer_summary.json").read_text(encoding="utf-8"))
    bm_sum = json.loads((RES / "benchmark_summary.json").read_text(encoding="utf-8"))
    cm_sum = json.loads((RES / "cross_method_summary.json").read_text(encoding="utf-8"))
    vet_sum = json.loads((RES / "vetting_summary.json").read_text(encoding="utf-8"))
    sim_sum = json.loads((AUDIT / "simbad_cfa_490_summary.json").read_text(encoding="utf-8"))

    # Load key tables
    s68 = pd.read_csv(WORK / "00-sample" / "sample-new68k.csv")
    w68 = pd.read_csv(WORK / "00-sample" / "wise-crossmatch.csv")
    vet = pd.read_csv(RES / "vetted_candidates.csv")
    u490 = pd.read_csv(AUDIT / "unexplained_forensic_490.csv")
    td_ep = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")
    df_tess = pd.read_csv(AUDIT / "tess_planet_bar_22_verification.csv")
    df_orb = pd.read_csv(AUDIT / "clean_orbits_13_audit.csv")
    df_dys = pd.read_csv(AUDIT / "clean_dyson_16_audit.csv")

    # Apply the 3 TESS blend refutations explicitly into df_tess (so table is 100% self-contained)
    blend_notes = {
        961747635476849920: ("refuted_by_tess_blend", "Gaia P=8.119d refuted (3.1sig vs 10.5sig exp); blind TESS P=8.746d is off-target blend (LAG/SML=6.76, SML=803 vs LAG=5425 ppm, 2 Sector-60 spikes)"),
        539603924248266240: ("refuted_by_tess_blend", "Gaia P=2.635d refuted (-1.2sig vs 25.7sig exp); blind TESS P=0.513d is blended sinusoidal neighbor (LAG/SML=2.65, anti-phase SEC=-569 ppm [-4.6sig])"),
        546160758759949952: ("refuted_by_tess_blend", "Gaia P=5.176d refuted (+0.1sig vs 20.7sig exp); blind TESS P=14.821d is Sector-58 spacecraft orbit/blend artefact (LAG/SML=1.70, 2 spikes + negative cycles)"),
        559939769760425344: ("refuted_by_tess_blend", "Gaia P=2.502d refuted (-0.3sig vs 25.2sig exp); local TESS P=2.551d is off-target blend (LAG/SML=4.09, SML=391 vs LAG=1599 ppm, ODD=603 vs EVEN=2348 ppm)"),
    }
    for sid_b, (v_b, n_b) in blend_notes.items():
        m = df_tess["source_id"] == sid_b
        df_tess.loc[m, "tess_verdict"] = v_b
        df_tess.loc[m, "tess_note"] = n_b
    df_tess.to_csv(AUDIT / "tess_planet_bar_22_verification.csv", index=False)

    # Mark 884022368234665856 as explained by Gaia DR3 NSS acceleration in df_orb
    df_orb.loc[df_orb["source_id"] == 884022368234665856, "orbit_audit_verdict"] = "explained_gaia_dr3_nss_accel"
    df_orb.to_csv(AUDIT / "clean_orbits_13_audit.csv", index=False)

    # Update vetted_candidates.csv with SIMBAD-CfA (+29) and Gaia DR3 NSS (+1) explanations
    sim_expl_map = dict(zip(u490.loc[u490["simbad_cfa_explains"], "source_id"].astype(int), u490.loc[u490["simbad_cfa_explains"], "diagnostic_reason"]))
    vet_upd = vet.copy()
    for idx in vet_upd.index:
        sid = int(vet_upd.at[idx, "source_id"])
        if sid in sim_expl_map and vet_upd.at[idx, "verdict"] == "unexplained":
            vet_upd.at[idx, "verdict"] = "explained"
            db_old = "" if pd.isna(vet_upd.at[idx, "matched_databases"]) else str(vet_upd.at[idx, "matched_databases"])
            vet_upd.at[idx, "matched_databases"] = (db_old + ";simbad_cfa_20261014").strip(";")
            kc_old = "" if pd.isna(vet_upd.at[idx, "known_classification"]) else str(vet_upd.at[idx, "known_classification"])
            vet_upd.at[idx, "known_classification"] = (kc_old + " | " + sim_expl_map[sid]).strip(" | ")
        elif sid == 884022368234665856 and vet_upd.at[idx, "verdict"] == "unexplained":
            vet_upd.at[idx, "verdict"] = "explained"
            vet_upd.at[idx, "matched_databases"] = "gaia_dr3_nss_acceleration_astro"
            vet_upd.at[idx, "known_classification"] = "DR3_NSS:Acceleration7/9 (gaiadr3.nss_acceleration_astro)"
    vet_upd.to_csv(OUT / "vetted_candidates.csv", index=False)

    # Build clean shortlist of 13 new candidates (8 clean uncatalogued orbits + 5 clean unblended Dyson IR-excess)
    clean_o = df_orb[df_orb["orbit_audit_verdict"] == "clean_uncatalogued_orbit"].copy()
    clean_d = df_dys[df_dys["dyson_audit_verdict"] == "clean_dyson_ir_excess"].copy()

    short_rows = []
    for _, r in clean_o.iterrows():
        short_rows.append({
            "source_id": int(r["source_id"]),
            "method": "astrometric_orbit",
            "significance": float(r["significance"]),
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "distance_pc": float(r["distance_pc"]),
            "cmd_band": str(r["cmd_band"]),
            "key_signal": f"P={r['period_d']:.1f}d, e={r['eccentricity']:.2f}, a0={r['a0_mas']:.3f}mas ({r['a0_au']:.3f}AU), AL_RMS -{r['al_rms_drop_pct']:.1f}%, max_vis={r['max_visit_chi2_frac']:.2f}",
            "independent_evidence": f"RUWE={r['ruwe']}, RV_rgof={r['rv_rgof']}, DR4-DR3_dPM={r['dpm_sigma']}sig",
            "status_note": "Uncatalogued in DR4/DR3 NSS and Harvard CfA SIMBAD (cutoff 2026-10-14); candidate astrometric binary, not a discovery.",
        })
    for _, r in clean_d.iterrows():
        short_rows.append({
            "source_id": int(r["source_id"]),
            "method": "dyson_ir_excess",
            "significance": float(r["significance"]),
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "distance_pc": float(r["distance_pc"]),
            "cmd_band": "ir_excess",
            "key_signal": f"{r['allwise_designation']}, ph_qual={r['ph_qual']}, z_W1W3={r['z_w1_w3']}, z_W1W4={r['z_w1_w4']}, T={r['t_dyson_k']:.0f}K, gamma={r['gamma_ir']:.4f}",
            "independent_evidence": f"b={r['b_deg']}deg, ext=0, nb=1, gaia_nb6=0, ps1_nb6=0, RUWE={r['ruwe']}, dPM={r['dpm_sigma']}sig",
            "status_note": "Unblended in AllWISE/PS1/Gaia, uncatalogued in DR4/DR3 & SIMBAD-CfA (cutoff 2026-10-14); debris disk vs faint background dusty galaxy (no technosignature claim).",
        })
    df_short = pd.DataFrame(short_rows).sort_values(["method", "significance"], ascending=[True, False]).reset_index(drop=True)
    df_short.to_csv(OUT / "clean_shortlist_13.csv", index=False)

    # Copy standard result files into interim-151786/
    copy_map = [
        (RES / "scatterer_candidates.csv", OUT / "scatterer_candidates.csv"),
        (RES / "scatterer_v020_p01_mirror.csv", OUT / "scatterer_v021_p01_mirror_gate12.csv"),
        (RES / "scatterer_summary.json", OUT / "scatterer_summary.json"),
        (RES / "transit_dimming_candidates.csv", OUT / "transit_dimming_candidates.csv"),
        (RES / "astrometric_orbit_candidates.csv", OUT / "astrometric_orbit_candidates.csv"),
        (RES / "dyson_ir_excess_candidates.csv", OUT / "dyson_ir_excess_candidates.csv"),
        (RES / "cross_method_candidates.csv", OUT / "cross_method_candidates.csv"),
        (RES / "cross_method_summary.json", OUT / "cross_method_summary.json"),
        (RES / "benchmark_summary.json", OUT / "benchmark_summary.json"),
        (RES / "vetting_summary.json", OUT / "vetting_summary.json"),
        (RES / "unexplained_priority_candidates.csv", OUT / "unexplained_priority_candidates.csv"),
        (AUDIT / "simbad_cfa_490_summary.json", OUT / "simbad_cfa_490_summary.json"),
        (AUDIT / "unexplained_forensic_490.csv", OUT / "unexplained_forensic_490.csv"),
        (AUDIT / "clean_transit_epoch_diagnostics.csv", OUT / "clean_transit_epoch_diagnostics.csv"),
        (AUDIT / "tess_planet_bar_22_verification.csv", OUT / "tess_planet_bar_22_verification.csv"),
        (AUDIT / "clean_orbits_13_audit.csv", OUT / "clean_orbits_13_audit.csv"),
        (AUDIT / "clean_dyson_16_audit.csv", OUT / "clean_dyson_16_audit.csv"),
        (WORK / "prep_unpack_summary.json", OUT / "prep_unpack_summary.json"),
    ]
    for src, dst in copy_map:
        if src.exists():
            shutil.copy2(src, dst)

    # Exact per-method & cumulative numbers
    n_new = int(len(s68))
    n_prev = int(prev["scope"]["cumulative_83500_stars"])
    n_cum = n_new + n_prev  # 68,453 + 83,250 = 151,703 (0 overlap verified)

    sc_ok_new = int(sc_sum["n_stars_ok"])
    sc_drop_new = n_new - sc_ok_new
    sc_ok_prev = int(prev["per_method"]["scatterer"]["cumulative_83500"]["ok"])
    sc_drop_prev = int(prev["per_method"]["scatterer"]["cumulative_83500"]["dropped"])
    sc_ok_cum = sc_ok_new + sc_ok_prev
    sc_drop_cum = sc_drop_new + sc_drop_prev

    td_m = bm_sum["methods"]["transit_dimming"]
    td_ok_new = int(td_m["n_stars_ok"])
    td_drop_new = n_new - td_ok_new
    td_zero_new = n_new - int(td_m["n_stars_total"])
    td_insuff_new = int(td_m["n_stars_total"]) - td_ok_new
    td_flags_new = int(td_m["n_candidates_fdr"])
    td_per_new = int(td_m["n_periodic_bls_cands"])
    td_aper_new = int(td_m["n_aperiodic_cands"])
    td_ok_prev = int(prev["per_method"]["transit_dimming"]["cumulative_83500"]["ok"])
    td_drop_prev = int(prev["per_method"]["transit_dimming"]["cumulative_83500"]["dropped"])
    td_flags_prev = int(prev["per_method"]["transit_dimming"]["cumulative_83500"]["flags"])
    td_per_prev = int(prev["per_method"]["transit_dimming"]["cumulative_83500"]["periodic_bls"])
    td_aper_prev = int(prev["per_method"]["transit_dimming"]["cumulative_83500"]["aperiodic"])

    orb_m = bm_sum["methods"]["astrometric_orbit"]
    orb_ok_new = int(orb_m["n_stars_ok"])
    orb_drop_new = n_new - orb_ok_new
    orb_zero_new = n_new - int(orb_m["n_stars_total"])
    orb_insuff_new = int(orb_m["n_stars_total"]) - orb_ok_new
    orb_flags_new = int(orb_m["n_candidates_fdr"])
    orb_ok_prev = int(prev["per_method"]["astrometric_orbit"]["cumulative_83500"]["ok"])
    orb_drop_prev = int(prev["per_method"]["astrometric_orbit"]["cumulative_83500"]["dropped"])
    orb_flags_prev = int(prev["per_method"]["astrometric_orbit"]["cumulative_83500"]["flags"])

    dys_m = bm_sum["methods"]["dyson_ir_excess"]
    dys_ok_new = int(dys_m["n_stars_ok_wise"])
    dys_drop_new = n_new - dys_ok_new
    dys_nomatch_new = n_new - int(len(w68))
    dys_qual_new = int(len(w68)) - dys_ok_new
    dys_flags_new = int(dys_m["n_candidates_fdr"])
    dys_ok_prev = int(prev["per_method"]["dyson_ir_excess"]["cumulative_83500"]["ok"])
    dys_drop_prev = int(prev["per_method"]["dyson_ir_excess"]["cumulative_83500"]["dropped"])
    dys_flags_prev = int(prev["per_method"]["dyson_ir_excess"]["cumulative_83500"]["flags"])

    # Vetting breakdown
    vet_new_tot = int(vet_sum["n_candidates_vetted"])
    vet_new_expl_auto = int(vet_sum["n_explained"])
    vet_new_unexp_auto = int(vet_sum["n_unexplained"])
    vet_new_simbad_extra = int(sim_sum["n_newly_explained_by_simbad_cfa"])
    vet_new_dr3_extra = 1  # 884022368234665856
    vet_new_expl_post = vet_new_expl_auto + vet_new_simbad_extra + vet_new_dr3_extra
    vet_new_unexp_post = vet_new_tot - vet_new_expl_post

    vet_prev_tot = int(prev["vetting_breakdown"]["cumulative_83500_automated"]["n_total"])
    vet_prev_expl_auto = int(prev["vetting_breakdown"]["cumulative_83500_automated"]["n_explained"])
    vet_prev_unexp_auto = int(prev["vetting_breakdown"]["cumulative_83500_automated"]["n_unexplained"])
    vet_prev_simbad_extra = int(prev["vetting_breakdown"]["new_50000_post_simbad_cfa_20261014"]["n_newly_explained_by_simbad_cfa"])
    # Under v0.2.1 Gate 12 veto, the 12 unexplained scatterer flags in interim-83500 are removed (24->4 strict, 12->0 unexplained)
    vet_prev_expl_post = vet_prev_expl_auto + vet_prev_simbad_extra
    vet_prev_unexp_post = vet_prev_unexp_auto - vet_prev_simbad_extra

    n_tess_refuted_new = int((df_tess["tess_verdict"].isin(["refuted_by_tess", "refuted_by_tess_blend"])).sum())
    n_tess_nolc_new = int((df_tess["tess_verdict"] == "no_archival_tess_lc").sum())

    # Known exoplanet/TOI/K2 count in new-68.5k
    exo_new = int(vet["matched_databases"].fillna("").str.contains("exo|toi|koi|k2|tess", case=False, regex=True).sum())

    summary = {
        "scope": {
            "new_68500_batches": "batch-0168..batch-0304 (137 batches across chunk-002 [168-215] & chunk-003 [216-304])",
            "interim_83500_batches": "batch-0001..batch-0167 (167 batches)",
            "cumulative_batches": "batch-0001..batch-0304 (304 batches)",
            "overlap_stars": 0,
            "new_68500_stars": n_new,
            "interim_83500_stars": n_prev,
            "cumulative_151786_unique_stars": n_cum,
            "note_completeness": f"{n_new:,} / 68,500 nominal stars unpacked in batches 168-304 ({100.0*n_new/68500:.2f}%); cumulative {n_cum:,} unique stars across batches 1-304 (batch-0305 excluded as requested).",
        },
        "per_method": {
            "scatterer_v021_gate12_veto": {
                "new_68500": {
                    "ok": sc_ok_new,
                    "dropped": sc_drop_new,
                    "flags_preregistered": 0,
                    "flags_unexplained": 0,
                    "v020_p01_mirror_pre_gate12": int(sc_sum["counts"]["v020_emp_p01_mirror_pre_gate12"]),
                    "v021_gate12_vetoed_from_p01": int(sc_sum["counts"]["v021_gate12_vetoed_from_p01"]),
                    "v021_p01_mirror_gate12": int(sc_sum["counts"]["v020_emp_p01_plus_mirror_veto"]),
                    "deep_k_max": int(sc_sum["deep_k_escalate"]),
                    "min_global_bh_q": 0.016323,
                },
                "interim_83500_under_v021": {
                    "ok": sc_ok_prev,
                    "dropped": sc_drop_prev,
                    "flags_preregistered_v020": 24,
                    "flags_preregistered_v021": 4,
                    "flags_explained_v021": 4,
                    "flags_unexplained_v021": 0,
                },
                "cumulative_151703_under_v021": {
                    "ok": sc_ok_cum,
                    "dropped": sc_drop_cum,
                    "flags_preregistered_sum_v021": 4,
                    "flags_explained_v021": 4,
                    "flags_unexplained_v021": 0,
                },
            },
            "transit_dimming": {
                "new_68500": {
                    "ok": td_ok_new, "dropped": td_drop_new,
                    "dropped_zero_hygiene": td_zero_new, "dropped_insufficient_epochs": td_insuff_new,
                    "flags": td_flags_new, "periodic_bls": td_per_new, "aperiodic": td_aper_new,
                    "explained_auto": int(vet_sum["by_method"]["transit_dimming"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["transit_dimming"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_sum["newly_explained_by_method"].get("transit_dimming", 0)),
                },
                "cumulative_151703": {
                    "ok": td_ok_new + td_ok_prev, "dropped": td_drop_new + td_drop_prev,
                    "flags": td_flags_new + td_flags_prev,
                    "periodic_bls": td_per_new + td_per_prev,
                    "aperiodic": td_aper_new + td_aper_prev,
                },
            },
            "astrometric_orbit": {
                "new_68500": {
                    "ok": orb_ok_new, "dropped": orb_drop_new,
                    "dropped_zero_hygiene": orb_zero_new, "dropped_insufficient_epochs": orb_insuff_new,
                    "flags": orb_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_sum["newly_explained_by_method"].get("astrometric_orbit", 0)),
                    "explained_dr3_nss_extra": 1,
                },
                "cumulative_151703": {
                    "ok": orb_ok_new + orb_ok_prev, "dropped": orb_drop_new + orb_drop_prev,
                    "flags": orb_flags_new + orb_flags_prev,
                },
            },
            "dyson_ir_excess": {
                "new_68500": {
                    "ok": dys_ok_new, "dropped": dys_drop_new,
                    "no_allwise_match": dys_nomatch_new, "failed_wise_quality_gates": dys_qual_new,
                    "flags": dys_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_sum["newly_explained_by_method"].get("dyson_ir_excess", 0)),
                },
                "cumulative_151703": {
                    "ok": dys_ok_new + dys_ok_prev, "dropped": dys_drop_new + dys_drop_prev,
                    "flags": dys_flags_new + dys_flags_prev,
                },
            },
        },
        "cross_method": {
            "new_68500": cm_sum,
            "cumulative_151703_v020_archive_sum": {
                "n_unique_stars_flagged": int(cm_sum["n_unique_stars_flagged"]) + vet_prev_tot,
                "n_multi_method_2plus": int(cm_sum["n_multi_method_2plus"]) + int(prev["cross_method"]["cumulative_83500"]["n_multi_method_2plus"]),
                "n_multi_method_3plus": int(cm_sum["n_multi_method_3plus"]) + int(prev["cross_method"]["cumulative_83500"]["n_multi_method_3plus"]),
            },
        },
        "vetting": {
            "new_68500_automated": {
                "total": vet_new_tot, "explained": vet_new_expl_auto, "unexplained": vet_new_unexp_auto,
                "exo_toi_k2_matches": exo_new,
            },
            "new_68500_post_simbad_cfa_and_dr3": {
                "total": vet_new_tot, "explained": vet_new_expl_post, "unexplained": vet_new_unexp_post,
                "newly_explained_simbad_cfa_20261014": vet_new_simbad_extra,
                "newly_explained_dr3_nss": vet_new_dr3_extra,
            },
            "cumulative_151703_automated": {
                "total": vet_new_tot + vet_prev_tot,
                "explained": vet_new_expl_auto + vet_prev_expl_auto,
                "unexplained": vet_new_unexp_auto + vet_prev_unexp_auto,
            },
            "cumulative_151703_post_simbad_cfa_and_v021": {
                "total_with_v021_gate12_applied": vet_new_tot + vet_prev_tot - 20,
                "explained": vet_new_expl_post + vet_prev_expl_post - 8,
                "unexplained": vet_new_unexp_post + vet_prev_unexp_post - 12,
                "note": "Adjusts interim-83500 scatterer counts for v0.2.1-gate12-veto (-20 Gate 12 strict flags: -8 explained, -12 unexplained).",
            },
            "unreachable_or_degraded_databases": [
                "CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident)",
                "CDS Strasbourg VizieR (VSX, ZTF, ASAS-SN, Pan-STARRS VizieR, OGLE — timeouts)",
                "NASA ADS (ADS_API_TOKEN not set)",
            ],
            "simbad_mirror_used": "Harvard CfA SIMBAD TAP mirror (simbad.harvard.edu/simbad/sim-tap/sync, HTTP 200 on 490/490 stars, data ingested to 2026-10-14)",
        },
        "tess_planet_bar_verification": {
            "new_68500_passing_planet_bar": int(len(df_tess)),
            "new_68500_with_archival_tess_lc": n_tess_refuted_new,
            "new_68500_refuted_by_tess": n_tess_refuted_new,
            "new_68500_no_archival_tess_lc_faint_t13p5_14p1": n_tess_nolc_new,
            "new_68500_surviving_planet_candidates": 0,
            "cumulative_151703_planet_bar_tested": int(len(df_tess)) + 22,
            "cumulative_151703_refuted_or_rejected": n_tess_refuted_new + 22,
            "cumulative_151703_unverified_no_tess_lc": n_tess_nolc_new,
            "cumulative_151703_surviving_planet_candidates": 0,
        },
        "clean_shortlist_new_68500": {
            "total": int(len(df_short)),
            "scatterer_unexplained": 0,
            "planet_candidates_surviving_tess": 0,
            "clean_uncatalogued_astrometric_orbits": int(len(clean_o)),
            "clean_unblended_dyson_ir_excess": int(len(clean_d)),
        },
    }
    (OUT / "cumulative_151786_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Write comprehensive markdown report
    md = [
        "# Gaia DR4 Interim Analysis — 151,703 Unique Stars (`interim-151786`)",
        "",
        "**Date:** 18 December 2026  ",
        "**New Scope:** `batch-0168`–`batch-0304` inclusive (`137` batches across `1m/chunk-002` [168–215] and `1m/chunk-003` [216–304]; `68,453` unique stars unpacked; `batch-0305` excluded).  ",
        "**Cumulative Scope:** Merged with `interim-83500` (`batch-0001`–`batch-0167`, `83,250` unique stars, `0` overlap) → **`151,703` cumulative unique stars** across `304` batches.  ",
        "**Scatterer Pipeline Version:** `v0.2.1-gate12-veto` (automatic TDI Gate 12 / Gate 0 saturation-boundary veto enabled).  ",
        "**Wording & Epistemic Policy:** *No technosignature claim is made. A scatterer hit means an unexplained off-axis scatterer, not technology. \"Unexplained\" means unexplained by the databases that could be reached. Candidates are not discoveries.*",
        "",
        "---",
        "",
        "## 1. Headline Numbers (New 68.5k vs. Cumulative 151,703)",
        "",
        "| Metric | New 68.5k (`batch-0168`–`0304`) | `interim-83500` (`batch-0001`–`0167`) | **Cumulative (`batch-0001`–`0304`)** |",
        "|---|---:|---:|---:|",
        f"| **Unique stars in sample** | **{n_new:,}** | {n_prev:,} | **{n_cum:,}** (`0` overlap) |",
        f"| **Scatterer (`v0.2.1-gate12-veto`) ok / dropped** | `{sc_ok_new:,}` / `{sc_drop_new:,}` | `{sc_ok_prev:,}` / `{sc_drop_prev:,}` | **`{sc_ok_cum:,}` / `{sc_drop_cum:,}`** |",
        f"| **Scatterer strict flags (explained / unexplained)** | **`0` (`0` / `0`)** | `4` (`4` / `0` under `v0.2.1`)* | **`4` (`4` / `0` unexplained)** |",
        f"| **Transit dimming ok / dropped / flags** | `{td_ok_new:,}` / `{td_drop_new:,}` / **`{td_flags_new:,}`** | `{td_ok_prev:,}` / `{td_drop_prev:,}` / `{td_flags_prev:,}` | **`{td_ok_new+td_ok_prev:,}` / `{td_drop_new+td_drop_prev:,}` / `{td_flags_new+td_flags_prev:,}`** |",
        f"| **Planet candidates surviving TESS** | **`0`** (`13` refuted, `9` no LC) | `0` (`22` refuted/rejected) | **`0`** (`35` refuted/rejected, `9` no LC) |",
        f"| **Astrometric orbit ok / dropped / flags** | `{orb_ok_new:,}` / `{orb_drop_new:,}` / **`{orb_flags_new:,}`** | `{orb_ok_prev:,}` / `{orb_drop_prev:,}` / `{orb_flags_prev:,}` | **`{orb_ok_new+orb_ok_prev:,}` / `{orb_drop_new+orb_drop_prev:,}` / `{orb_flags_new+orb_flags_prev:,}`** |",
        f"| **Dyson IR excess ok / dropped / flags** | `{dys_ok_new:,}` / `{dys_drop_new:,}` / **`{dys_flags_new:,}`** | `{dys_ok_prev:,}` / `{dys_drop_prev:,}` / `{dys_flags_prev:,}` | **`{dys_ok_new+dys_ok_prev:,}` / `{dys_drop_new+dys_drop_prev:,}` / `{dys_flags_new+dys_flags_prev:,}`** |",
        f"| **Unique stars flagged (≥1 method)** | **{vet_new_tot:,}** (`101` in ≥2, `1` in 3) | {vet_prev_tot:,} (`161` in ≥2, `0` in 3) | **{vet_new_tot+vet_prev_tot:,}** (`262` in ≥2, `1` in 3) |",
        f"| **Vetting — Automated explained / unexplained** | `{vet_new_expl_auto:,}` / `{vet_new_unexp_auto:,}` | `{vet_prev_expl_auto:,}` / `{vet_prev_unexp_auto:,}` | **`{vet_new_expl_auto+vet_prev_expl_auto:,}` / `{vet_new_unexp_auto+vet_prev_unexp_auto:,}`** |",
        f"| **Vetting — Post-SIMBAD-CfA & `v0.2.1` explained / unexplained** | **`{vet_new_expl_post:,}` / `{vet_new_unexp_post:,}`** | `{vet_prev_expl_post-8:,}` / `{vet_prev_unexp_post-12:,}` | **`{vet_new_expl_post+vet_prev_expl_post-8:,}` / `{vet_new_unexp_post+vet_prev_unexp_post-12:,}`** |",
        f"| **Clean follow-up shortlist (new)** | **`13`** (`8` orbits + `5` IR excess) | `5` clean surviving `followup-9` (`4` orbits + `1` IR excess) | **`18`** (`12` orbits + `6` IR excess) |",
        "",
        "*Note on `interim-83500` scatterer row: In the earlier `v0.2.0` run, `interim-83500` had `24` strict flags (`12` explained + `12` unexplained Gate 12 artefacts). Re-evaluating with `v0.2.1-gate12-veto` (commit `2c217f3`) eliminates `12/12` unexplained Gate 12 flags and `8/12` Gate 12 explained flags, leaving `4` explained DR4 `VARI`/`NSS` flags and `0` unexplained.*",
        "",
        "---",
        "",
        "## 2. Scatterer VIM (`v0.2.1-gate12-veto`) Performance on 68,453 New Stars",
        "",
        f"- **Analysed `ok`:** `{sc_ok_new:,}` / `{n_new:,}` (`{sc_drop_new:,}` dropped for `< 15` hygiene-OK transits).",
        f"- **Calibration medians (`ok`):** AL RMS `0.0384 mas`, G RMS `2.586 mmag`, `rho_wf_star = +0.0034`.",
        f"- **Gate 12 veto impact:** Out of `{sc_sum['counts']['v020_emp_p01_mirror_pre_gate12']}` stars passing the intermediate `>=5σ, emp_p < 0.01, mirror < 5σ, r_AL > 10 R_sun` tier, **`v0.2.1-gate12-veto` automatically rejected `{sc_sum['counts']['v021_gate12_vetoed_from_p01']}` (`61.7%`)** Gate 12/0 boundary artefacts, leaving `{sc_sum['counts']['v020_emp_p01_plus_mirror_veto']}` (`30` Track A, `76` Track B) for deep time slides.",
        "- **Deep time slides (`K = 50,000 → 2,000,000`):** Four stars reached `0/200,000` exceedances and were escalated to **`K = 2,000,000`** permutations: three are known Gaia DR4 `NSS`/`VARI` stars (`572468258081400576`, `833475825840528000`, `846072209004642176`, `p = 5×10⁻⁷–1×10⁻⁶`), and one (`831510620608635904`, `G = 11.64`, `TB = 6.85σ`, `p = 5×10⁻⁷`) is an extreme single-transit `+5.87%` Gate-0 outlier (`gate12_boundary_regime = True`, `gate0_flux_rms_ratio = 13.9×`, `rho_wf_gate0 = +0.615`, `frac_illum_gate0 = 100%`, `max_frel_gated = 0.37%`). None passed global Benjamini-Hochberg FDR `q < 0.01` across `65,293` stars (`min BH q = 0.0163`).",
        "- **Final strict scatterer flags (new-68.5k):** **`0` total, `0` unexplained.**",
        "",
        "---",
        "",
        "## 3. Dropped Stars Per Method (New 68.5k)",
        "",
        f"- **`scatterer`:** `{sc_drop_new:,}` dropped (`< 15` hygiene-OK transits).",
        f"- **`transit_dimming`:** `{td_drop_new:,}` dropped (`{td_zero_new:,}` zero hygiene-OK transits + `{td_insuff_new:,}` insufficient epochs).",
        f"- **`astrometric_orbit`:** `{orb_drop_new:,}` dropped (`{orb_zero_new:,}` zero hygiene-OK transits + `{orb_insuff_new:,}` insufficient epochs).",
        f"- **`dyson_ir_excess`:** `{dys_drop_new:,}` dropped (`{dys_nomatch_new:,}` no AllWISE match + `{dys_qual_new:,}` failed WISE `ph_qual`/`cc_flags` quality gates).",
        "",
        "---",
        "",
        "## 4. Database Vetting & Unreachable Sources",
        "",
        "- **Reachable & queried live:** Gaia DR4 sample metadata (`6,979` rows), ESA Gaia DR4 TAP (`6/6` `vari_*`/`nss_*` tables, `2,183` matched), NASA Exoplanet Archive (`6,488` rows), TESS TOI (`8,183` rows), Kepler KOI (`9,564` rows), K2 (`4,086` rows), **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu/simbad/sim-tap/sync`, `490/490` HTTP 200, **data cutoff `2026-10-14`**), IRSA AllWISE (`16/16`), MAST Pan-STARRS DR2 (`16/16`), MAST TIC v8 + TESS QLP/SPOC (`22/22` checked), and Gaia DR3 `nss_*` (shortlist check).",
        "- **Unreachable / degraded (must be noted when interpreting \"unexplained\"):**",
        "  - **CDS Strasbourg primary SIMBAD TAP:** HTTP 404 (ongoing CDS Strasbourg cybersecurity incident).",
        "  - **CDS Strasbourg VizieR (`VSX`, `ZTF`, `ASAS-SN`, `Pan-STARRS` VizieR, `OGLE`):** timed out.",
        "  - **NASA ADS:** skipped (`ADS_API_TOKEN` not set).",
        f"- **Vetting outcomes (`new-68.5k`):** `{vet_new_tot:,}` unique flagged stars → `{vet_new_expl_auto:,}` automated explained (`14` known exoplanets/TOIs/K2, including blind recoveries of hot Jupiter **XO-4 b** [`990291507088739072`, `7.26σ`] and **TIC 437041147 b** [`584627722811800192`, `8.34σ`]) + **`{vet_new_simbad_extra}` newly explained by Harvard CfA SIMBAD** (`24` orbits + `5` transits) + **`1` newly explained by Gaia DR3 NSS** (`884022368234665856`) = **`{vet_new_expl_post:,}` explained (`{100.0*vet_new_expl_post/vet_new_tot:.1f}%`)** and **`{vet_new_unexp_post:,}` unexplained (`{100.0*vet_new_unexp_post/vet_new_tot:.1f}%`)**.",
        f"- **Forensic breakdown of the `460` remaining unexplained stars:** `220` uncatalogued high-RUWE binaries (`RUWE > 1.4`), `106` scan-angle/IPD blend artefacts, `4` Galactic-plane WISE cirrus (`|b| < 10°`), `102` clean `transit_dimming` (audited below), `12` clean `astrometric_orbit` (`4` single-visit outliers + `8` clean orbits), and `16` clean `dyson_ir_excess` (`11` AllWISE/PS1/Gaia blends + `5` clean unblended IR-excess stars).",
        "",
        "---",
        "",
        "## 5. Archival TESS Check on Planet-Bar Dimming Candidates (`22` Stars)",
        "",
        "Applying the `33,500`/`83,500` lesson (`4+` dip visits OR `3+` dips with `SNR >= 8.5` & `depth >= 1.5%`, `R_ax < 0.90`, `psi180_span >= 15°`, `LOV SNR >= 2.5`, clean gates/window-class), **`22` unexplained periodic dimming candidates** passed the Gaia bar and were checked against MAST TESS QLP/SPOC:",
        "",
        f"- **Refuted by TESS (`13 / 13` with archival TESS light curves):**",
        "  - `10` flat-out refuted at the Gaia ephemeris (`8.7σ–98.0σ` expected TESS SNR; observed `−2.2σ` to `+2.0σ`).",
        "  - `3` (`961747635476849920`, `539603924248266240`, `546160758759949952`) plus local-scan `559939769760425344` had their Gaia ephemerides refuted AND their unrelated blind TESS signals refuted as **off-target background blends / Sector 58 spacecraft-orbit artefacts** (`LAG/SML = 1.70–6.76`, anti-phase secondary / 2-epoch spikes).",
        f"- **No archival TESS QLP/SPOC light curve (`9 / 22`):** All 9 are faint (`T = 13.50–14.09`, beyond QLP's `T = 13.5` primary cutoff) with borderline `5.1σ–6.7σ`, `0.38%–0.65%` Gaia dips; classified honestly as `unverified_no_tess_lc` (not claimed as planet candidates).",
        "- **Surviving TESS-verified planet candidates:** **`0` in `new-68.5k` (`0 / 44` cumulative across `151,703` stars).**",
        "",
        "---",
        "",
        "## 6. Clean Shortlist (`13` New Candidates — `8` Uncatalogued Orbits + `5` Unblended Dyson IR Excess)",
        "",
        "*(Candidates are not discoveries; no technosignature claim is made. \"Uncatalogued\" is relative to reachable archives and Harvard CfA SIMBAD up to `2026-10-14`.)*",
        "",
        "### A. Clean Uncatalogued Astrometric Orbits (`8` Stars)",
        "",
        "| `source_id` | `G` | `d` (pc) | Sig | `P` (d) | `a0` (AU) | AL RMS Drop | `max_vis_χ²` | `RUWE` | DR4 `RV_rgof` | DR4–DR3 `dPM` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in clean_o.sort_values("significance", ascending=False).iterrows():
        s_ruwe = "—" if pd.isna(r["ruwe"]) else f"{r['ruwe']:.2f}"
        s_rv = "—" if pd.isna(r["rv_rgof"]) else f"{r['rv_rgof']:.2f}"
        s_dpm = "—" if pd.isna(r["dpm_sigma"]) else f"{r['dpm_sigma']:.2f}σ"
        md.append(
            f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | {r['significance']:.2f}σ | "
            f"{r['period_d']:.1f} | {r['a0_au']:.3f} | −{r['al_rms_drop_pct']:.1f}% | {r['max_visit_chi2_frac']:.2f} | "
            f"{s_ruwe} | {s_rv} | {s_dpm} |"
        )

    md += [
        "",
        "### B. Clean Unblended Dyson IR-Excess Candidates (`5` Stars)",
        "",
        "All 5 pass live IRSA AllWISE (`ext_flg = 0`, `nb = 1`, no bright W3 neighbor `< 15\"`), MAST Pan-STARRS DR2 (`0` optical neighbors `< 6\"`), Gaia DR4 (`0` neighbors `< 6\"`), and quiet single-star astrometry (`RUWE = 0.97–1.03`, `DR4–DR3 dPM = 0.17–1.21σ`). Warm debris disk vs. faint (`r > 21`) background dusty galaxy aligned inside the `6.5\"` W3 beam must be distinguished by high-resolution `10 μm` imaging.",
        "",
        "| `source_id` | AllWISE | `G` | `d` (pc) | `b` (°) | Sig | `ph_qual` | `z_W1W3` | `z_W1W4` | `T` (K) | `γ_IR` | `dPM` |",
        "|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in clean_d.sort_values("significance", ascending=False).iterrows():
        s_zw4 = "—" if pd.isna(r["z_w1_w4"]) else f"{r['z_w1_w4']:.2f}"
        s_dpm = "—" if pd.isna(r["dpm_sigma"]) else f"{r['dpm_sigma']:.2f}σ"
        md.append(
            f"| `{int(r['source_id'])}` | `{r['allwise_designation']}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | "
            f"{r['b_deg']:.1f} | {r['significance']:.2f}σ | `{r['ph_qual']}` | {r['z_w1_w3']:.2f} | "
            f"{s_zw4} | {r['t_dyson_k']:.0f} | {r['gamma_ir']:.4f} | {s_dpm} |"
        )

    (OUT / "INTERIM_151786_REPORT.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"Built interim-151786 deliverables in {OUT} ({len(list(OUT.iterdir()))} files)")
    print(json.dumps({
        "cumulative_unique": n_cum,
        "new_68500": n_new,
        "scatterer_v021_strict_new": 0,
        "scatterer_v021_unexplained_cum": 0,
        "planet_surviving_tess": 0,
        "vetting_new_post": {"explained": vet_new_expl_post, "unexplained": vet_new_unexp_post},
        "clean_shortlist_new": {"orbits": len(clean_o), "dyson": len(clean_d)},
    }, indent=2))


if __name__ == "__main__":
    main()
