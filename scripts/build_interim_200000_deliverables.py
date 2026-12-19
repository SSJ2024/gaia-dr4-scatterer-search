"""Build all interim-200000 deliverables (new 50,473 stars from batches 305-405 +
cumulative 202,176 unique stars merging with interim-151786) under interim-200000/.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-200000-work")
RES = WORK / "results"
AUDIT = WORK / "audit"
OUT = REPO / "interim-200000"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> None:
    prev = json.loads((REPO / "interim-151786" / "cumulative_151786_summary.json").read_text(encoding="utf-8"))
    sc_sum = json.loads((RES / "scatterer_summary.json").read_text(encoding="utf-8"))
    g12_cmp = json.loads((RES / "scatterer_pre_vs_post_gate12.json").read_text(encoding="utf-8"))
    bm_sum = json.loads((RES / "benchmark_summary.json").read_text(encoding="utf-8"))
    cm_sum = json.loads((RES / "cross_method_summary.json").read_text(encoding="utf-8"))
    vet_sum = json.loads((RES / "vetting_summary.json").read_text(encoding="utf-8"))
    sim_sum = json.loads((AUDIT / "simbad_cfa_new50k200_summary.json").read_text(encoding="utf-8"))

    # Load key tables
    s50 = pd.read_csv(WORK / "00-sample" / "sample-new50k200.csv")
    w50 = pd.read_csv(WORK / "00-sample" / "wise-crossmatch.csv")
    vet = pd.read_csv(RES / "vetted_candidates.csv")
    u397 = pd.read_csv(AUDIT / "unexplained_forensic_new50k200.csv")
    td_ep = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")
    df_tess = pd.read_csv(AUDIT / "tess_planet_bar_verification.csv")
    df_orb = pd.read_csv(AUDIT / "clean_orbits_audit.csv")
    df_dys = pd.read_csv(AUDIT / "clean_dyson_audit.csv")

    # Apply the 1078944957836706048 TESS blend refutation explicitly into df_tess
    # (exact Gaia P=0.7576d refuted at -0.15sig vs 18.3sig expected; blind 14.472d is single-event
    #  n_transits_covered=1 Sector 14 scattered-light/blend artefact with LAG/SML=3.04 & centroid shift=6.51sig)
    m_blend = df_tess["source_id"] == 1078944957836706048
    df_tess.loc[m_blend, "tess_verdict"] = "refuted_by_tess_blend"
    df_tess.loc[m_blend, "tess_note"] = (
        "Gaia P=0.7576d refuted (-0.15sig vs 18.3sig exp); blind TESS P=14.472d is single-event "
        "(n_transits=1) Sector-14 blend/scattered-light spike (SML=32,773 vs LAG=99,556 ppm, "
        "LAG/SML=3.04, centroid shift=6.51sig)"
    )
    df_tess.to_csv(AUDIT / "tess_planet_bar_verification.csv", index=False)

    # Update vetted_candidates.csv with VizieR-CfA (+26) and Gaia DR3 NSS (+1: 1262126172005336704)
    viz_expl_map = dict(
        zip(
            u397.loc[u397["vizier_cfa_explains"] == True, "source_id"].astype(int),
            u397.loc[u397["vizier_cfa_explains"] == True, "diagnostic_reason"],
        )
    )
    sim_expl_map = dict(
        zip(
            u397.loc[u397["simbad_cfa_explains"] == True, "source_id"].astype(int),
            u397.loc[u397["simbad_cfa_explains"] == True, "diagnostic_reason"],
        )
    )
    vet_upd = vet.copy()
    for idx in vet_upd.index:
        sid = int(vet_upd.at[idx, "source_id"])
        if vet_upd.at[idx, "verdict"] != "unexplained":
            continue
        if sid in sim_expl_map:
            vet_upd.at[idx, "verdict"] = "explained"
            db_old = "" if pd.isna(vet_upd.at[idx, "matched_databases"]) else str(vet_upd.at[idx, "matched_databases"])
            vet_upd.at[idx, "matched_databases"] = (db_old + ";simbad_cfa_20261014").strip(";")
            kc_old = "" if pd.isna(vet_upd.at[idx, "known_classification"]) else str(vet_upd.at[idx, "known_classification"])
            vet_upd.at[idx, "known_classification"] = (kc_old + " | " + sim_expl_map[sid]).strip(" | ")
        elif sid in viz_expl_map:
            vet_upd.at[idx, "verdict"] = "explained"
            db_old = "" if pd.isna(vet_upd.at[idx, "matched_databases"]) else str(vet_upd.at[idx, "matched_databases"])
            vet_upd.at[idx, "matched_databases"] = (db_old + ";vizier_cfa").strip(";")
            kc_old = "" if pd.isna(vet_upd.at[idx, "known_classification"]) else str(vet_upd.at[idx, "known_classification"])
            vet_upd.at[idx, "known_classification"] = (kc_old + " | " + viz_expl_map[sid]).strip(" | ")
        elif sid == 1262126172005336704:
            vet_upd.at[idx, "verdict"] = "explained"
            vet_upd.at[idx, "matched_databases"] = "gaia_dr3_nss_acceleration_astro"
            vet_upd.at[idx, "known_classification"] = "DR3_NSS:Acceleration9 (gaiadr3.nss_acceleration_astro, sig=22.05)"
    vet_upd.to_csv(OUT / "vetted_candidates.csv", index=False)

    # Build clean shortlist of 14 new candidates (9 clean low-RUWE uncatalogued orbits + 5 clean unblended Dyson IR-excess)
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
            "key_signal": f"P={r['period_d']:.1f}d, e={r['eccentricity']:.2f}, a0={r['a0_mas']:.3f}mas ({r['a0_au']:.4f}AU), AL_RMS -{r['al_rms_drop_pct']:.1f}%, max_vis={r['max_visit_chi2_frac']:.2f}",
            "independent_evidence": f"DR4_RUWE={r['ruwe']}, DR3_RUWE={r['dr3_ruwe']}, RV_rgof={r['rv_rgof']}, DR4-DR3_dPM={r['dpm_sigma']}sig",
            "status_note": "Uncatalogued in Gaia DR4/DR3 NSS and Harvard CfA VizieR (VSX/ASAS-SN/ZTF/SB9/WDS); SIMBAD-CfA timed out during run; candidate astrometric binary, not a discovery.",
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
            "independent_evidence": f"b={r['b_deg']}deg, ext=0, nb=1, gaia_nb6=0, ps1_nb6=0, SDSS16_gal<12\"=0, RUWE={r['ruwe']}, dPM={r['dpm_sigma']}sig",
            "status_note": "Unblended in AllWISE/PS1/Gaia/SDSS16, uncatalogued in DR4/DR3 & VizieR-CfA; debris disk vs faint obscured background galaxy (no technosignature claim).",
        })
    df_short = pd.DataFrame(short_rows).sort_values(["method", "significance"], ascending=[True, False]).reset_index(drop=True)
    df_short.to_csv(OUT / "clean_shortlist_14.csv", index=False)

    # Copy standard result files into interim-200000/
    copy_map = [
        (RES / "scatterer_candidates.csv", OUT / "scatterer_candidates.csv"),
        (RES / "scatterer_v020_p01_mirror.csv", OUT / "scatterer_v021_p01_mirror_gate12.csv"),
        (RES / "scatterer_summary.json", OUT / "scatterer_summary.json"),
        (RES / "scatterer_pre_vs_post_gate12.json", OUT / "scatterer_pre_vs_post_gate12.json"),
        (RES / "transit_dimming_candidates.csv", OUT / "transit_dimming_candidates.csv"),
        (RES / "astrometric_orbit_candidates.csv", OUT / "astrometric_orbit_candidates.csv"),
        (RES / "dyson_ir_excess_candidates.csv", OUT / "dyson_ir_excess_candidates.csv"),
        (RES / "cross_method_candidates.csv", OUT / "cross_method_candidates.csv"),
        (RES / "cross_method_summary.json", OUT / "cross_method_summary.json"),
        (RES / "benchmark_summary.json", OUT / "benchmark_summary.json"),
        (RES / "vetting_summary.json", OUT / "vetting_summary.json"),
        (RES / "unexplained_priority_candidates.csv", OUT / "unexplained_priority_candidates.csv"),
        (AUDIT / "simbad_cfa_new50k200_summary.json", OUT / "simbad_cfa_new50k200_summary.json"),
        (AUDIT / "unexplained_forensic_new50k200.csv", OUT / "unexplained_forensic_new50k200.csv"),
        (AUDIT / "clean_transit_epoch_diagnostics.csv", OUT / "clean_transit_epoch_diagnostics.csv"),
        (AUDIT / "tess_planet_bar_verification.csv", OUT / "tess_planet_bar_29_verification.csv"),
        (AUDIT / "clean_orbits_audit.csv", OUT / "clean_orbits_13_audit.csv"),
        (AUDIT / "clean_dyson_audit.csv", OUT / "clean_dyson_16_audit.csv"),
        (WORK / "prep_unpack_summary.json", OUT / "prep_unpack_summary.json"),
    ]
    for src, dst in copy_map:
        if src.exists():
            shutil.copy2(src, dst)

    # Exact per-method & cumulative numbers
    n_new = int(len(s50))
    n_prev = int(prev["scope"]["cumulative_151786_unique_stars"])
    n_cum = n_new + n_prev  # 50,473 + 151,703 = 202,176 (0 overlap verified)

    sc_ok_new = int(sc_sum["n_stars_ok"])
    sc_drop_new = n_new - sc_ok_new
    sc_ok_prev = int(prev["per_method"]["scatterer_v021_gate12_veto"]["cumulative_151703_under_v021"]["ok"])
    sc_drop_prev = int(prev["per_method"]["scatterer_v021_gate12_veto"]["cumulative_151703_under_v021"]["dropped"])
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
    td_prev = prev["per_method"]["transit_dimming"]["cumulative_151703"]

    orb_m = bm_sum["methods"]["astrometric_orbit"]
    orb_ok_new = int(orb_m["n_stars_ok"])
    orb_drop_new = n_new - orb_ok_new
    orb_zero_new = n_new - int(orb_m["n_stars_total"])
    orb_insuff_new = int(orb_m["n_stars_total"]) - orb_ok_new
    orb_flags_new = int(orb_m["n_candidates_fdr"])
    orb_prev = prev["per_method"]["astrometric_orbit"]["cumulative_151703"]

    dys_m = bm_sum["methods"]["dyson_ir_excess"]
    dys_ok_new = int(dys_m["n_stars_ok_wise"])
    dys_drop_new = n_new - dys_ok_new
    dys_nomatch_new = n_new - int(len(w50))
    dys_qual_new = int(len(w50)) - dys_ok_new
    dys_flags_new = int(dys_m["n_candidates_fdr"])
    dys_prev = prev["per_method"]["dyson_ir_excess"]["cumulative_151703"]

    # Vetting breakdown
    vet_new_tot = int(vet_sum["n_candidates_vetted"])
    vet_new_expl_auto = int(vet_sum["n_explained"])
    vet_new_unexp_auto = int(vet_sum["n_unexplained"])
    vet_new_ext_extra = int(sim_sum["n_newly_explained_external_mirrors_total"])
    vet_new_dr3_extra = 1  # 1262126172005336704
    vet_new_expl_post = vet_new_expl_auto + vet_new_ext_extra + vet_new_dr3_extra
    vet_new_unexp_post = vet_new_tot - vet_new_expl_post

    vet_prev_auto = prev["vetting"]["cumulative_151703_automated"]
    vet_prev_post = prev["vetting"]["cumulative_151703_post_simbad_cfa_and_v021"]

    n_tess_pb_new = int(len(df_tess))
    n_tess_ref_pure = int((df_tess["tess_verdict"] == "refuted_by_tess").sum())
    n_tess_ref_blend = int((df_tess["tess_verdict"] == "refuted_by_tess_blend").sum())
    n_tess_ref_new = n_tess_ref_pure + n_tess_ref_blend
    n_tess_nolc_new = int((df_tess["tess_verdict"] == "no_archival_tess_lc").sum())
    n_tess_surv_new = n_tess_pb_new - n_tess_ref_new - n_tess_nolc_new

    exo_new = int(vet["matched_databases"].fillna("").str.contains("exo|toi|koi|k2|tess", case=False, regex=True).sum())

    summary = {
        "scope": {
            "new_50500_batches": "batch-0305..batch-0405 (101 batches in chunk-003; batch-0406 excluded)",
            "interim_151786_batches": "batch-0001..batch-0304 (304 batches)",
            "cumulative_batches": "batch-0001..batch-0405 (405 batches)",
            "overlap_stars": 0,
            "new_50500_stars": n_new,
            "interim_151786_stars": n_prev,
            "cumulative_202176_unique_stars": n_cum,
            "note_completeness": f"{n_new:,} / 50,500 nominal stars unpacked in batches 305-405 ({100.0*n_new/50500:.2f}%); cumulative {n_cum:,} unique stars across batches 1-405 (batch-0406+ excluded as requested).",
        },
        "per_method": {
            "scatterer_v021_gate12_veto": {
                "new_50500": {
                    "ok": sc_ok_new,
                    "dropped": sc_drop_new,
                    "flags_strict_pre_gate12": int(g12_cmp["pre_gate12_strict_total"]),
                    "gate12_killed_from_strict": int(g12_cmp["gate12_killed_from_strict"]),
                    "flags_strict_post_gate12_v021": int(sc_sum["counts"]["strict_5sig_global_bh_q01_mirror"]),
                    "flags_explained_post_gate12_auto": int(vet_sum["by_method"]["scatterer"]["explained"]),
                    "flags_unexplained_post_gate12_auto": int(vet_sum["by_method"]["scatterer"]["unexplained"]),
                    "flags_unexplained_clean_after_epoch_audit": 0,
                    "note_automated_unexplained_1": "1048566482354147072 (G=11.06, 29.0sig, DR4 RUWE=1.71, DR3 RUWE=2.22, chunk_binary_ridge): epoch audit proves all brightenings (+1.1% to +2.85%) occur exclusively on gate_mode=12/0 transits over a gate_mode=10 baseline with zero BP/RP brightening (<0.005 mag) — a bright Gate 10->12/0 TDI-gate edge-case artefact on an uncatalogued binary, not a physical scatterer.",
                    "v020_p01_mirror_pre_gate12": int(sc_sum["counts"]["v020_emp_p01_mirror_pre_gate12"]),
                    "v021_gate12_vetoed_from_p01": int(sc_sum["counts"]["v021_gate12_vetoed_from_p01"]),
                    "v021_p01_mirror_gate12": int(sc_sum["counts"]["v020_emp_p01_plus_mirror_veto"]),
                    "deep_k_max": int(sc_sum["deep_k_escalate"]),
                },
                "cumulative_202176_under_v021": {
                    "ok": sc_ok_cum,
                    "dropped": sc_drop_cum,
                    "flags_strict_post_gate12_v021": 4 + int(sc_sum["counts"]["strict_5sig_global_bh_q01_mirror"]),
                    "flags_explained_v021": 4 + int(vet_sum["by_method"]["scatterer"]["explained"]),
                    "flags_unexplained_auto_v021": int(vet_sum["by_method"]["scatterer"]["unexplained"]),
                    "flags_unexplained_clean_physical": 0,
                },
            },
            "transit_dimming": {
                "new_50500": {
                    "ok": td_ok_new,
                    "dropped": td_drop_new,
                    "dropped_zero_hygiene": td_zero_new,
                    "dropped_insufficient_epochs": td_insuff_new,
                    "flags": td_flags_new,
                    "periodic_bls": td_per_new,
                    "aperiodic": td_aper_new,
                    "explained_auto": int(vet_sum["by_method"]["transit_dimming"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["transit_dimming"]["unexplained"]),
                },
                "cumulative_202176": {
                    "ok": td_ok_new + int(td_prev["ok"]),
                    "dropped": td_drop_new + int(td_prev["dropped"]),
                    "flags": td_flags_new + int(td_prev["flags"]),
                    "periodic_bls": td_per_new + int(td_prev["periodic_bls"]),
                    "aperiodic": td_aper_new + int(td_prev["aperiodic"]),
                },
            },
            "astrometric_orbit": {
                "new_50500": {
                    "ok": orb_ok_new,
                    "dropped": orb_drop_new,
                    "dropped_zero_hygiene": orb_zero_new,
                    "dropped_insufficient_epochs": orb_insuff_new,
                    "flags": orb_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["unexplained"]),
                    "explained_dr3_nss_extra": 1,
                },
                "cumulative_202176": {
                    "ok": orb_ok_new + int(orb_prev["ok"]),
                    "dropped": orb_drop_new + int(orb_prev["dropped"]),
                    "flags": orb_flags_new + int(orb_prev["flags"]),
                },
            },
            "dyson_ir_excess": {
                "new_50500": {
                    "ok": dys_ok_new,
                    "dropped": dys_drop_new,
                    "no_allwise_match": dys_nomatch_new,
                    "failed_wise_quality_gates": dys_qual_new,
                    "flags": dys_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["unexplained"]),
                },
                "cumulative_202176": {
                    "ok": dys_ok_new + int(dys_prev["ok"]),
                    "dropped": dys_drop_new + int(dys_prev["dropped"]),
                    "flags": dys_flags_new + int(dys_prev["flags"]),
                },
            },
        },
        "cross_method": {
            "new_50500": cm_sum,
            "cumulative_202176_v021": {
                "n_unique_stars_flagged": int(vet_prev_post["total_with_v021_gate12_applied"]) + int(cm_sum["n_unique_stars_flagged"]),
                "n_multi_method_2plus": int(prev["cross_method"]["cumulative_151703_v020_archive_sum"]["n_multi_method_2plus"]) + int(cm_sum["n_multi_method_2plus"]),
                "n_multi_method_3plus": int(prev["cross_method"]["cumulative_151703_v020_archive_sum"]["n_multi_method_3plus"]) + int(cm_sum["n_multi_method_3plus"]),
            },
        },
        "vetting": {
            "new_50500_automated": {
                "total": vet_new_tot,
                "explained": vet_new_expl_auto,
                "unexplained": vet_new_unexp_auto,
                "exo_toi_k2_matches": exo_new,
            },
            "new_50500_post_mirrors_and_dr3": {
                "total": vet_new_tot,
                "explained": vet_new_expl_post,
                "unexplained": vet_new_unexp_post,
                "newly_explained_vizier_cfa": int(sim_sum["n_newly_explained_by_vizier_cfa_only"]),
                "newly_explained_simbad_cfa_20261014": int(sim_sum["n_newly_explained_by_simbad_cfa"]),
                "newly_explained_dr3_nss": vet_new_dr3_extra,
            },
            "cumulative_202176_automated": {
                "total": int(vet_prev_auto["total"]) + vet_new_tot,
                "explained": int(vet_prev_auto["explained"]) + vet_new_expl_auto,
                "unexplained": int(vet_prev_auto["unexplained"]) + vet_new_unexp_auto,
            },
            "cumulative_202176_post_mirrors_and_v021": {
                "total_with_v021_gate12_applied": int(vet_prev_post["total_with_v021_gate12_applied"]) + vet_new_tot,
                "explained": int(vet_prev_post["explained"]) + vet_new_expl_post,
                "unexplained": int(vet_prev_post["unexplained"]) + vet_new_unexp_post,
            },
            "unreachable_or_degraded_databases": [
                "CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident)",
                "CDS Strasbourg primary VizieR (timeouts — ongoing cybersecurity incident)",
                "Harvard CfA SIMBAD mirror (simbad.harvard.edu, cutoff 2026-10-14 — answered HTTP 200 on first 50/397 stars, then timed out under heavy load)",
                "NASA ADS (ADS_API_TOKEN not set)",
            ],
            "external_mirrors_used": [
                "Harvard CfA VizieR mirror (vizier.cfa.harvard.edu — HTTP 200 on 397/397 stars across VSX, ASAS-SN, ZTF, SB9, WDS + SDSS DR16/GLADE/HyperLEDA on clean Dyson stars)",
                "Harvard CfA SIMBAD mirror (simbad.harvard.edu, cutoff 2026-10-14 — HTTP 200 on 50/397 stars before read timeouts)",
            ],
        },
        "tess_planet_bar_verification": {
            "new_50500_passing_planet_bar": n_tess_pb_new,
            "new_50500_with_archival_tess_lc": n_tess_ref_new + n_tess_surv_new,
            "new_50500_refuted_by_tess_total": n_tess_ref_new,
            "new_50500_refuted_by_tess_flat": n_tess_ref_pure,
            "new_50500_refuted_by_tess_blend": n_tess_ref_blend,
            "new_50500_no_archival_tess_lc_unverified": n_tess_nolc_new,
            "new_50500_surviving_planet_candidates": n_tess_surv_new,
            "cumulative_202176_planet_bar_tested": int(prev["tess_planet_bar_verification"]["cumulative_151703_planet_bar_tested"]) + n_tess_pb_new,
            "cumulative_202176_refuted_or_rejected": int(prev["tess_planet_bar_verification"]["cumulative_151703_refuted_or_rejected"]) + n_tess_ref_new,
            "cumulative_202176_unverified_no_tess_lc": int(prev["tess_planet_bar_verification"]["cumulative_151703_unverified_no_tess_lc"]) + n_tess_nolc_new,
            "cumulative_202176_surviving_planet_candidates": 0,
        },
        "clean_shortlist": {
            "new_50500": {
                "total": int(len(df_short)),
                "scatterer_unexplained_clean": 0,
                "planet_candidates_surviving_tess": 0,
                "clean_uncatalogued_astrometric_orbits": int(len(clean_o)),
                "clean_unblended_dyson_ir_excess": int(len(clean_d)),
            },
            "cumulative_202176_surviving_post_followups": {
                "total": 5 + 12 + int(len(df_short)),
                "from_interim_83500_post_followup_9": {"total": 5, "orbits": 4, "dyson_ir_excess": 1, "note": "4 of original 9 refuted in followup-9"},
                "from_interim_151786_post_followup_13": {"total": 12, "orbits": 8, "dyson_ir_excess": 4, "note": "1 of original 13 (844901091682648320) compromised by 8.64\" SDSS galaxy in followup-13; 1 orbit (843677472680850432) is a real binary with aliased pipeline period"},
                "from_interim_200000_new": {"total": int(len(df_short)), "orbits": int(len(clean_o)), "dyson_ir_excess": int(len(clean_d))},
                "totals_by_method": {
                    "scatterer": 0,
                    "planet_candidates_surviving_tess": 0,
                    "astrometric_orbit": 4 + 8 + int(len(clean_o)),
                    "dyson_ir_excess": 1 + 4 + int(len(clean_d)),
                },
            },
        },
    }
    (OUT / "cumulative_200000_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Build clean markdown report INTERIM_200000_REPORT.md
    lines = [
        "# Gaia DR4 Interim 200,000 Analysis Report",
        "",
        "**Date:** 19 December 2026  ",
        "**Scope:** New batches `batch-0305` through `batch-0405` inclusive (`101` batches, `50,473` unique stars unpacked; `batch-0406`+ excluded) merged with `interim-151786` (`batch-0001`–`batch-0304`, `151,703` unique stars; `0` overlap) for **`202,176` cumulative unique stars**.",
        "",
        "> **Scope & Wording Notice:** No technosignature claim and no planet claim are made in this report. Every flagged target is a candidate only. \"Unexplained\" means unexplained by the catalogues that were reachable at runtime (see Section 5 for degraded/unreachable services).",
        "",
        "## 1. Headline Numbers (New 50,473 vs. Cumulative 202,176)",
        "",
        "| Metric | New (`batch-0305`–`0405`) | Cumulative (`batch-0001`–`0405`) |",
        "|---|---:|---:|",
        f"| Unique stars analysed | **{n_new:,}** (101 batches) | **{n_cum:,}** (405 batches, 0 overlap) |",
        f"| Scatterer `v0.2.1` ok / dropped | {sc_ok_new:,} / {sc_drop_new:,} | {sc_ok_cum:,} / {sc_drop_cum:,} |",
        f"| Scatterer strict flags **before** Gate 12 veto (`v0.2.0`) | **{g12_cmp['pre_gate12_strict_total']}** ({g12_cmp['gate12_killed_from_strict']} killed directly by Gate 12) | — (30 new + 20 in `1–167` Gate 12 artefacts) |",
        f"| Scatterer strict flags **after** Gate 12 veto (`v0.2.1`, `K=2M`) | **5** (4 DR4 VARI/NSS + 1 Gate 10→12/0 edge case) | **9** (8 DR4 VARI/NSS + 1 Gate 10→12/0 edge case) |",
        f"| Scatterer **unexplained** after Gate 12 veto (`v0.2.1`) | **1** automated (`1048566482354147072`, Gate 10→12/0 artefact) → **0 clean physical** | **1** automated → **0 clean physical** |",
        f"| Transit dimming ok / dropped / flags | {td_ok_new:,} / {td_drop_new:,} / **{td_flags_new:,}** ({td_per_new:,} BLS, {td_aper_new} aper.) | {td_ok_new + int(td_prev['ok']):,} / {td_drop_new + int(td_prev['dropped']):,} / **{td_flags_new + int(td_prev['flags']):,}** |",
        f"| Planet-bar candidates → TESS outcomes | **{n_tess_pb_new}** tested: **{n_tess_ref_new}** refuted ({n_tess_ref_pure} flat + {n_tess_ref_blend} blends), **{n_tess_nolc_new}** no TESS LC (unverified), **0** surviving | **73** tested: **54** refuted/rejected, **19** no TESS LC (unverified), **0** surviving |",
        f"| Astrometric orbit ok / dropped / flags | {orb_ok_new:,} / {orb_drop_new:,} / **{orb_flags_new:,}** | {orb_ok_new + int(orb_prev['ok']):,} / {orb_drop_new + int(orb_prev['dropped']):,} / **{orb_flags_new + int(orb_prev['flags']):,}** |",
        f"| Dyson IR excess ok / dropped / flags | {dys_ok_new:,} / {dys_drop_new:,} / **{dys_flags_new:,}** | {dys_ok_new + int(dys_prev['ok']):,} / {dys_drop_new + int(dys_prev['dropped']):,} / **{dys_flags_new + int(dys_prev['flags']):,}** |",
        f"| Unique stars flagged (≥1 method, `v0.2.1`) | **{cm_sum['n_unique_stars_flagged']:,}** ({cm_sum['n_multi_method_2plus']} in ≥2, {cm_sum['n_multi_method_3plus']} in 3) | **{summary['cross_method']['cumulative_202176_v021']['n_unique_stars_flagged']:,}** ({summary['cross_method']['cumulative_202176_v021']['n_multi_method_2plus']} in ≥2, {summary['cross_method']['cumulative_202176_v021']['n_multi_method_3plus']} in 3) |",
        f"| Vetting (automated): explained / unexplained | **{vet_new_expl_auto:,}** / **{vet_new_unexp_auto:,}** | **{summary['vetting']['cumulative_202176_automated']['explained']:,}** / **{summary['vetting']['cumulative_202176_automated']['unexplained']:,}** |",
        f"| Vetting (post-mirrors + DR3 NSS + `v0.2.1`): explained / unexplained | **{vet_new_expl_post:,}** / **{vet_new_unexp_post:,}** | **{summary['vetting']['cumulative_202176_post_mirrors_and_v021']['explained']:,}** / **{summary['vetting']['cumulative_202176_post_mirrors_and_v021']['unexplained']:,}** |",
        f"| Clean shortlist (surviving archival & epoch audits) | **14** (9 orbits, 5 IR excess, 0 scatterers, 0 planets) | **31** surviving post-follow-ups (21 orbits, 10 IR excess, 0 scatterers, 0 planets) |",
        "",
        "## 2. Scatterer VIM Pipeline (`v0.2.1-gate12-veto`): Pre- vs. Post-Gate-12 Audit",
        "",
        f"- **Sample:** `{sc_ok_new:,}` / `{n_new:,}` stars analysed (`{sc_drop_new:,}` dropped with `< 15` hygiene-passing transits). Calibration medians: `al_rms_m1 = 0.0393 mas`, `g_mmag_rms = 2.536 mmag`, `rho_wf_star = -0.0007`.",
        f"- **Intermediate tier (`p < 0.01 + mirror veto`):** `{sc_sum['counts']['v020_emp_p01_mirror_pre_gate12']}` pre-Gate-12 → **`{sc_sum['counts']['v021_gate12_vetoed_from_p01']}` (`71.1%`) automatically removed by Gate 12 veto `v0.2.1`** → `{sc_sum['counts']['v020_emp_p01_plus_mirror_veto']}` surviving (`36` Track A, `77` Track B).",
        f"- **Strict preregistered bar BEFORE Gate 12 veto (`v0.2.0`):** **`{g12_cmp['pre_gate12_strict_total']}` strict flags** (`0` Track A, `{g12_cmp['pre_gate12_strict_tb']}` Track B), of which **`{g12_cmp['gate12_killed_from_strict']}`** were Gate 12 artefacts hitting `0/200,000` exceedances (and `2` non-Gate-12 stars dropped above BH `q = 0.01` once Gate 12 inflation of the BH rank was removed).",
        f"- **Strict preregistered bar AFTER Gate 12 veto (`v0.2.1`, deep slides `K = 50,000 → 2,000,000`):** **`5` strict flags** (`0` Track A, `5` Track B):",
        "  - `1046278570454716288` (`G=13.64`, `237.9σ`, `q=0.0096`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.",
        "  - `1184990277355214336` (`G=13.61`, `31.0σ`, `q=0.0060`): **Explained** — Gaia DR4 `non_single_star = 8` (`RUWE = 1.87`).",
        "  - `1039174179151356416` (`G=13.12`, `23.8σ`, `q=0.0060`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.",
        "  - `1072812603531573120` (`G=13.60`, `19.6σ`, `q=0.0060`): **Explained** — Gaia DR4 `non_single_star = 8`.",
        "  - `1048566482354147072` (`G=11.06`, `29.0σ`, `q=0.0060`, `DR4 RUWE = 1.71`, `DR3 RUWE = 2.22`, `non_single_star = 0`, `chunk_binary_ridge`): **Automated unexplained (`1`), refuted by epoch audit as a Gate 10→12/0 TDI-gate edge-case artefact.** Its baseline gate at `G = 11.06` is `gate_mode = 10` (`91` transits, median `f_rel = +0.00001`), while all `12` brightest transits (`f_rel = +1.1%` to `+2.85%`) occur exclusively on `gate_mode = 12` (`12` transits, median `+1.41%`) or `gate_mode = 0` (`5` transits, median `+2.03%`) with `n_unique_gates_transit = 2–3` and **zero BP/RP brightening (`< 0.005 mag`)**. It slipped past `v0.2.1` only because `v0.2.1` assumed a `gate_mode = 0` baseline (`G ~ 11.8–13.0`). Recommended future `v0.2.2` hardening: generalize the Gate 12 veto to require brightening on `gate_mode == source_gate_baseline`. **Clean unexplained physical scatterers: `0` (new and cumulative).**",
        "",
        "## 3. Transit Dimming & Archival TESS Verification (All 29 Planet-Bar Candidates)",
        "",
        f"- `48,297` stars ok (`2,176` dropped: `1,782` zero hygiene-ok epochs + `394` insufficient epochs), `{td_flags_new:,}` FDR flags (`{td_per_new:,}` periodic BLS, `{td_aper_new}` aperiodic).",
        f"- Automated vetting explained `{vet_sum['by_method']['transit_dimming']['explained']:,}` (`{vet_sum['by_method']['transit_dimming']['unexplained']}` automated unexplained). After VizieR-CfA vetting and forensic cuts, `140` clean unexplained `transit_dimming` stars remained, of which **`{n_tess_pb_new}`** passed the `interim-33500` planet bar.",
        f"- **Archival MAST TESS QLP/SPOC verification across all `{n_tess_pb_new}` candidates:**",
        f"  - **`{n_tess_ref_pure}` `refuted_by_tess`:** TESS precision rules out the Gaia BLS signal at `5.3σ–59.3σ` expected SNR (`exact_snr = -2.9` to `+0.8σ`).",
        f"  - **`{n_tess_ref_blend}` `refuted_by_tess_blend`:** Gaia ephemeris refuted (`exact_snr = -2.7` to `-0.15σ` vs `18.3σ–50.8σ` expected), and blind TESS signals are off-target aperture blends or single-event scattered-light spikes (`LAG/SML = 1.57, 2.01, 2.21, 3.04`).",
        f"  - **`{n_tess_nolc_new}` `no_archival_tess_lc` (unverified):** All faint (`G = 14.33–14.90`, `T = 13.58–14.12`) with no QLP/SPOC light curve on MAST. Not claimed as planet candidates.",
        "  - **`0` surviving planet candidates** (cumulative across `202,176` stars: `73` tested, `54` refuted/rejected, `19` faint no TESS LC unverified, **`0` surviving**).",
        "",
        "| `source_id` | TIC | G | T | Gaia P (d) | Depth (ppm) | TESS | Sec | Exp SNR | Exact SNR | Verdict |",
        "|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|",
    ]
    for _, r in df_tess.iterrows():
        exp_s = f"{r['exp_tess_snr']:.1f}" if pd.notna(r.get("exp_tess_snr")) else "—"
        ex_s = f"{r['exact_snr']:.2f}" if pd.notna(r.get("exact_snr")) else "—"
        tmag_s = f"{r['tmag']:.2f}" if pd.notna(r.get("tmag")) else "—"
        lines.append(
            f"| `{int(r['source_id'])}` | {r['tic_id']} | {r['phot_g_mean_mag']:.2f} | {tmag_s} | "
            f"{r['gaia_period_d']:.5f} | {r['gaia_depth_ppm']:.0f} | {r['tess_prod']} | {int(r['tess_n_sectors'])} | "
            f"{exp_s} | {ex_s} | `{r['tess_verdict']}` |"
        )

    lines += [
        "",
        "## 4. Clean New Shortlist (14 Candidates: 9 Astrometric Orbits + 5 IR Excess)",
        "",
        "After removing `1` Gaia DR3 NSS acceleration binary (`1262126172005336704`, `Acceleration9`, `22.05σ`), `2` uncatalogued high-DR3-RUWE binaries with NULL DR4 `ruwe` (`1093161333948803968` DR3 RUWE `3.28`, `1047033075950466304` DR3 RUWE `2.14`), `1` single-visit astrometric outlier (`1155815526586247424`), `10` WISE/Pan-STARRS/Gaia blends, and `1` SDSS DR16 background galaxy in the WISE beam (`1228889309886097536`, `SDSS J142008.87+151242.9`, `r=16.58`, `6.42\"`), **`14` clean new candidates** survive:",
        "",
        "### 4a. Clean Low-RUWE Uncatalogued Astrometric Orbits (9 Candidates)",
        "",
        "| `source_id` | G | Dist (pc) | Sig (σ) | P (d) | e | `a0` (AU) | DR4 / DR3 RUWE | `RV_rgof` | dPM (σ) | AL RMS Drop | Max Visit χ² |",
        "|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|",
    ]
    for _, r in clean_o.sort_values("significance", ascending=False).iterrows():
        rv_s = f"{r['rv_rgof']:.2f}" if pd.notna(r.get("rv_rgof")) else "—"
        dpm_s = f"{r['dpm_sigma']:.2f}" if pd.notna(r.get("dpm_sigma")) else "—"
        lines.append(
            f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | {r['significance']:.2f} | "
            f"{r['period_d']:.2f} | {r['eccentricity']:.2f} | {r['a0_au']:.4f} | {r['ruwe']:.2f} / {r['dr3_ruwe']:.2f} | "
            f"{rv_s} | {dpm_s} | -{r['al_rms_drop_pct']:.1f}% | {r['max_visit_chi2_frac']:.3f} |"
        )

    lines += [
        "",
        "### 4b. Clean Unblended Dyson / IR-Excess Candidates (5 Candidates — No Technosignature Claim)",
        "",
        "| `source_id` | AllWISE | G | Dist (pc) | b (°) | Sig (σ) | `ph_qual` | `z_W1-W3` | `z_W1-W4` | T (K) | `γ_IR` | dPM (σ) |",
        "|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in clean_d.sort_values("significance", ascending=False).iterrows():
        z3 = f"{r['z_w1_w3']:.2f}" if pd.notna(r.get("z_w1_w3")) else "—"
        z4 = f"{r['z_w1_w4']:.2f}" if pd.notna(r.get("z_w1_w4")) else "—"
        dpm_s = f"{r['dpm_sigma']:.2f}" if pd.notna(r.get("dpm_sigma")) else "—"
        lines.append(
            f"| `{int(r['source_id'])}` | `{r['allwise_designation']}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | "
            f"{r['b_deg']:.1f} | {r['significance']:.2f} | `{r['ph_qual']}` | {z3} | {z4} | {r['t_dyson_k']:.0f} | "
            f"{r['gamma_ir']:.4f} | {dpm_s} |"
        )

    lines += [
        "",
        "## 5. Databases Reached vs. Degraded / Unreachable",
        "",
        "- **Reached (live HTTP 200):** ESA Gaia DR4 TAP (`6/6` tables + `dr3_neighbourhood`), Gaia DR3 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`), NASA Exoplanet Archive, TESS TOI, Kepler KOI, K2, ExoFOP CTOI, MAST TIC / TESS QLP & SPOC / Pan-STARRS DR2, IRSA AllWISE (`allwise_p3as_psd`), **Harvard CfA VizieR mirror** (`vizier.cfa.harvard.edu`: `397/397` across VSX, ASAS-SN, ZTF, SB9, WDS, plus SDSS DR16 / GLADE / HyperLEDA on clean IR-excess stars — explaining `26` stars).",
        "- **Partially reached / degraded:** **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu`, data ingested to `2026-10-14`) answered HTTP 200 on the first `50/397` automated unexplained stars (`0` newly explained), then experienced read timeouts under heavy global load while CDS Strasbourg remained down.",
        "- **Unreachable:** CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident), CDS Strasbourg primary VizieR (timeouts), NASA ADS (`ADS_API_TOKEN` not set), Caltech IPAC NED TAP (HTTP 400 on ADQL `objdir` query; substituted with VizieR-CfA SDSS DR16 / HyperLEDA / GLADE + Pan-STARRS Kron-PSF).",
        "",
        "## 6. Cumulative Clean Shortlist Reconciliation (202,176 Unique Stars)",
        "",
        "- **`interim-83500` (`1–167`, post-`followup-9`):** `5` surviving (`4` orbits + `1` IR excess; `4` of original `9` refuted as blends/artefacts).",
        "- **`interim-151786` (`168–304`, post-`followup-13`):** `12` surviving (`8` orbits [7 Tier 1–2 + 1 real binary with aliased period] + `4` IR excess; `1` of original `13` compromised by an `8.64\"` SDSS galaxy).",
        "- **`interim-200000` (`305–405`, new):** `14` surviving (`9` low-RUWE orbits + `5` unblended IR excess; `0` scatterers, `0` surviving planets).",
        "- **Cumulative surviving clean shortlist (`batch-0001`–`batch-0405`):** **`31` candidates** (`21` uncatalogued astrometric orbits + `10` clean unblended Dyson IR-excess candidates, `0` scatterers, `0` surviving planets; `30` strictly Tier 1–2 excluding aliased-period orbit `843677472680850432`).",
        "",
    ]

    (OUT / "INTERIM_200000_REPORT.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Built all deliverables under {OUT}:")
    for p in sorted(OUT.iterdir()):
        print(f"  {p.name:45s} {p.stat().st_size:>10,d} bytes")


if __name__ == "__main__":
    main()
