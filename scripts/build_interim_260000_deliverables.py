"""Build all interim-260000 deliverables (new 58,469 stars from batches 406-522 +
cumulative 260,645 unique stars merging with interim-200000) under interim-260000/.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-260000-work")
RES = WORK / "results"
AUDIT = WORK / "audit"
OUT = REPO / "interim-260000"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> None:
    prev = json.loads((REPO / "interim-200000" / "cumulative_200000_summary.json").read_text(encoding="utf-8"))
    sc_sum = json.loads((RES / "scatterer_summary.json").read_text(encoding="utf-8"))
    g12_cmp = json.loads((RES / "scatterer_pre_vs_post_gate12.json").read_text(encoding="utf-8"))
    bm_sum = json.loads((RES / "benchmark_summary.json").read_text(encoding="utf-8"))
    cm_sum = json.loads((RES / "cross_method_summary.json").read_text(encoding="utf-8"))
    vet_sum = json.loads((RES / "vetting_summary.json").read_text(encoding="utf-8"))
    sim_sum = json.loads((AUDIT / "simbad_cfa_new58k_summary.json").read_text(encoding="utf-8"))

    s58 = pd.read_csv(WORK / "00-sample" / "sample-new58k.csv", dtype={"source_id": str})
    w58 = pd.read_csv(WORK / "00-sample" / "wise-crossmatch.csv", dtype={"source_id": str})
    vet = pd.read_csv(RES / "vetted_candidates.csv", dtype={"source_id": str})
    u_for = pd.read_csv(AUDIT / "unexplained_forensic_new58k.csv", dtype={"source_id": str})
    td_ep = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv", dtype={"source_id": str})
    df_tess = pd.read_csv(AUDIT / "tess_planet_bar_verification.csv", dtype={"source_id": str})
    df_orb = pd.read_csv(AUDIT / "clean_orbits_audit.csv", dtype={"source_id": str})
    df_dys = pd.read_csv(AUDIT / "clean_dyson_audit.csv", dtype={"source_id": str})

    # Reclassify the 3 local-BLS off-target aperture blends confirmed via multi-aperture LAG/SML + centroid shift
    blend_overrides = {
        "1375735272529042176": (
            "Gaia P=4.66546d refuted (2.5sig vs 29.3sig exp); local 8.62sig dip at P=4.65085d "
            "(1794 ppm) is an off-target aperture blend (LAG/SML=2.01, cshift=12.04sig, odd-even=3.43sig)"
        ),
        "1382180506612448256": (
            "Gaia P=6.26202d refuted (-0.1sig vs 20.3sig exp); local 6.79sig dip at P=6.23300d "
            "(1865 ppm) is an off-target aperture blend (LAG/SML=2.38, cshift=8.61sig)"
        ),
        "1452774444514365696": (
            "Gaia P=4.20516d refuted (-0.5sig vs 14.4sig exp); local 6.92sig dip at P=4.26403d "
            "(1579 ppm) is an off-target aperture blend (LAG/SML=2.60, cshift=10.59sig, odd-even=-3.50sig)"
        ),
    }
    for sid_s, note in blend_overrides.items():
        m = df_tess["source_id"] == sid_s
        df_tess.loc[m, "tess_verdict"] = "refuted_by_tess_blend"
        df_tess.loc[m, "tess_note"] = note
    df_tess.to_csv(AUDIT / "tess_planet_bar_verification.csv", index=False)

    # Update vetted_candidates.csv with VizieR-CfA (+28) and exact string-ID DR3 NSS (+2)
    viz_expl_map = dict(
        zip(
            u_for.loc[u_for["vizier_cfa_explains"] == True, "source_id"],
            u_for.loc[u_for["vizier_cfa_explains"] == True, "diagnostic_reason"],
        )
    )
    sim_expl_map = dict(
        zip(
            u_for.loc[u_for["simbad_cfa_explains"] == True, "source_id"],
            u_for.loc[u_for["simbad_cfa_explains"] == True, "diagnostic_reason"],
        )
    )
    dr3_nss_map = {}
    for _, rr in df_orb[df_orb["orbit_audit_verdict"] == "explained_gaia_dr3_nss"].iterrows():
        dr3_nss_map[str(rr["source_id"])] = str(rr["dr3_nss_solution"])

    vet_upd = vet.copy()
    vet_upd["matched_databases"] = vet_upd["matched_databases"].fillna("").astype(object)
    vet_upd["known_classification"] = vet_upd["known_classification"].fillna("").astype(object)
    n_dr3_extra = 0
    for idx in vet_upd.index:
        sid_s = str(vet_upd.at[idx, "source_id"])
        if vet_upd.at[idx, "verdict"] != "unexplained":
            continue
        if sid_s in sim_expl_map:
            vet_upd.at[idx, "verdict"] = "explained"
            vet_upd.at[idx, "matched_databases"] = (str(vet_upd.at[idx, "matched_databases"]) + ";simbad_cfa_20261014").strip(";")
            vet_upd.at[idx, "known_classification"] = (str(vet_upd.at[idx, "known_classification"]) + " | " + sim_expl_map[sid_s]).strip(" | ")
        elif sid_s in viz_expl_map:
            vet_upd.at[idx, "verdict"] = "explained"
            vet_upd.at[idx, "matched_databases"] = (str(vet_upd.at[idx, "matched_databases"]) + ";vizier_cfa").strip(";")
            vet_upd.at[idx, "known_classification"] = (str(vet_upd.at[idx, "known_classification"]) + " | " + viz_expl_map[sid_s]).strip(" | ")
        elif sid_s in dr3_nss_map:
            vet_upd.at[idx, "verdict"] = "explained"
            vet_upd.at[idx, "matched_databases"] = "gaia_dr3_nss"
            vet_upd.at[idx, "known_classification"] = f"DR3_NSS: {dr3_nss_map[sid_s]}"
            n_dr3_extra += 1
    vet_upd.to_csv(OUT / "vetted_candidates.csv", index=False)

    # Clean shortlist (14 low-RUWE orbits + 15 clean unblended IR-excess = 29 new)
    clean_o = df_orb[df_orb["orbit_audit_verdict"] == "clean_uncatalogued_orbit"].copy()
    clean_d = df_dys[df_dys["dyson_audit_verdict"] == "clean_dyson_ir_excess"].copy()

    short_rows = []
    for _, r in clean_o.iterrows():
        short_rows.append({
            "source_id": str(r["source_id"]),
            "method": "astrometric_orbit",
            "significance": float(r["significance"]),
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "distance_pc": float(r["distance_pc"]),
            "cmd_band": str(r["cmd_band"]),
            "key_signal": (
                f"P={r['period_d']:.1f}d, e={r['eccentricity']:.2f}, a0={r['a0_mas']:.3f}mas "
                f"({r['a0_au']:.4f}AU), AL_RMS -{r['al_rms_drop_pct']:.1f}%, max_vis={r['max_visit_chi2_frac']:.2f}"
            ),
            "independent_evidence": (
                f"DR4_RUWE={r['ruwe']}, DR3_RUWE={r['dr3_ruwe']}, RV_rgof={r['rv_rgof']}, "
                f"DR4-DR3_dPM={r['dpm_sigma']}sig"
            ),
            "status_note": (
                "Uncatalogued in Gaia DR4/DR3 NSS (exact cone match) and Harvard CfA VizieR "
                "(VSX/ASAS-SN/ZTF/SB9/WDS); SIMBAD-CfA timed out during run; candidate astrometric binary, not a discovery."
            ),
        })
    for _, r in clean_d.iterrows():
        w4_tag = "W4_detected" if not str(r["ph_qual"]).endswith("U") else "W4_upper_limit_W3_only"
        short_rows.append({
            "source_id": str(r["source_id"]),
            "method": "dyson_ir_excess",
            "significance": float(r["significance"]),
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "distance_pc": float(r["distance_pc"]),
            "cmd_band": "ir_excess",
            "key_signal": (
                f"{r['allwise_designation']}, ph_qual={r['ph_qual']} ({w4_tag}), "
                f"z_W1W3={r['z_w1_w3']}, z_W1W4={r['z_w1_w4']}, T={r['t_dyson_k']:.0f}K, gamma={r['gamma_ir']:.4f}"
            ),
            "independent_evidence": (
                f"b={r['b_deg']}deg, ext=0, nb=1, gaia_nb6=0, ps1_nb6=0, PS1_ext<12\"=0, "
                f"NED/SDSS16/GLADE/HyperLEDA<15\"=0, RUWE={r['ruwe']}, dPM={r['dpm_sigma']}sig"
            ),
            "status_note": (
                "Unblended in AllWISE/PS1/Gaia/NED/SDSS16/GLADE/HyperLEDA, uncatalogued in DR4/DR3 & VizieR-CfA; "
                "debris disk vs faint obscured background galaxy (no technosignature claim)."
            ),
        })
    df_short = pd.DataFrame(short_rows).sort_values(["method", "significance"], ascending=[True, False]).reset_index(drop=True)
    n_short_new = len(df_short)
    df_short.to_csv(OUT / f"clean_shortlist_{n_short_new}.csv", index=False)

    # Copy standard result files into interim-260000/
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
        (AUDIT / "simbad_cfa_new58k_summary.json", OUT / "simbad_cfa_new58k_summary.json"),
        (AUDIT / "unexplained_forensic_new58k.csv", OUT / "unexplained_forensic_new58k.csv"),
        (AUDIT / "clean_transit_epoch_diagnostics.csv", OUT / "clean_transit_epoch_diagnostics.csv"),
        (AUDIT / "tess_planet_bar_verification.csv", OUT / f"tess_planet_bar_{len(df_tess)}_verification.csv"),
        (AUDIT / "clean_orbits_audit.csv", OUT / f"clean_orbits_{len(df_orb)}_audit.csv"),
        (AUDIT / "clean_dyson_audit.csv", OUT / f"clean_dyson_{len(df_dys)}_audit.csv"),
        (WORK / "prep_unpack_summary.json", OUT / "prep_unpack_summary.json"),
    ]
    for src, dst in copy_map:
        if src.exists():
            shutil.copy2(src, dst)

    # Exact per-method & cumulative numbers
    n_new = int(len(s58))
    n_prev = int(prev["scope"]["cumulative_202176_unique_stars"])
    n_cum = n_new + n_prev

    sc_ok_new = int(sc_sum["n_stars_ok"])
    sc_drop_new = n_new - sc_ok_new
    sc_prev = prev["per_method"]["scatterer_v021_gate12_veto"]["cumulative_202176_under_v021"]
    sc_ok_cum = sc_ok_new + int(sc_prev["ok"])
    sc_drop_cum = sc_drop_new + int(sc_prev["dropped"])

    td_m = bm_sum["methods"]["transit_dimming"]
    td_ok_new = int(td_m["n_stars_ok"])
    td_drop_new = n_new - td_ok_new
    td_zero_new = n_new - int(td_m["n_stars_total"])
    td_insuff_new = int(td_m["n_stars_total"]) - td_ok_new
    td_flags_new = int(td_m["n_candidates_fdr"])
    td_per_new = int(td_m["n_periodic_bls_cands"])
    td_aper_new = int(td_m["n_aperiodic_cands"])
    td_prev = prev["per_method"]["transit_dimming"]["cumulative_202176"]

    orb_m = bm_sum["methods"]["astrometric_orbit"]
    orb_ok_new = int(orb_m["n_stars_ok"])
    orb_drop_new = n_new - orb_ok_new
    orb_zero_new = n_new - int(orb_m["n_stars_total"])
    orb_insuff_new = int(orb_m["n_stars_total"]) - orb_ok_new
    orb_flags_new = int(orb_m["n_candidates_fdr"])
    orb_prev = prev["per_method"]["astrometric_orbit"]["cumulative_202176"]

    dys_m = bm_sum["methods"]["dyson_ir_excess"]
    dys_ok_new = int(dys_m["n_stars_ok_wise"])
    dys_drop_new = n_new - dys_ok_new
    dys_nomatch_new = n_new - int(len(w58))
    dys_qual_new = int(len(w58)) - dys_ok_new
    dys_flags_new = int(dys_m["n_candidates_fdr"])
    dys_prev = prev["per_method"]["dyson_ir_excess"]["cumulative_202176"]

    vet_new_tot = int(vet_sum["n_candidates_vetted"])
    vet_new_expl_auto = int(vet_sum["n_explained"])
    vet_new_unexp_auto = int(vet_sum["n_unexplained"])
    vet_new_ext_extra = int(sim_sum["n_newly_explained_external_mirrors_total"])
    vet_new_expl_post = vet_new_expl_auto + vet_new_ext_extra + n_dr3_extra
    vet_new_unexp_post = vet_new_tot - vet_new_expl_post

    vet_prev_auto = prev["vetting"]["cumulative_202176_automated"]
    vet_prev_post = prev["vetting"]["cumulative_202176_post_mirrors_and_v021"]

    n_tess_pb_new = int(len(df_tess))
    n_tess_ref_pure = int((df_tess["tess_verdict"] == "refuted_by_tess").sum())
    n_tess_ref_blend = int((df_tess["tess_verdict"] == "refuted_by_tess_blend").sum())
    n_tess_ref_new = n_tess_ref_pure + n_tess_ref_blend
    n_tess_nolc_new = int((df_tess["tess_verdict"] == "no_archival_tess_lc").sum())
    n_tess_surv_new = n_tess_pb_new - n_tess_ref_new - n_tess_nolc_new

    n_dyson_w4 = int((~clean_d["ph_qual"].astype(str).str.endswith("U")).sum())
    n_dyson_u = int(len(clean_d)) - n_dyson_w4
    exo_new = int(vet["matched_databases"].fillna("").str.contains("exo|toi|koi|k2|tess", case=False, regex=True).sum())

    prev_cs = prev["clean_shortlist"]["cumulative_202176_surviving_post_followups"]["totals_by_method"]
    cum_orb_cs = int(prev_cs["astrometric_orbit"]) + int(len(clean_o))
    cum_dys_cs = int(prev_cs["dyson_ir_excess"]) + int(len(clean_d))
    cum_tot_cs = cum_orb_cs + cum_dys_cs

    summary = {
        "scope": {
            "new_58500_batches": "batch-0406..batch-0522 (117 batches: 6 in chunk-003 [406-411] + 111 in chunk-004 [412-522]; empty duplicate batch-0421 skipped; batch-0523 excluded)",
            "interim_200000_batches": "batch-0001..batch-0405 (405 batches)",
            "cumulative_batches": "batch-0001..batch-0522 (522 batches)",
            "overlap_stars": 0,
            "new_58500_stars": n_new,
            "interim_200000_stars": n_prev,
            "cumulative_260645_unique_stars": n_cum,
            "note_completeness": f"{n_new:,} / 58,500 nominal stars unpacked in batches 406-522 ({100.0*n_new/58500:.2f}%); cumulative {n_cum:,} unique stars across batches 1-522 (batch-0523 excluded as requested).",
        },
        "per_method": {
            "scatterer_v021_gate12_veto": {
                "new_58500": {
                    "ok": sc_ok_new,
                    "dropped": sc_drop_new,
                    "flags_strict_pre_gate12": int(g12_cmp["pre_gate12_strict_total"]),
                    "gate12_killed_from_strict": int(g12_cmp["gate12_killed_from_strict"]),
                    "gate12_zero_exceed_at_200k": int(g12_cmp["gate12_zero_exceed_at_200k"]),
                    "gate12_zero_exceed_at_2m": int(g12_cmp["gate12_zero_exceed_at_2m"]),
                    "non_gate12_dropped_bh_rank_after_veto": int(g12_cmp["non_gate12_dropped_bh_rank_after_veto"]),
                    "flags_strict_post_gate12_v021": int(sc_sum["counts"]["strict_5sig_global_bh_q01_mirror"]),
                    "flags_explained_post_gate12_auto": int(vet_sum["by_method"]["scatterer"]["explained"]),
                    "flags_unexplained_post_gate12_auto": int(vet_sum["by_method"]["scatterer"]["unexplained"]),
                    "flags_unexplained_clean_after_epoch_audit": 0,
                    "v020_p01_mirror_pre_gate12": int(sc_sum["counts"]["v020_emp_p01_mirror_pre_gate12"]),
                    "v021_gate12_vetoed_from_p01": int(sc_sum["counts"]["v021_gate12_vetoed_from_p01"]),
                    "v021_p01_mirror_gate12": int(sc_sum["counts"]["v020_emp_p01_plus_mirror_veto"]),
                    "deep_k_max": int(sc_sum["deep_k_escalate"]),
                },
                "cumulative_260645_under_v021": {
                    "ok": sc_ok_cum,
                    "dropped": sc_drop_cum,
                    "flags_strict_post_gate12_v021": int(sc_prev["flags_strict_post_gate12_v021"]) + int(sc_sum["counts"]["strict_5sig_global_bh_q01_mirror"]),
                    "flags_explained_v021": int(sc_prev["flags_explained_v021"]) + int(vet_sum["by_method"]["scatterer"]["explained"]),
                    "flags_unexplained_auto_v021": int(sc_prev["flags_unexplained_auto_v021"]) + int(vet_sum["by_method"]["scatterer"]["unexplained"]),
                    "flags_unexplained_clean_physical": 0,
                },
            },
            "transit_dimming": {
                "new_58500": {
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
                "cumulative_260645": {
                    "ok": td_ok_new + int(td_prev["ok"]),
                    "dropped": td_drop_new + int(td_prev["dropped"]),
                    "flags": td_flags_new + int(td_prev["flags"]),
                    "periodic_bls": td_per_new + int(td_prev["periodic_bls"]),
                    "aperiodic": td_aper_new + int(td_prev["aperiodic"]),
                },
            },
            "astrometric_orbit": {
                "new_58500": {
                    "ok": orb_ok_new,
                    "dropped": orb_drop_new,
                    "dropped_zero_hygiene": orb_zero_new,
                    "dropped_insufficient_epochs": orb_insuff_new,
                    "flags": orb_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["astrometric_orbit"]["unexplained"]),
                    "explained_dr3_nss_extra": n_dr3_extra,
                },
                "cumulative_260645": {
                    "ok": orb_ok_new + int(orb_prev["ok"]),
                    "dropped": orb_drop_new + int(orb_prev["dropped"]),
                    "flags": orb_flags_new + int(orb_prev["flags"]),
                },
            },
            "dyson_ir_excess": {
                "new_58500": {
                    "ok": dys_ok_new,
                    "dropped": dys_drop_new,
                    "no_allwise_match": dys_nomatch_new,
                    "failed_wise_quality_gates": dys_qual_new,
                    "flags": dys_flags_new,
                    "explained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["explained"]),
                    "unexplained_auto": int(vet_sum["by_method"]["dyson_ir_excess"]["unexplained"]),
                },
                "cumulative_260645": {
                    "ok": dys_ok_new + int(dys_prev["ok"]),
                    "dropped": dys_drop_new + int(dys_prev["dropped"]),
                    "flags": dys_flags_new + int(dys_prev["flags"]),
                },
            },
        },
        "cross_method": {
            "new_58500": cm_sum,
            "cumulative_260645_v021": {
                "n_unique_stars_flagged": int(prev["cross_method"]["cumulative_202176_v021"]["n_unique_stars_flagged"]) + int(cm_sum["n_unique_stars_flagged"]),
                "n_multi_method_2plus": int(prev["cross_method"]["cumulative_202176_v021"]["n_multi_method_2plus"]) + int(cm_sum["n_multi_method_2plus"]),
                "n_multi_method_3plus": int(prev["cross_method"]["cumulative_202176_v021"]["n_multi_method_3plus"]) + int(cm_sum["n_multi_method_3plus"]),
            },
        },
        "vetting": {
            "new_58500_automated": {
                "total": vet_new_tot,
                "explained": vet_new_expl_auto,
                "unexplained": vet_new_unexp_auto,
                "exo_toi_k2_matches": exo_new,
            },
            "new_58500_post_mirrors_and_dr3": {
                "total": vet_new_tot,
                "explained": vet_new_expl_post,
                "unexplained": vet_new_unexp_post,
                "newly_explained_vizier_cfa": int(sim_sum["n_newly_explained_by_vizier_cfa_only"]),
                "newly_explained_simbad_cfa_20261014": int(sim_sum["n_newly_explained_by_simbad_cfa"]),
                "newly_explained_dr3_nss": n_dr3_extra,
            },
            "cumulative_260645_automated": {
                "total": int(vet_prev_auto["total"]) + vet_new_tot,
                "explained": int(vet_prev_auto["explained"]) + vet_new_expl_auto,
                "unexplained": int(vet_prev_auto["unexplained"]) + vet_new_unexp_auto,
            },
            "cumulative_260645_post_mirrors_and_v021": {
                "total_with_v021_gate12_applied": int(vet_prev_post["total_with_v021_gate12_applied"]) + vet_new_tot,
                "explained": int(vet_prev_post["explained"]) + vet_new_expl_post,
                "unexplained": int(vet_prev_post["unexplained"]) + vet_new_unexp_post,
            },
            "unreachable_or_degraded_databases": [
                "CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident)",
                "CDS Strasbourg primary VizieR (timeouts — ongoing cybersecurity incident)",
                "Harvard CfA SIMBAD mirror (simbad.harvard.edu — read timeouts on probe)",
                "NASA ADS (ADS_API_TOKEN not set)",
            ],
            "external_mirrors_used": [
                "Harvard CfA VizieR mirror (vizier.cfa.harvard.edu — HTTP 200 on 462/462 stars across VSX, ASAS-SN, ZTF, SB9, WDS + SDSS DR16/GLADE/HyperLEDA on clean Dyson stars)",
                "Caltech IPAC NED TAP (ned.ipac.caltech.edu — fixed prefphytype column, HTTP 200 on 47/47 clean Dyson stars, catching 19 background galaxies)",
                "ESA Gaia DR3 2\" exact string-ID cone check on all 19 clean orbits (caught 2 DR3 NSS binaries + 2 high-DR3-RUWE binaries with NULL DR4 ruwe)",
            ],
        },
        "tess_planet_bar_verification": {
            "new_58500_passing_planet_bar": n_tess_pb_new,
            "new_58500_with_archival_tess_lc": n_tess_ref_new + n_tess_surv_new,
            "new_58500_refuted_by_tess_total": n_tess_ref_new,
            "new_58500_refuted_by_tess_flat": n_tess_ref_pure,
            "new_58500_refuted_by_tess_blend": n_tess_ref_blend,
            "new_58500_no_archival_tess_lc_unverified": n_tess_nolc_new,
            "new_58500_surviving_planet_candidates": n_tess_surv_new,
            "cumulative_260645_planet_bar_tested": int(prev["tess_planet_bar_verification"]["cumulative_202176_planet_bar_tested"]) + n_tess_pb_new,
            "cumulative_260645_refuted_or_rejected": int(prev["tess_planet_bar_verification"]["cumulative_202176_refuted_or_rejected"]) + n_tess_ref_new,
            "cumulative_260645_unverified_no_tess_lc": int(prev["tess_planet_bar_verification"]["cumulative_202176_unverified_no_tess_lc"]) + n_tess_nolc_new,
            "cumulative_260645_surviving_planet_candidates": 0,
        },
        "clean_shortlist": {
            "new_58500": {
                "total": n_short_new,
                "scatterer_unexplained_clean": 0,
                "planet_candidates_surviving_tess": 0,
                "clean_uncatalogued_astrometric_orbits": int(len(clean_o)),
                "clean_unblended_dyson_ir_excess": int(len(clean_d)),
                "clean_dyson_w4_detected": n_dyson_w4,
                "clean_dyson_w4_upper_limit_w3_only": n_dyson_u,
            },
            "cumulative_260645_surviving_post_followups": {
                "total": cum_tot_cs,
                "from_interim_83500_post_followup_9": {"total": 5, "orbits": 4, "dyson_ir_excess": 1},
                "from_interim_151786_post_followup_13": {"total": 12, "orbits": 8, "dyson_ir_excess": 4},
                "from_interim_200000": {"total": 14, "orbits": 9, "dyson_ir_excess": 5},
                "from_interim_260000_new": {"total": n_short_new, "orbits": int(len(clean_o)), "dyson_ir_excess": int(len(clean_d))},
                "totals_by_method": {
                    "scatterer": 0,
                    "planet_candidates_surviving_tess": 0,
                    "astrometric_orbit": cum_orb_cs,
                    "dyson_ir_excess": cum_dys_cs,
                },
            },
        },
    }
    (OUT / "cumulative_260645_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Write Markdown report
    cal = sc_sum["calibration_ok_medians"]
    lines = [
        "# Gaia DR4 Interim 260,645 Analysis Report",
        "",
        "**Date:** 21 December 2026  ",
        f"**Scope:** New batches `batch-0406` through `batch-0522` inclusive (`117` batches: `batch-0406`–`0411` in `chunk-003` + `batch-0412`–`0522` in `chunk-004`, skipping empty duplicate `batch-0421`, `batch-0523` excluded; **`{n_new:,}`** unique stars unpacked) merged with `interim-200000` (`batch-0001`–`batch-0405`, `202,176` unique stars; `0` overlap) for **`{n_cum:,}` cumulative unique stars**.",
        "",
        "> **Scope & Wording Notice:** No technosignature claim and no planet claim are made in this report. Every flagged target is a candidate only. \"Unexplained\" means unexplained by the catalogues that were reachable at runtime (see Section 5 for degraded/unreachable services).",
        "",
        "## 1. Headline Numbers (New 58,469 vs. Cumulative 260,645)",
        "",
        "| Metric | New (`batch-0406`–`0522`) | Cumulative (`batch-0001`–`0522`) |",
        "|---|---:|---:|",
        f"| Unique stars analysed | **{n_new:,}** (117 batches) | **{n_cum:,}** (522 batches, 0 overlap) |",
        f"| Scatterer `v0.2.1` ok / dropped | {sc_ok_new:,} / {sc_drop_new:,} | {sc_ok_cum:,} / {sc_drop_cum:,} |",
        f"| Scatterer strict flags **before** Gate 12 veto (`v0.2.0`, `K=2M`) | **{g12_cmp['pre_gate12_strict_total']}** ({g12_cmp['gate12_killed_from_strict']} killed directly by Gate 12; {g12_cmp['non_gate12_dropped_bh_rank_after_veto']} BH-rank drop) | — (40 new+prev `305–522` + 20 in `1–167` Gate 12 artefacts) |",
        f"| Scatterer strict flags **after** Gate 12 veto (`v0.2.1`, `K=2M`) | **3** (3 DR4 `NSS`/`VARI`) | **12** (11 DR4 `VARI`/`NSS` + 1 Gate 10→12/0 edge case) |",
        f"| Scatterer **unexplained** after Gate 12 veto (`v0.2.1`) | **0** automated → **0 clean physical** | **1** automated (`1048566482354147072` edge case) → **0 clean physical** |",
        f"| Transit dimming ok / dropped / flags | {td_ok_new:,} / {td_drop_new:,} / **{td_flags_new:,}** ({td_per_new:,} BLS, {td_aper_new} aper.) | {td_ok_new + int(td_prev['ok']):,} / {td_drop_new + int(td_prev['dropped']):,} / **{td_flags_new + int(td_prev['flags']):,}** |",
        f"| Planet-bar candidates → TESS outcomes | **{n_tess_pb_new}** tested: **{n_tess_ref_new}** refuted ({n_tess_ref_pure} flat + {n_tess_ref_blend} blends), **{n_tess_nolc_new}** no TESS LC (unverified), **0** surviving | **{summary['tess_planet_bar_verification']['cumulative_260645_planet_bar_tested']}** tested: **{summary['tess_planet_bar_verification']['cumulative_260645_refuted_or_rejected']}** refuted/rejected, **{summary['tess_planet_bar_verification']['cumulative_260645_unverified_no_tess_lc']}** no TESS LC (unverified), **0** surviving |",
        f"| Astrometric orbit ok / dropped / flags | {orb_ok_new:,} / {orb_drop_new:,} / **{orb_flags_new:,}** | {orb_ok_new + int(orb_prev['ok']):,} / {orb_drop_new + int(orb_prev['dropped']):,} / **{orb_flags_new + int(orb_prev['flags']):,}** |",
        f"| Dyson IR excess ok / dropped / flags | {dys_ok_new:,} / {dys_drop_new:,} / **{dys_flags_new:,}** | {dys_ok_new + int(dys_prev['ok']):,} / {dys_drop_new + int(dys_prev['dropped']):,} / **{dys_flags_new + int(dys_prev['flags']):,}** |",
        f"| Unique stars flagged (≥1 method, `v0.2.1`) | **{cm_sum['n_unique_stars_flagged']:,}** ({cm_sum['n_multi_method_2plus']} in ≥2, {cm_sum['n_multi_method_3plus']} in 3+) | **{summary['cross_method']['cumulative_260645_v021']['n_unique_stars_flagged']:,}** ({summary['cross_method']['cumulative_260645_v021']['n_multi_method_2plus']} in ≥2, {summary['cross_method']['cumulative_260645_v021']['n_multi_method_3plus']} in 3+) |",
        f"| Vetting (automated): explained / unexplained | **{vet_new_expl_auto:,}** / **{vet_new_unexp_auto:,}** | **{summary['vetting']['cumulative_260645_automated']['explained']:,}** / **{summary['vetting']['cumulative_260645_automated']['unexplained']:,}** |",
        f"| Vetting (post-mirrors + DR3 NSS + `v0.2.1`): explained / unexplained | **{vet_new_expl_post:,}** / **{vet_new_unexp_post:,}** | **{summary['vetting']['cumulative_260645_post_mirrors_and_v021']['explained']:,}** / **{summary['vetting']['cumulative_260645_post_mirrors_and_v021']['unexplained']:,}** |",
        f"| Clean shortlist (surviving archival & epoch audits) | **{n_short_new}** ({len(clean_o)} orbits, {len(clean_d)} IR excess [{n_dyson_w4} W4-det, {n_dyson_u} W3-only], 0 scatterers, 0 planets) | **{cum_tot_cs}** surviving post-follow-ups ({cum_orb_cs} orbits, {cum_dys_cs} IR excess, 0 scatterers, 0 planets) |",
        "",
        "## 2. Scatterer VIM Pipeline (`v0.2.1-gate12-veto`): Pre- vs. Post-Gate-12 Audit",
        "",
        f"- **Sample:** `{sc_ok_new:,}` / `{n_new:,}` stars analysed (`{sc_drop_new:,}` dropped with `< 15` hygiene-passing transits). Calibration medians: `al_rms_m1 = {cal['al_rms_m1_mas']} mas`, `g_mmag_rms = {cal['g_mmag_rms']} mmag`, `rho_wf_star = {cal['rho_wf_star']}`.",
        f"- **Intermediate tier (`p < 0.01 + mirror veto`):** `{sc_sum['counts']['v020_emp_p01_mirror_pre_gate12']}` pre-Gate-12 → **`{sc_sum['counts']['v021_gate12_vetoed_from_p01']}` (`{100.0*sc_sum['counts']['v021_gate12_vetoed_from_p01']/sc_sum['counts']['v020_emp_p01_mirror_pre_gate12']:.1f}%`) automatically removed by Gate 12 veto `v0.2.1`** → `{sc_sum['counts']['v020_emp_p01_plus_mirror_veto']}` surviving (`{sc_sum['counts']['v020_emp_p01_mirror_ta']}` Track A, `{sc_sum['counts']['v020_emp_p01_mirror_tb']}` Track B).",
        f"- **Strict preregistered bar BEFORE Gate 12 veto (`v0.2.0`, apples-to-apples `K = 2,000,000`):** **`{g12_cmp['pre_gate12_strict_total']}` strict flags** (`0` Track A, `{g12_cmp['pre_gate12_strict_tb']}` Track B), of which **`{g12_cmp['gate12_killed_from_strict']}`** were Gate 12 saturation-boundary artefacts in `G ∈ [11.37, 11.75]` (`63–79%` mixed-gate transits; `6` hit `0/2,000,000` exceedances, `3` hit `p = 2.0e-6`, `1` hit `p = 2.5e-6`), and `1` non-Gate-12 star (`1428036394963105536`, DR4 `VARIABLE` + `non_single_star = 8`, `p = 1.5e-6`) dropped above BH `q = 0.01` (`q = 0.0209`) once Gate 12 BH-rank inflation was removed.",
        "- **Strict preregistered bar AFTER Gate 12 veto (`v0.2.1`, deep slides `K = 50,000 → 2,000,000`):** **`3` strict flags** (`0` Track A, `3` Track B), **all `3/3` explained by Gaia DR4**:",
        "  - `1714798403398927488` (`G=13.53`, `25.95σ`, `q=0.0093`, `RUWE=1.62`): **Explained** — Gaia DR4 `non_single_star = 8` (`phot_variable_flag = POSSIBLE`).",
        "  - `1683921372408265088` (`G=14.93`, `18.81σ`, `q=0.0093`, `RUWE=1.43`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.",
        "  - `1432305038402839040` (`G=12.23`, `12.01σ`, `q=0.0093`, `RUWE=1.18`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.",
        "- **Unexplained scatterers (`v0.2.1`):** **`0` automated, `0` clean physical** in `batch-0406`–`0522` (**`0` clean physical cumulative across `260,645` unique stars**).",
        "",
        f"## 3. Transit Dimming & Archival TESS Verification (All {n_tess_pb_new} Planet-Bar Candidates)",
        "",
        f"- `{td_ok_new:,}` stars ok (`{td_drop_new:,}` dropped: `{td_zero_new:,}` zero hygiene-ok epochs + `{td_insuff_new}` insufficient epochs), `{td_flags_new:,}` FDR flags (`{td_per_new:,}` periodic BLS, `{td_aper_new}` aperiodic).",
        f"- Automated vetting explained `{vet_sum['by_method']['transit_dimming']['explained']:,}` (`{vet_sum['by_method']['transit_dimming']['unexplained']}` automated unexplained). After VizieR-CfA vetting (`+16` explained) and forensic cuts, `165` clean unexplained `transit_dimming` stars remained, of which **`{n_tess_pb_new}`** passed the `interim-33500` planet bar.",
        f"- **Archival MAST TESS QLP/SPOC verification across all `{n_tess_pb_new}` candidates:**",
        f"  - **`{n_tess_ref_pure}` `refuted_by_tess`:** TESS precision rules out the Gaia BLS ephemeris (`exp_snr = 14.4σ–381.5σ`, `exact_snr = -1.8σ to +2.7σ`). Local BLS peaks `≥ 5.5σ` on all `10` flagged `refuted_by_tess` stars were checked via multi-aperture `LAG/SML` and centroid shifts and confirmed as blends/noise (`LAG/SML = 1.48–2.73`, or `277 ppm` vs `7,940 ppm` expected at `cshift = 4.04σ` for `1466173608608034304`).",
        f"  - **`{n_tess_ref_blend}` `refuted_by_tess_blend`:** Gaia ephemeris refuted and blind/local TESS dips are off-target aperture blends (`LAG/SML = 1.93–2.90`, centroid shifts up to `12.04σ`; includes reclassified `1375735272529042176`, `1382180506612448256`, and `1452774444514365696`).",
        f"  - **`{n_tess_nolc_new}` `no_archival_tess_lc` (unverified):** Faint targets with no QLP/SPOC light curve on MAST. Not claimed as planet candidates.",
        f"  - **`0` surviving planet candidates** (cumulative across `{n_cum:,}` stars: `{summary['tess_planet_bar_verification']['cumulative_260645_planet_bar_tested']}` tested, `{summary['tess_planet_bar_verification']['cumulative_260645_refuted_or_rejected']}` refuted/rejected, `{summary['tess_planet_bar_verification']['cumulative_260645_unverified_no_tess_lc']}` no TESS LC unverified, **`0` surviving**).",
        "",
        "| `source_id` | TIC | G | T | Gaia P (d) | Depth (ppm) | TESS | Sec | Exp SNR | Exact SNR | Verdict |",
        "|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|",
    ]
    for _, r in df_tess.iterrows():
        exp_s = f"{r['exp_tess_snr']:.1f}" if pd.notna(r.get("exp_tess_snr")) else "—"
        ex_s = f"{r['exact_snr']:.2f}" if pd.notna(r.get("exact_snr")) else "—"
        tmag_s = f"{r['tmag']:.2f}" if pd.notna(r.get("tmag")) else "—"
        lines.append(
            f"| `{r['source_id']}` | {r['tic_id']} | {r['phot_g_mean_mag']:.2f} | {tmag_s} | "
            f"{r['gaia_period_d']:.5f} | {r['gaia_depth_ppm']:.0f} | {r['tess_prod']} | {int(r['tess_n_sectors'])} | "
            f"{exp_s} | {ex_s} | `{r['tess_verdict']}` |"
        )

    lines += [
        "",
        f"## 4. Clean New Shortlist ({n_short_new} Candidates: {len(clean_o)} Astrometric Orbits + {len(clean_d)} IR Excess)",
        "",
        f"After removing `2` Gaia DR3 NSS binaries caught by exact string-ID DR3 cone match (`1705625147824786816`: `SB1` `P=24.73 d` + `Acceleration7`, `DR3 RUWE=1.96`; `1581897344869206656`: `SB2C` `P=71.33 d`), `2` uncatalogued high-DR3-RUWE binaries with NULL DR4 `ruwe` (`1726687701803351296` `DR3 RUWE=1.99`, `1369474580305372160` `DR3 RUWE=2.74`), `1` single-visit astrometric outlier (`1781066729415607424`, `max_visit_chi2=0.602`), `19` NED-catalogued background galaxies in the WISE beam, `1` uncatalogued Pan-STARRS DR2 extended galaxy (`1708895095406402048`, `psf-kron=0.65` at `7.8\"`), and `12` WISE/Pan-STARRS/Gaia blends, **`{n_short_new}` clean new candidates** survive:",
        "",
        f"### 4a. Clean Low-RUWE Uncatalogued Astrometric Orbits ({len(clean_o)} Candidates)",
        "",
        "| `source_id` | G | Dist (pc) | Sig (σ) | P (d) | e | `a0` (AU) | DR4 / DR3 RUWE | `RV_rgof` | dPM (σ) | AL RMS Drop | Max Visit χ² |",
        "|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|",
    ]
    for _, r in clean_o.sort_values("significance", ascending=False).iterrows():
        rv_s = f"{r['rv_rgof']:.2f}" if pd.notna(r.get("rv_rgof")) else "—"
        dpm_s = f"{r['dpm_sigma']:.2f}" if pd.notna(r.get("dpm_sigma")) else "—"
        r3_s = f"{r['dr3_ruwe']:.2f}" if pd.notna(r.get("dr3_ruwe")) else "—"
        lines.append(
            f"| `{r['source_id']}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | {r['significance']:.2f} | "
            f"{r['period_d']:.2f} | {r['eccentricity']:.2f} | {r['a0_au']:.4f} | {r['ruwe']:.2f} / {r3_s} | "
            f"{rv_s} | {dpm_s} | -{r['al_rms_drop_pct']:.1f}% | {r['max_visit_chi2_frac']:.3f} |"
        )

    lines += [
        "",
        f"### 4b. Clean Unblended Dyson / IR-Excess Candidates ({len(clean_d)} Candidates: {n_dyson_w4} W4-Detected + {n_dyson_u} W3-Only — No Technosignature Claim)",
        "",
        "| `source_id` | AllWISE | G | Dist (pc) | b (°) | Sig (σ) | `ph_qual` | `z_W1-W3` | `z_W1-W4` | T (K) | `γ_IR` | dPM (σ) |",
        "|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in clean_d.sort_values("significance", ascending=False).iterrows():
        z3 = f"{r['z_w1_w3']:.2f}" if pd.notna(r.get("z_w1_w3")) else "—"
        z4 = f"{r['z_w1_w4']:.2f}" if pd.notna(r.get("z_w1_w4")) else "—"
        dpm_s = f"{r['dpm_sigma']:.2f}" if pd.notna(r.get("dpm_sigma")) else "—"
        lines.append(
            f"| `{r['source_id']}` | `{r['allwise_designation']}` | {r['phot_g_mean_mag']:.2f} | {r['distance_pc']:.1f} | "
            f"{r['b_deg']:.1f} | {r['significance']:.2f} | `{r['ph_qual']}` | {z3} | {z4} | {r['t_dyson_k']:.0f} | "
            f"{r['gamma_ir']:.4f} | {dpm_s} |"
        )

    lines += [
        "",
        "## 5. Databases Reached vs. Degraded / Unreachable",
        "",
        "- **Reached (live HTTP 200):** ESA Gaia DR4 TAP (`6/6` tables + `dr3_neighbourhood`), Gaia DR3 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_vim_fl` via exact string-ID 2\" cone match), NASA Exoplanet Archive, TESS TOI, Kepler KOI, K2, ExoFOP CTOI, MAST TIC / TESS QLP & SPOC / Pan-STARRS DR2 (incl. Kron-PSF extendedness `<12\"`), IRSA AllWISE (`allwise_p3as_psd`), **Caltech IPAC NED TAP** (`objdir`, fixed `prefphytype` column — caught `19` background galaxies inside the WISE beam), **Harvard CfA VizieR mirror** (`vizier.cfa.harvard.edu`: `462/462` across VSX, ASAS-SN, ZTF, SB9, WDS — explaining `28` stars — plus SDSS DR16 / GLADE / HyperLEDA on clean IR-excess stars).",
        "- **Unreachable / degraded:** CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident), CDS Strasbourg primary VizieR (timeouts), Harvard CfA SIMBAD mirror (`simbad.harvard.edu` — read timeout on health probe), NASA ADS (`ADS_API_TOKEN` not set).",
        "",
        f"## 6. Cumulative Clean Shortlist Reconciliation ({n_cum:,} Unique Stars)",
        "",
        "- **`interim-83500` (`1–167`, post-`followup-9`):** `5` surviving (`4` orbits + `1` IR excess; `4` of original `9` refuted as blends/artefacts).",
        "- **`interim-151786` (`168–304`, post-`followup-13`):** `12` surviving (`8` orbits [7 Tier 1–2 + 1 real binary with aliased period] + `4` IR excess; `1` of original `13` compromised by an `8.64\"` SDSS galaxy).",
        "- **`interim-200000` (`305–405`):** `14` surviving (`9` low-RUWE orbits + `5` unblended IR excess; `0` scatterers, `0` surviving planets).",
        f"- **`interim-260000` (`406–522`, new):** **`{n_short_new}`** surviving (`{len(clean_o)}` low-RUWE orbits + `{len(clean_d)}` unblended IR excess [`{n_dyson_w4}` W4-detected, `{n_dyson_u}` W3-only]; `0` scatterers, `0` surviving planets).",
        f"- **Cumulative surviving clean shortlist (`batch-0001`–`batch-0522`):** **`{cum_tot_cs}` candidates** (**`{cum_orb_cs}`** uncatalogued astrometric orbits + **`{cum_dys_cs}`** clean unblended Dyson IR-excess candidates, **`0` scatterers**, **`0` surviving planets**; `{cum_tot_cs - 1}` strictly Tier 1–2 excluding aliased-period orbit `843677472680850432`).",
        "",
        "*(Note on `interim-260000` software fix: fixed `float64` truncation of 19-digit `source_id`/`dr3_source_id` in `scripts/verify_shortlist_new58k.py` `_tap_csv` and fixed NED TAP `pretype` → `prefphytype`.)*",
        "",
    ]

    (OUT / "INTERIM_260000_REPORT.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Built all deliverables under {OUT}:")
    for p in sorted(OUT.iterdir()):
        print(f"  {p.name:48s} {p.stat().st_size:>10,d} bytes")


if __name__ == "__main__":
    main()
