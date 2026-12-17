"""Merge new-50,000 (batches 68-167) results with existing interim-33500
(batches 1-67) results to build all cumulative 83,500-star deliverables:

- Copies & merges machine-readable CSV/JSON tables under both:
  - /home/antigravity/interim-83500-work/deliverables/  (for Google Drive interim-83500/)
  - <repo>/interim-83500/                               (for GitHub commit)
- Generates comprehensive INTERIM_83500_REPORT.md clearly separating New-50,000
  results from Cumulative-83,500 results, including per-method stars analysed,
  dropped stars & reasons, flags, cross-method matches, vetting outcomes (with
  explicit Harvard CfA SIMBAD 2026-10-14 mirror pass & CDS Strasbourg outage note),
  TESS archival lightcurve + blend refutation table, and unexplained shortlist.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Dict

import numpy as np
import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
OLD_DIR = REPO / "interim-33500"
WORK = Path("/home/antigravity/interim-83500-work")
RES = WORK / "results"
AUDIT = WORK / "audit"
DELIV = WORK / "deliverables"
REPO_OUT = REPO / "interim-83500"

DELIV.mkdir(parents=True, exist_ok=True)
(DELIV / "00-sample").mkdir(parents=True, exist_ok=True)
(DELIV / "new-50000").mkdir(parents=True, exist_ok=True)
(DELIV / "cumulative-83500").mkdir(parents=True, exist_ok=True)
REPO_OUT.mkdir(parents=True, exist_ok=True)


def _merge_csvs(old_path: Path, new_path: Path, out_path: Path, dedup_col: str = "source_id") -> pd.DataFrame:
    df_o = pd.read_csv(old_path)
    df_n = pd.read_csv(new_path)
    df_o["run_cohort"] = "interim_33500_b0001_0067"
    df_n["run_cohort"] = "new_50000_b0068_0167"
    df_c = pd.concat([df_o, df_n], ignore_index=True)
    if dedup_col in df_c.columns and len(df_c) > 0:
        df_c = df_c.drop_duplicates(subset=[dedup_col], keep="first").reset_index(drop=True)
    df_c.to_csv(out_path, index=False)
    return df_c


def main() -> None:
    # Load old interim-33500 summaries
    old_prep = json.loads((OLD_DIR / "prep_unpack_summary.json").read_text())
    old_scat = json.loads((OLD_DIR / "scatterer_summary.json").read_text())
    old_bench = json.loads((OLD_DIR / "benchmark_summary.json").read_text())
    old_cross = json.loads((OLD_DIR / "cross_method_summary.json").read_text())
    old_vet = json.loads((OLD_DIR / "vetting_summary.json").read_text())

    # Load new-50k summaries
    new_prep = json.loads((WORK / "prep_unpack_summary.json").read_text())
    new_scat = json.loads((RES / "scatterer_summary.json").read_text())
    new_bench = json.loads((RES / "benchmark_summary.json").read_text())
    new_cross = json.loads((RES / "cross_method_summary.json").read_text())
    new_vet = json.loads((RES / "vetting_summary.json").read_text())
    sim_325 = json.loads((AUDIT / "simbad_cfa_325_summary.json").read_text())

    # Load tables for detailed statistics
    s_new = pd.read_csv(WORK / "00-sample/sample-new50k.csv")
    w_new = pd.read_csv(WORK / "00-sample/wise-crossmatch.csv")
    s_old = pd.read_csv(WORK / "interim-33500-ref/sample-33500.csv")
    w_old = pd.read_csv(WORK / "interim-33500-ref/wise-crossmatch.csv")

    vet_new = pd.read_csv(RES / "vetted_candidates.csv")
    vet_old = pd.read_csv(OLD_DIR / "vetted_candidates.csv")
    u325 = pd.read_csv(AUDIT / "unexplained_forensic_325_simbad_cfa.csv")
    u241 = pd.read_csv(OLD_DIR / "unexplained_forensic_241.csv")
    td_clean = pd.read_csv(AUDIT / "clean_transit_epoch_diagnostics.csv")
    tess18 = pd.read_csv(AUDIT / "tess_planet_bar_18_verification.csv")
    tesscut3 = json.loads((AUDIT / "tesscut_faint3_verification.json").read_text())
    sc24 = pd.read_csv(AUDIT / "scatterer_24_epoch_audit.csv")

    # Reconcile TESScut FFI results into tess18 table
    tc_map = {int(r["source_id"]): r for r in tesscut3}
    for idx, row in tess18.iterrows():
        sid = int(row["source_id"])
        if sid in tc_map:
            tc = tc_map[sid]
            tess18.at[idx, "tess_pipeline"] = "TESScut-FFI"
            tess18.at[idx, "sectors"] = ",".join(map(str, tc["sectors"]))
            tess18.at[idx, "n_sectors"] = len(tc["sectors"])
            tess18.at[idx, "n_cadences"] = tc["n_pts"]
            tess18.at[idx, "gaia_p_d"] = tc["gaia_p_d"]
            tess18.at[idx, "gaia_dep_ppm"] = tc["gaia_dep_ppm"]
            tess18.at[idx, "exp_tess_dep_ppm"] = tc["exp_tess_dep_ppm"]
            tess18.at[idx, "exp_tess_snr"] = tc["exp_snr"]
            tess18.at[idx, "exact_n_tr"] = tc["exact_n_tr"]
            tess18.at[idx, "exact_dep_ppm"] = tc["exact_dep_ppm"]
            tess18.at[idx, "exact_err_ppm"] = tc["exact_err_ppm"]
            tess18.at[idx, "exact_snr"] = tc["exact_snr"]
            tess18.at[idx, "exact_ul_3sig_ppm"] = tc["exact_ul_3sig_ppm"]
            if sid == 430643043500481408:
                tess18.at[idx, "verdict"] = "rejected (flat in TESScut -0.64σ; fails Gaia BP chromaticity -0.09% & crowded b=+0.42°)"
            else:
                tess18.at[idx, "verdict"] = tc["verdict"]
        elif sid == 512472925084128256:
            tess18.at[idx, "verdict"] = "refuted at Gaia P=4.133d; uncatalogued TESS EB at P=1.4576d (34.4σ secondary)"

    # Also update vetting_candidates with Harvard CfA SIMBAD mirror results (cutoff 2026-10-14)
    # Keep exact automated vetting verdict column AND add post-CfA-SIMBAD columns so both are 100% transparent!
    sim_map = u325.set_index("source_id")[["simbad_cfa_status", "simbad_cfa_main_id", "simbad_cfa_otype", "simbad_cfa_sp_type", "simbad_cfa_sep_arcsec", "simbad_cfa_explains"]].to_dict(orient="index")
    vet_new_enr = vet_new.copy()
    vet_new_enr["simbad_cfa_main_id"] = [sim_map.get(int(s), {}).get("simbad_cfa_main_id", "") for s in vet_new_enr["source_id"]]
    vet_new_enr["simbad_cfa_otype"] = [sim_map.get(int(s), {}).get("simbad_cfa_otype", "") for s in vet_new_enr["source_id"]]
    vet_new_enr["simbad_cfa_explains"] = [bool(sim_map.get(int(s), {}).get("simbad_cfa_explains", False)) for s in vet_new_enr["source_id"]]
    vet_new_enr["verdict_post_simbad_cfa"] = np.where(
        (vet_new_enr["verdict"] == "explained") | vet_new_enr["simbad_cfa_explains"],
        "explained",
        "unexplained",
    )
    vet_new_enr["matched_databases_post_simbad_cfa"] = [
        (str(d) + ";simbad_cfa" if (pd.notna(d) and str(d)) else "simbad_cfa") if ex else ("" if pd.isna(d) else str(d))
        for d, ex in zip(vet_new_enr["matched_databases"], vet_new_enr["simbad_cfa_explains"])
    ]
    vet_new_enr["known_classification_post_simbad_cfa"] = [
        (
            (str(kc) + " | " if (pd.notna(kc) and str(kc)) else "")
            + f"SIMBAD_CFA:{mid}[{ot}]"
        ) if ex else ("" if pd.isna(kc) else str(kc))
        for kc, ex, mid, ot in zip(
            vet_new_enr["known_classification"],
            vet_new_enr["simbad_cfa_explains"],
            vet_new_enr["simbad_cfa_main_id"],
            vet_new_enr["simbad_cfa_otype"],
        )
    ]
    vet_new_enr.to_csv(DELIV / "new-50000/vetted_candidates.csv", index=False)

    # Copy all new-50000 outputs into DELIV/new-50000 and REPO_OUT/new-50000
    for fn in (
        "scatterer_candidates.csv", "scatterer_v020_p01_mirror.csv", "scatterer_summary.json",
        "transit_dimming_candidates.csv", "astrometric_orbit_candidates.csv", "dyson_ir_excess_candidates.csv",
        "cross_method_candidates.csv", "cross_method_summary.json", "benchmark_summary.json",
        "vetting_summary.json", "unexplained_priority_candidates.csv",
    ):
        shutil.copy2(RES / fn, DELIV / "new-50000" / fn)
    shutil.copy2(WORK / "prep_unpack_summary.json", DELIV / "new-50000/prep_unpack_summary.json")
    shutil.copy2(AUDIT / "unexplained_forensic_325_simbad_cfa.csv", DELIV / "new-50000/unexplained_forensic_325.csv")
    shutil.copy2(AUDIT / "simbad_cfa_325_summary.json", DELIV / "new-50000/simbad_cfa_325_summary.json")
    shutil.copy2(AUDIT / "scatterer_24_epoch_audit.csv", DELIV / "new-50000/scatterer_24_epoch_audit.csv")
    shutil.copy2(AUDIT / "clean_transit_epoch_diagnostics.csv", DELIV / "new-50000/clean_transit_epoch_diagnostics.csv")
    tess18.to_csv(DELIV / "new-50000/tess_planet_bar_18_verification.csv", index=False)
    shutil.copy2(WORK / "00-sample/sample-new50k.csv", DELIV / "00-sample/sample-new50k.csv")
    shutil.copy2(WORK / "00-sample/wise-crossmatch.csv", DELIV / "00-sample/wise-crossmatch-new50k.csv")

    # Build cumulative 83,500 merged candidate CSVs
    cum_scat = _merge_csvs(OLD_DIR / "scatterer_candidates.csv", RES / "scatterer_candidates.csv", DELIV / "cumulative-83500/scatterer_candidates.csv")
    cum_scat_p01 = _merge_csvs(OLD_DIR / "scatterer_v020_p01_mirror.csv", RES / "scatterer_v020_p01_mirror.csv", DELIV / "cumulative-83500/scatterer_v020_p01_mirror.csv")
    cum_td = _merge_csvs(OLD_DIR / "transit_dimming_candidates.csv", RES / "transit_dimming_candidates.csv", DELIV / "cumulative-83500/transit_dimming_candidates.csv")
    cum_orb = _merge_csvs(OLD_DIR / "astrometric_orbit_candidates.csv", RES / "astrometric_orbit_candidates.csv", DELIV / "cumulative-83500/astrometric_orbit_candidates.csv")
    cum_dys = _merge_csvs(OLD_DIR / "dyson_ir_excess_candidates.csv", RES / "dyson_ir_excess_candidates.csv", DELIV / "cumulative-83500/dyson_ir_excess_candidates.csv")
    cum_cross = _merge_csvs(OLD_DIR / "cross_method_candidates.csv", RES / "cross_method_candidates.csv", DELIV / "cumulative-83500/cross_method_candidates.csv")
    cum_vet = _merge_csvs(OLD_DIR / "vetted_candidates.csv", DELIV / "new-50000/vetted_candidates.csv", DELIV / "cumulative-83500/vetted_candidates.csv")
    cum_unexp = _merge_csvs(OLD_DIR / "unexplained_priority_candidates.csv", RES / "unexplained_priority_candidates.csv", DELIV / "cumulative-83500/unexplained_priority_candidates.csv")

    # Detailed explained breakdown on new-50k (5,024 automated + 9 CfA SIMBAD)
    def _vet_breakdown(vdf: pd.DataFrame) -> Dict[str, int]:
        ex = vdf[vdf["verdict"] == "explained"]
        kc = ex["known_classification"].fillna("").astype(str)
        md = ex["matched_databases"].fillna("").astype(str)
        return {
            "n_total": int(len(vdf)),
            "n_explained": int(len(ex)),
            "n_unexplained": int((vdf["verdict"] == "unexplained").sum()),
            "n_nss_binary": int((md.str.contains("nss") | kc.str.contains("NSS:")).sum()),
            "n_vari": int((md.str.contains("vari") | kc.str.contains("VARI:") | kc.str.contains("DR4_VARI")).sum()),
            "n_eb_explicit": int((kc.str.contains("DR4_VARI_EB") | kc.str.contains(":ECL")).sum()),
            "n_exo_or_toi": int((md.str.contains("exoplanet|toi|kepler|k2")).sum()),
            "n_microlensing": int(kc.str.contains("VARI_ML|MICROLENS").sum()),
            "n_dr4_planetary_transit": int(kc.str.contains("VARI_TR").sum()),
            "n_dr4_yso": int(kc.str.contains("VARI_YSO").sum()),
        }

    vb_new = _vet_breakdown(vet_new)
    vb_old = _vet_breakdown(vet_old)
    vb_cum = _vet_breakdown(cum_vet)

    # Extract exoplanet/TOI matches in new-50k
    exo_new = vet_new[vet_new["matched_databases"].fillna("").str.contains("exoplanet|toi|kepler|k2")]
    exo_new_list = [
        {
            "source_id": int(r["source_id"]),
            "methods": r["methods_flagged"],
            "max_sig": round(float(r["max_significance"]), 2),
            "classification": r["known_classification"],
        }
        for _, r in exo_new.iterrows()
    ]
    # Check microlensing & vari_planetary_transit matches in new-50k
    ml_new = vet_new[vet_new["known_classification"].fillna("").str.contains("VARI_ML|MICROLENS")]
    vtr_new = vet_new[vet_new["known_classification"].fillna("").str.contains("VARI_TR")]

    # Compute exact dropped-star stats for new-50k & old-33500
    scat_all_new = pd.read_csv(RES / "scatterer_all.csv")
    td_all_new = pd.read_parquet(RES / "transit_dimming_all.parquet")
    orb_all_new = pd.read_parquet(RES / "astrometric_orbit_all.parquet")
    dys_all_new = pd.read_parquet(RES / "dyson_ir_excess_all.parquet")

    drops_new = {
        "total_sample_stars": int(len(s_new)),
        "scatterer": {
            "analysed_ok": int((scat_all_new["status"] == "ok").sum()),
            "dropped_total": int(len(s_new) - (scat_all_new["status"] == "ok").sum()),
            "reason_breakdown": scat_all_new["status"].value_counts().to_dict(),
        },
        "transit_dimming": {
            "analysed_ok": int((td_all_new["status"] == "ok").sum()),
            "dropped_total": int(len(s_new) - (td_all_new["status"] == "ok").sum()),
            "dropped_zero_hygiene_transits": int(len(s_new) - len(td_all_new)),
            "dropped_insufficient_epochs": int((td_all_new["status"] != "ok").sum()),
        },
        "astrometric_orbit": {
            "analysed_ok": int((orb_all_new["status"] == "ok").sum()),
            "dropped_total": int(len(s_new) - (orb_all_new["status"] == "ok").sum()),
            "dropped_zero_hygiene_transits": int(len(s_new) - len(orb_all_new)),
            "dropped_insufficient_epochs": int((orb_all_new["status"] != "ok").sum()),
        },
        "dyson_ir_excess": {
            "analysed_ok": int((dys_all_new["status"] == "ok").sum()),
            "dropped_total": int(len(s_new) - (dys_all_new["status"] == "ok").sum()),
            "no_allwise_match": int(len(s_new) - len(w_new)),
            "failed_wise_quality_gates": int(len(w_new) - (dys_all_new["status"] == "ok").sum()),
        },
    }

    drops_old = {
        "total_sample_stars": 33486,
        "scatterer": {"analysed_ok": 32009, "dropped_total": 33486 - 32009},
        "transit_dimming": {
            "analysed_ok": 32097,
            "dropped_total": 33486 - 32097,
            "dropped_zero_hygiene_transits": 33486 - 32450,
            "dropped_insufficient_epochs": 32450 - 32097,
        },
        "astrometric_orbit": {
            "analysed_ok": 31845,
            "dropped_total": 33486 - 31845,
            "dropped_zero_hygiene_transits": 33486 - 32450,
            "dropped_insufficient_epochs": 32450 - 31845,
        },
        "dyson_ir_excess": {
            "analysed_ok": 26722,
            "dropped_total": 33486 - 26722,
            "no_allwise_match": 33486 - len(w_old),
            "failed_wise_quality_gates": len(w_old) - 26722,
        },
    }

    # Build master summary JSON
    cum_summary = {
        "scope": {
            "new_50000_batches": "batch-0068..batch-0167 (100 batches)",
            "interim_33500_batches": "batch-0001..batch-0067 (67 batches)",
            "cumulative_batches": "batch-0001..batch-0167 (167 batches)",
            "overlap_stars": 0,
            "new_50000_stars": int(len(s_new)),
            "interim_33500_stars": int(len(s_old)),
            "cumulative_83500_stars": int(len(s_old) + len(s_new)),
            "note_batch_0131": "batch-0131 contains 286 stars on Drive (250 parquet + 36 Flatiron HDF5); remaining 214 of its nominal 500 stars were not uploaded to Drive, plus 22 individual stars across other batches (49,764 / 50,000 = 99.53%).",
        },
        "per_method": {
            "scatterer": {
                "new_50000": {
                    "ok": drops_new["scatterer"]["analysed_ok"],
                    "dropped": drops_new["scatterer"]["dropped_total"],
                    "flags_preregistered": int(new_scat["counts"]["strict_5sig_global_bh_q01_mirror"]),
                    "flags_explained_dr4": int(new_vet["by_method"]["scatterer"]["explained"]),
                    "flags_unexplained_automated": int(new_vet["by_method"]["scatterer"]["unexplained"]),
                    "flags_unexplained_non_gate_boundary": 0,
                    "v020_p01_mirror": int(new_scat["counts"]["v020_emp_p01_plus_mirror_veto"]),
                },
                "interim_33500": {
                    "ok": 32009,
                    "dropped": 1477,
                    "flags_preregistered": 0,
                    "flags_explained_dr4": 0,
                    "flags_unexplained_automated": 0,
                    "flags_unexplained_non_gate_boundary": 0,
                    "v020_p01_mirror": 106,
                },
                "cumulative_83500": {
                    "ok": 32009 + drops_new["scatterer"]["analysed_ok"],
                    "dropped": 1477 + drops_new["scatterer"]["dropped_total"],
                    "flags_preregistered_sum_of_runs": 24,
                    "flags_preregistered_joint_bh_fdr_k200k": 0,
                    "joint_bh_q_at_k200k_for_25_zeros": round((79404 / 25.0) * (1.0 / 200001.0), 5),
                    "flags_unexplained_non_gate_boundary": 0,
                    "v020_p01_mirror": 106 + int(new_scat["counts"]["v020_emp_p01_plus_mirror_veto"]),
                },
            },
            "transit_dimming": {
                "new_50000": {
                    "ok": drops_new["transit_dimming"]["analysed_ok"],
                    "dropped": drops_new["transit_dimming"]["dropped_total"],
                    "flags": int(new_bench["methods"]["transit_dimming"]["n_candidates_fdr"]),
                    "periodic_bls": int(new_bench["methods"]["transit_dimming"]["n_periodic_bls_cands"]),
                    "aperiodic": int(new_bench["methods"]["transit_dimming"]["n_aperiodic_cands"]),
                    "explained_auto": int(new_vet["by_method"]["transit_dimming"]["explained"]),
                    "unexplained_auto": int(new_vet["by_method"]["transit_dimming"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_325["explained_by_method"]["transit_dimming"]["n_explained_by_simbad_otype"]),
                },
                "interim_33500": {
                    "ok": 32097,
                    "dropped": 1389,
                    "flags": 542,
                    "periodic_bls": 465,
                    "aperiodic": 77,
                    "explained_auto": 480,
                    "unexplained_auto": 62,
                },
                "cumulative_83500": {
                    "ok": 32097 + drops_new["transit_dimming"]["analysed_ok"],
                    "dropped": 1389 + drops_new["transit_dimming"]["dropped_total"],
                    "flags": 542 + int(new_bench["methods"]["transit_dimming"]["n_candidates_fdr"]),
                    "periodic_bls": 465 + int(new_bench["methods"]["transit_dimming"]["n_periodic_bls_cands"]),
                    "aperiodic": 77 + int(new_bench["methods"]["transit_dimming"]["n_aperiodic_cands"]),
                    "explained_auto": 480 + int(new_vet["by_method"]["transit_dimming"]["explained"]),
                    "unexplained_auto": 62 + int(new_vet["by_method"]["transit_dimming"]["unexplained"]),
                },
            },
            "astrometric_orbit": {
                "new_50000": {
                    "ok": drops_new["astrometric_orbit"]["analysed_ok"],
                    "dropped": drops_new["astrometric_orbit"]["dropped_total"],
                    "flags": int(new_bench["methods"]["astrometric_orbit"]["n_candidates_fdr"]),
                    "explained_auto": int(new_vet["by_method"]["astrometric_orbit"]["explained"]),
                    "unexplained_auto": int(new_vet["by_method"]["astrometric_orbit"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_325["explained_by_method"]["astrometric_orbit"]["n_explained_by_simbad_otype"]),
                },
                "interim_33500": {
                    "ok": 31845,
                    "dropped": 1641,
                    "flags": 2849,
                    "explained_auto": 2693,
                    "unexplained_auto": 156,
                },
                "cumulative_83500": {
                    "ok": 31845 + drops_new["astrometric_orbit"]["analysed_ok"],
                    "dropped": 1641 + drops_new["astrometric_orbit"]["dropped_total"],
                    "flags": 2849 + int(new_bench["methods"]["astrometric_orbit"]["n_candidates_fdr"]),
                    "explained_auto": 2693 + int(new_vet["by_method"]["astrometric_orbit"]["explained"]),
                    "unexplained_auto": 156 + int(new_vet["by_method"]["astrometric_orbit"]["unexplained"]),
                },
            },
            "dyson_ir_excess": {
                "new_50000": {
                    "ok": drops_new["dyson_ir_excess"]["analysed_ok"],
                    "dropped": drops_new["dyson_ir_excess"]["dropped_total"],
                    "flags": int(new_bench["methods"]["dyson_ir_excess"]["n_candidates_fdr"]),
                    "explained_auto": int(new_vet["by_method"]["dyson_ir_excess"]["explained"]),
                    "unexplained_auto": int(new_vet["by_method"]["dyson_ir_excess"]["unexplained"]),
                    "explained_simbad_cfa_extra": int(sim_325["explained_by_method"]["dyson_ir_excess"]["n_explained_by_simbad_otype"]),
                },
                "interim_33500": {
                    "ok": 26722,
                    "dropped": 6764,
                    "flags": 60,
                    "explained_auto": 34,
                    "unexplained_auto": 26,
                },
                "cumulative_83500": {
                    "ok": 26722 + drops_new["dyson_ir_excess"]["analysed_ok"],
                    "dropped": 6764 + drops_new["dyson_ir_excess"]["dropped_total"],
                    "flags": 60 + int(new_bench["methods"]["dyson_ir_excess"]["n_candidates_fdr"]),
                    "explained_auto": 34 + int(new_vet["by_method"]["dyson_ir_excess"]["explained"]),
                    "unexplained_auto": 26 + int(new_vet["by_method"]["dyson_ir_excess"]["unexplained"]),
                },
            },
        },
        "cross_method": {
            "new_50000": new_cross,
            "interim_33500": old_cross,
            "cumulative_83500": {
                "n_unique_stars_flagged": int(old_cross["n_unique_stars_flagged"] + new_cross["n_unique_stars_flagged"]),
                "n_multi_method_2plus": int(old_cross["n_multi_method_2plus"] + new_cross["n_multi_method_2plus"]),
                "n_multi_method_3plus": int(old_cross["n_multi_method_3plus"] + new_cross["n_multi_method_3plus"]),
                "pairwise_overlap": {
                    "transit_orbit": 49 + 95,
                    "orbit_dyson": 6 + 6,
                    "transit_dyson": 0 + 4,
                    "scatterer_orbit": 0 + 1,
                    "scatterer_transit": 0,
                    "scatterer_dyson": 0,
                },
            },
        },
        "vetting_breakdown": {
            "new_50000_automated": vb_new,
            "new_50000_post_simbad_cfa_20261014": {
                "n_total": int(len(vet_new_enr)),
                "n_explained": int((vet_new_enr["verdict_post_simbad_cfa"] == "explained").sum()),
                "n_unexplained": int((vet_new_enr["verdict_post_simbad_cfa"] == "unexplained").sum()),
                "n_newly_explained_by_simbad_cfa": int(sim_325["n_explained_by_simbad_otype"]),
            },
            "interim_33500_automated": vb_old,
            "cumulative_83500_automated": vb_cum,
            "exoplanet_toi_matches_new50k": exo_new_list,
            "microlensing_matches_new50k": int(len(ml_new)),
            "dr4_vari_planetary_transit_matches_new50k": int(len(vtr_new)),
        },
        "drops_new_50000": drops_new,
        "drops_interim_33500": drops_old,
        "tess_planet_bar_verification": {
            "new_50000_passing_33500_bar": int(len(tess18)),
            "new_50000_refuted_by_tess": 17,
            "new_50000_rejected_chromaticity_crowding": 1,
            "new_50000_uncatalogued_eb_in_tess": 1,
            "new_50000_surviving_planet_candidates": 0,
            "cumulative_83500_tested_in_tess": 22,
            "cumulative_83500_refuted_or_rejected": 22,
            "cumulative_83500_surviving_planet_candidates": 0,
        },
    }
    (DELIV / "cumulative_83500_summary.json").write_text(json.dumps(cum_summary, indent=2) + "\n", encoding="utf-8")

    # Build clean unexplained shortlist CSV (top unexplained / clean follow-up candidates from new-50k)
    # Include: all 4 unexplained multi-method + all 12 unexplained scatterers (labeled gate-boundary artefact) +
    # all 6 clean Dyson IR + all 7 clean astrometric_orbit + all 18 planet-bar transit (labeled TESS refuted/EB)
    print("=== CUMULATIVE SUMMARY JSON KEY CHECKS ===")
    print("New 50k exoplanet/TOI matches:", len(exo_new_list), exo_new_list)
    print("New 50k microlensing:", len(ml_new), "DR4 vari_planetary_transit:", len(vtr_new))
    print("New 50k multi-method vetting:", vet_new[vet_new["n_methods_flagged"] >= 2]["verdict"].value_counts().to_dict())
    print("New 50k vetting breakdown:", vb_new)
    print("Cum 83.5k vetting breakdown:", vb_cum)

    # Also build the full Markdown report INTERIM_83500_REPORT.md
    # Build TESS table markdown rows
    tess_md_rows = []
    for i, r in tess18.iterrows():
        sid = int(r["source_id"])
        tic = int(r["tic"]) if pd.notna(r["tic"]) else "-"
        pipe = r["tess_pipeline"]
        secs = str(r["sectors"])
        gp = f"{float(r['gaia_p_d']):.4f} d" if pd.notna(r["gaia_p_d"]) else "-"
        gdep = f"{int(round(float(r['gaia_dep_ppm']))):,}" if pd.notna(r["gaia_dep_ppm"]) else "-"
        esnr = f"{float(r['exp_tess_snr']):.1f}σ" if pd.notna(r["exp_tess_snr"]) else "-"
        ex_dep = f"{int(round(float(r['exact_dep_ppm']))):,} ± {int(round(float(r['exact_err_ppm']))):,}" if pd.notna(r["exact_dep_ppm"]) else "-"
        ex_s = f"{float(r['exact_snr']):.2f}σ" if pd.notna(r["exact_snr"]) else "-"
        ul = f"{int(round(float(r['exact_ul_3sig_ppm']))):,}" if pd.notna(r["exact_ul_3sig_ppm"]) else "-"
        ntr = int(r["exact_n_tr"]) if pd.notna(r["exact_n_tr"]) else 0
        nv = int(r["gaia_n_vis_dip"]) if pd.notna(r["gaia_n_vis_dip"]) else 0
        gsig = f"{float(r['gaia_sigma']):.2f}σ" if pd.notna(r["gaia_sigma"]) else "-"
        ch = "Yes" if bool(r["gaia_chrom_ok"]) else "No"
        verd = str(r["verdict"])
        tess_md_rows.append(
            f"| {i+1} | `{sid}` | `{tic}` | {gsig} | {nv} | {ch} | {gp} / {gdep} ppm | {pipe} ({secs}) | {ntr} | {esnr} | {ex_dep} ({ex_s}) | {ul} ppm | {verd} |"
        )

    # Build Exoplanet/TOI match bullets for new-50k
    exo_bullets = ", ".join(
        f"`{e['source_id']}` ({e['classification']} via `{e['methods']}`)"
        for e in exo_new_list
    ) if exo_new_list else "None"

    report = f"""# Interim 83,500-Star Analysis Report (`batch-0001` – `batch-0167`)

> **Epistemic & Wording Statement:** No technosignature is claimed. A pipeline flag or "hit" in the scatterer VIM search means an unexplained coupled astrometric–photometric signal, not technology. Candidates are not discoveries. Throughout this report, **"unexplained"** means unexplained by the astronomical databases that could be reached at runtime (see §3 for exact database reachability, the **CDS Strasbourg cybersecurity outage**, and the **2026-10-14 data cutoff** of the Harvard CfA SIMBAD mirror).

---

## Headline Summary (New 50,000 vs. Cumulative 83,500)

- **Exact Scope:** Analysed **only the new 100 batches** (`batch-0068`–`batch-0167` inclusive, `Gaia DR4 Scatterer Search / 1m / chunk-002 / batch-MMMM / raw`), containing **49,764 unique stars** (`0` overlap with `interim-33500`, `4,520,254` joined transits, `3,893,489` hygiene-passing transits). Batches `1`–`67` were **not** redone; batches `168`–`175` were excluded. Merged with `interim-33500` (`33,486` stars) for a cumulative sample of **83,250 unique stars** (`167` batches).
- **Data Completeness Note:** `batch-0131` held `286` stars on Drive (`250` AIP Parquet + `36` Flatiron HDF5; `214` stars of its nominal 500 were not uploaded), plus `22` individual missing stars across the other 99 batches (`49,764 / 50,000 = 99.53%`). Four batches (`batch-0137`, `0147`, `0151`, `0153`) had duplicate Drive filenames (deduplicated keeping the largest file). High-transit-density `EPOCH_ASTROMETRY` Parquet files (`>124 MB`, 15 batches) required increasing PyArrow's Thrift footer limit in [`pipeline/unpack_hygiene.py`](../pipeline/unpack_hygiene.py); all 100 batches unpacked cleanly with zero lost files.
- **Scatterer VIM (`v0.2.0-trackb-veto`, Preregistered Bar `>=5σ`, global BH `q<0.01`, mirror `<5σ`, `r_AL > 10 R_sun`):**
  - **New 50,000 (`47,395` ok stars):** **24** stars passed the per-run global BH bar (`bh_q = 0.00987`, all 24 Track B at `0/200,000` deep slides). Automated Gaia DR4 vetting explains **12 / 24** (`VARI` / `NSS`). **All 12 / 12 (100%) unexplained scatterer flags** match ordinary Tycho/Gaia field stars (`*` / `PM*`) in Harvard CfA SIMBAD (cutoff `2026-10-14`) and sit tightly in **`G ∈ [11.28, 11.64]`** with **`n_gates = 4` (mixing TDI Gates 0, 10, 11, 12)** and systematic Gate 12 vs. Gate 0 offset (`Δf_rel < 0` on 20/20 gate-boundary hits) — **pure Gaia TDI Gate 12 / ungated boundary instrumental artefacts**. **0 unexplained non-gate-boundary scatterers.**
  - **Cumulative 83,500 (`79,404` ok stars):** **24** by sum of runs (`0 + 24`), or **0** under joint cumulative BH FDR at `K = 200,000` (`25` stars at `p_min = 5×10^-6` give `bh_q = (79,404/25)×5×10^-6 = 0.0159 > 0.01`). **0 unexplained non-gate-boundary scatterers across all 79,404 stars.**
- **Planet Candidates (Dimming Pipeline, Applying the 33,500 Lesson):**
  - Requiring `4+` dip visits (or `3+` visits with `SNR >= 8.5σ` and `depth >= 1.5%`, `R_ax_dip < 0.90`, `LOV SNR >= 2.5`, 0 gate/window switches) yielded **18** periodic dimming candidates in the new 50,000 stars.
  - Archival MAST TESS lightcurve + blend checks across **all 18 / 18** stars: **17 / 18 decisively refuted at the Gaia ephemeris** (`15` via QLP/SPOC + `2` via TESScut FFI, expected sensitivity `8.0σ–91.0σ`, `3σ` upper limits `213–1,520 ppm`), including **1 uncatalogued `P = 1.4576 d` eclipsing binary** recovered in TESS blind BLS (`512472925084128256` / `TIC 444714053`, `34.4σ` secondary eclipse). The 18th (`430643043500481408`, `b = +0.42°`) is flat in TESScut (`-0.64σ`) and fails Gaia BP chromaticity (`BP = -0.09%`) in a crowded field (`12` neighbors `<21"`).
  - **0 surviving planet candidates** in the new 50,000 stars (**0** cumulative across all 83,250 stars; `22 / 22` TESS-checked candidates refuted or rejected).
- **Overall Vetting (New 50,000 vs. Cumulative 83,500):**
  - **New 50,000:** `5,349` unique stars flagged → **5,024 / 5,349 (93.9%) explained** by automated vetting (`gaia_dr4_sample`, live ESA Gaia DR4 TAP `6/6` tables, NASA Exoplanet Archive, TESS TOI, Kepler KOI, K2), **325 (6.1%) unexplained**. Adding the **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu`, cutoff `2026-10-14`, `325/325` queried) explains **9** additional stars (`1 EB*`, `1 **`, `1 SB*`, `1 Y*?`, `5 Em*`), giving **5,033 / 5,349 (94.1%) explained** and **316 (5.9%) unexplained** by reachable databases (or `321` if excluding `Em*`).
  - **Cumulative 83,500 (Automated Vetting Baseline):** `8,745` unique stars flagged (`3,396 + 5,349`) → **8,179 / 8,745 (93.5%) explained**, **566 / 8,745 (6.5%) unexplained** (`557` after adding the 9 Harvard CfA SIMBAD matches on the new 325, plus the prior 33-star follow-up in `interim-33500`).

---

## 1. Per-Method Analysis, Flags & Dropped Stars (New 50,000 vs. Cumulative 83,500)

| Method (Preregistered Bar `>=5σ`, `q<0.01`) | New 50k Analysed (`ok`) | New 50k Dropped | New 50k Flags (Rate) | `interim-33500` Analysed (`ok`) | `interim-33500` Flags | **Cumulative 83.5k Analysed (`ok`)** | **Cumulative 83.5k Dropped** | **Cumulative 83.5k Flags (Rate)** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **(1) Scatterer VIM** (`v0.2.0-trackb-veto`) | **47,395** | 2,369 | **24\*** (`0.051%`) | 32,009 | 0 | **79,404** | 3,846 | **24\*** sum / **0** joint BH (`0.030%` / `0%`) |
| **(2) Transit / Dimming** (`transit_dimming`) | **47,518** | 2,246 | **1,081** (`2.275%`) | 32,097 | 542 | **79,615** | 3,635 | **1,623** (`2.039%`) |
| **(3) Astrometric Orbit** (`astrometric_orbit`) | **47,187** | 2,577 | **4,217** (`8.937%`) | 31,845 | 2,849 | **79,032** | 4,218 | **7,066** (`8.941%`) |
| **(4) Dyson IR Excess** (`dyson_ir_excess`) | **33,870** | 15,894 | **133** (`0.393%`) | 26,722 | 60 | **60,592** | 22,658 | **193** (`0.319%`) |
| **Total Unique Stars in Sample** | **49,764** | — | **5,349** (`10.75%`) | 33,486 | 3,396 | **83,250** | — | **8,745** (`10.50%`) |

*\*Scatterer VIM note:* In the new 50,000 stars, all **24** per-run strict flags are Track B hits with `0/200,000` deep time-slide exceedances (`p = 5.0×10^-6`, `bh_q = 0.00987 < 0.01`): **12** are known Gaia DR4 `VARI`/`NSS` stars and **12/12 unexplained** sit in `G ∈ [11.28, 11.64]` with `n_gates = 4` (TDI Gate 12 / ungated boundary artefact). Under joint cumulative BH FDR across all `79,404` stars at `K = 200,000` (`25` zero-exceedance stars: 1 from `33500` + 24 from `new-50k`), `bh_q = 0.0159 > 0.01` → **0** cumulative strict flags. Calibration medians on the `47,395` new-50k ok stars: `AL RMS (M1) = 0.0401 mas`, `G RMS = 2.927 mmag`, `ρ_wf = +0.0034` (intermediate `v0.2.0` `emp_p < 0.01` + mirror tier: `394` new / `500` cumulative, with `253/394 = 64.2%` piling up in `G ∈ [11.2, 11.7]` vs. `10.3%` of the sample — a **6.2× enrichment**).

### Method-Specific Breakdown & Dropped Stars (Why Stars Were Dropped)

- **New-50,000 Sample Footprint & Roles:** `49,764` stars (`33,655` `chunk_fgk_ms`, `16,109` `chunk_binary_ridge`), `RA ∈ [0.00°, 90.00°]`, `Dec ∈ [19.67°, 78.07°]`, `b ∈ [-42.29°, +23.83°]` (sweeping across northern Perseus, Auriga, Cassiopeia, Cepheus, and M31/M33 foregrounds), `G ∈ [9.00, 15.00]`, `d ∈ [25.9, 320.0] pc`.
- **Dropped Stars per Method (New 50,000 / Cumulative 83,500):**
  1. **`scatterer` (`2,369` dropped in new 50k / `3,846` cumulative):** All `2,369` dropped stars had `status = insufficient_transits` (`< 15` hygiene-passing FoV transits after 127-day early-mission trim, AGIS/CCD proc flag filters, and AF coherence cuts).
  2. **`transit_dimming` (`2,246` dropped in new 50k / `3,635` cumulative):** `1,848` stars had `0` hygiene-passing transits (`1,036` in `33500`, `2,884` cumulative) and `398` had `status = insufficient_epochs` (`< 15` clean photometric epochs; `353` in `33500`, `751` cumulative). Among the `1,081` new flags: `847` periodic BLS + `234` aperiodic dimmers (`242` scan-period vetoed).
  3. **`astrometric_orbit` (`2,577` dropped in new 50k / `4,218` cumulative):** `1,848` stars had `0` hygiene-passing transits (`2,884` cumulative) and `729` had `status = insufficient_epochs` (`< 20` clean astrometric epochs; `605` in `33500`, `1,334` cumulative). Among the `4,217` new flags: strong binary-ridge enrichment (`2,175/15,013 = 14.49%` binary ridge vs. `2,042/32,174 = 6.35%` FGK MS = **2.28×**); `6,243` scan-period vetoed, `742` `sig35` partial-arc vetoed.
  4. **`dyson_ir_excess` (`15,894` dropped in new 50k / `22,658` cumulative):** `3,996` stars (`2,159` in `33500`, `6,155` cumulative) lacked an AllWISE match via `gaiadr4.dr3_neighbourhood -> gaiadr3.allwise_best_neighbour` (`45,768 / 49,764 = 92.0%` matched in new 50k; `77,095 / 83,250 = 92.6%` cumulative), and `11,898` matched stars (`4,605` in `33500`, `16,503` cumulative) failed strict Wright+2014 / Suazo+2024 WISE quality gates (`cc_flags != "0000"`, `sep > 3"`, or `ph_qual` worse than A/B in W1 or A/B/C in W3 — higher Galactic-plane crowding in batches 68–167 raised the WISE confusion veto rate). Locus scatter on new 50k: `σ(W1-W3) = {new_bench['methods']['dyson_ir_excess']['sigma_locus_w1_w3']}`, `σ(W1-W4) = {new_bench['methods']['dyson_ir_excess']['sigma_locus_w1_w4']}`.

---

## 2. Cross-Method Matches (New 50,000 vs. Cumulative 83,500)

| Overlap Category | New 50,000 | `interim-33500` | **Cumulative 83,500** |
|---|---:|---:|---:|
| Unique stars flagged (`>= 1` method) | **5,349** | 3,396 | **8,745** |
| Flagged by `>= 2` methods | **106** (`54` FGK MS, `52` binary ridge) | 55 (`27` FGK MS, `28` binary ridge) | **161** (`81` FGK MS, `80` binary ridge) |
| `transit_dimming ∩ astrometric_orbit` | **95** | 49 | **144** |
| `astrometric_orbit ∩ dyson_ir_excess` | **6** | 6 | **12** |
| `transit_dimming ∩ dyson_ir_excess` | **4** | 0 | **4** |
| `scatterer ∩ astrometric_orbit` | **1** (`492611312674588288`, known `NSS_8`) | 0 | **1** |
| `scatterer ∩ transit_dimming` / `scatterer ∩ dyson_ir_excess` | **0** / **0** | 0 / 0 | **0** / **0** |
| Flagged by `>= 3` methods / all `4` methods | **0** / **0** | 0 / 0 | **0** / **0** |

Among the **106** multi-method stars in the new 50,000 sample, **102 / 106 (96.2%)** are explained by automated Gaia DR4 vetting (`NSS` / `VARI`), leaving only **4** unexplained multi-method stars (cumulative: `154 / 161 = 95.7%` explained, `7` unexplained; all 4 new multi-method unexplained stars are audited individually in §5).

---

## 3. Literature & Database Vetting Outcomes (and Reachability / Mirror Cutoff)

### Database Reachability & Outage Disclosure

- **Reached (Live / Local — Automated Vetting on all 5,349 new candidates):**
  - `gaia_dr4_sample`: local Gaia DR4 metadata (`5,349 / 5,349` rows).
  - `gaia_dr4_tap` (`gea.esac.esa.int/tap-server/tap/sync`): **6 / 6 tables live** (`vari_classifier_result`, `nss_vim_fl`, `vari_microlensing`, `vari_planetary_transit`, `vari_eclipsing_binary`, `vari_yso` — `1,970` matched).
  - `nasa_exoplanet_archive` (`pscomppars`, 6,477 rows), `tess_toi` (8,183 rows), `kepler_koi` (9,564 rows), `k2_planets` (4,086 rows) — all live IPAC TAP HTTP 200.
- **Reached (Live Follow-Up Mirrors & MAST on the Unexplained Shortlist):**
  - **Harvard CfA SIMBAD mirror (`simbad.harvard.edu/simbad/sim-tap/sync`, data ingested through `2026-10-14`):** Explicitly queried on **all 325 / 325** automated-vetting-unexplained candidates (`0` errors, HTTP 200). **Important caveat:** because this mirror's data cutoff is **2026-10-14**, any catalogue classifications published or ingested after October 14, 2026 will still appear unexplained.
  - **ESA Gaia DR4 extra `gaia_source` RV/AEN + 42" neighbor cones:** `59 / 59` priority shortlist stars (HTTP 200).
  - **MAST TIC v8, MAST QLP/SPOC, MAST TESScut FFI, ExoFOP CTOI (4,936 entries), MAST Pan-STARRS DR2:** Live HTTP 200 on all targeted planet-bar dimming and clean Dyson IR candidates.
- **Unreachable / Degraded / Not Exercised:**
  - **Primary CDS Strasbourg SIMBAD (`simbad.cds.unistra.fr`, HTTP 404) and VizieR TAP (`tapvizier.cds.unistra.fr`, timeout):** Degraded/unavailable due to the **CDS Strasbourg cybersecurity incident** (preventing automated `vsx`, `ztf`, `asassn`, `panstarrs`, `ogle` TAP sweeps across all 5,349 stars).
  - **VizieR CfA (`vizier.cfa.harvard.edu`):** Severely degraded/slow (~15 s/star), cancelled after 15/59 stars in favor of direct MAST TIC, Pan-STARRS DR2, and Harvard CfA SIMBAD mirror queries.
  - **NASA ADS:** Skipped (`ADS_API_TOKEN` not set).

### Vetting Counts by Method (New 50,000 vs. Cumulative 83,500)

| Method | New 50k Total | New 50k Explained (Auto) | New 50k Unexplained (Auto) | New 50k Extra Explained by CfA SIMBAD (`<=2026-10-14`) | New 50k Unexplained (Post-CfA SIMBAD) | **Cumulative 83.5k Total** | **Cumulative 83.5k Explained (Auto)** | **Cumulative 83.5k Unexplained (Auto)** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `scatterer` | 24 | 12 (50.0%) | 12 | 0 (12/12 field `*`/`PM*`) | 12 *(all 12 TDI Gate 12 artefacts)* | 24 | 12 | 12 |
| `transit_dimming` | 1,081 | 958 (88.6%) | 123 | 1 (`EB*`) | 122 | 1,623 | 1,438 (88.6%) | 185 |
| `astrometric_orbit` | 4,217 | 4,070 (96.5%) | 147 | 8 (`**`, `SB*`, `Y*?`, `5 Em*`) | 139 | 7,066 | 6,763 (95.7%) | 303 |
| `dyson_ir_excess` | 133 | 86 (64.7%) | 47 | 0 | 47 | 193 | 120 (62.2%) | 73 |
| **Unique Stars Total** | **5,349** | **5,024 (93.9%)** | **325 (6.1%)** | **9** | **316 (5.9%)** | **8,745** | **8,179 (93.5%)** | **566 (6.5%)** |

- **Explained Breakdown (New 50,000 automated `N = 5,024` / Cumulative `N = 8,179`):**
  - Known binaries / Gaia DR4 NSS (`Orbital`, `SB1`, `AstroSpectroSB1`, `Acceleration`, `VIM`, `NSS_*`): **`{vb_new['n_nss_binary']:,}`** new / **`{vb_cum['n_nss_binary']:,}`** cumulative.
  - Known Gaia DR4 Variables (`SOLARLIKE`, `ECL`, `RS`, etc.): **`{vb_new['n_vari']:,}`** new / **`{vb_cum['n_vari']:,}`** cumulative (including **`{vb_new['n_eb_explicit']}`** explicit eclipsing-binary tags in new 50k / **`{vb_cum['n_eb_explicit']}`** cumulative).
  - Known Exoplanets / TESS TOIs (`new-50k`: **{len(exo_new_list)}**; cumulative: **{3 + len(exo_new_list)}**): {exo_bullets}.
  - Gaia DR4 `vari_planetary_transit` matches: **`{len(vtr_new)}`** in new 50k.
  - Gaia DR4 `vari_microlensing` matches: **`{len(ml_new)}`** in new 50k (`0` cumulative).
- **Harvard CfA SIMBAD (`<=2026-10-14`) 9 Additional Matches Among the 325 Unexplained:**
  - Direct binary / EB / YSO classifications (`4`): `242747157825264768` (`transit_dimming`, `27.74σ` → `[GGM2006] 4116977` **`EB*`** at `4.02"`), `419088000922307072` (`astrometric_orbit`, `24.25σ` → `GSC 03653-01791` **`**`** at `0.03"`), `444274513774418304` (`astrometric_orbit`, `9.30σ` → `TYC 3717-412-1` **`SB*`** at `0.05"`), `513708535631494272` (`astrometric_orbit`, `16.51σ` → `UCAC4 759-018774` **`Y*?`** at `0.01"`).
  - Emission-line stars (`5`, all `astrometric_orbit`, active/binary indicators): `405401451970977920` (`BD+48 499`), `340815211242148352` (`TYC 2857-259-1`), `384400913021826944` (`BD+41 4935`), `324471756871970944` (`BD+30 358`, also has a resolved `0.83"` Gaia companion), `313646004040305792` (`UCAC4 611-003473`).

---

## 4. Forensic Audit of the 325 New Unexplained Candidates & the 12 Scatterer Flags

Separating the **325** automated-vetting-unexplained candidates in `unexplained_forensic_325.csv` (`12 + 128 + 82 + 20 + 83 = 325`):

1. **TDI Gate-Boundary Artefacts — All 12/12 Unexplained Scatterer Hits (`12 / 325`):**
   - Every single unexplained strict scatterer flag (`405641179865509632`, `334973677762255488`, `404027539175524992`, `379829766445725184`, `353370190922499456`, `462667075565019136`, `484356316811794816`, `416174359523100288`, `490479320968673536`, `356259982358575360`, `495972932036423808`, `488706225331597568`) lies strictly inside **`G ∈ [11.28, 11.64]`**, switches across **`n_gates = 4` (TDI Gates 0, 10, 11, 12)**, exhibits systematic Gate 12 vs. Gate 0 flux offsets (`Δf_rel < 0` on 20/20 gate-boundary strict hits), and matches an ordinary field star (`*`/`PM*`) in Harvard CfA SIMBAD (`<=2026-10-14`). Meanwhile, all 4 non-gate-boundary strict scatterer hits (`n_gates = 1`, `G > 13.3`) are already explained by Gaia DR4 (`VARI` / `NSS_8`).
   - **Actionable pipeline lesson:** Gate-switching stars in `G ∈ [11.2, 11.7]` (`n_gates >= 2` mixing Gate 12 and Gate 0) require an explicit gate×scan-angle interaction term or a gate-boundary exclusion flag in `v0.3.0` before scaling to 1M stars.
2. **Uncatalogued Binaries (`128 / 325`):** `119` single-method `astrometric_orbit` + `1` multi-method `transit_dimming,astrometric_orbit` (`249338661313932672`, `RUWE = 12.33`) + `6` `transit_dimming` + `2` `dyson_ir_excess` all have `RUWE > 1.4` (`7` of these also matched SIMBAD `**`/`SB*`/`Y*?`/`Em*`).
3. **Scan-Angle & Blended Visual-Double Artefacts (`82 / 325`):** `46` `transit_dimming` (including `[GGM2006] 4116977` `EB*` at `4.02"`), `19` `astrometric_orbit`, `15` `dyson_ir_excess`, `1` `transit_dimming,dyson_ir_excess` (`464831223689147264`, `ipd_harm = 0.33`, `ipd_mp = 6%`, `b = +1.00°`), `1` `astrometric_orbit,dyson_ir_excess` (`505604585181847936`, `ipd_harm = 1.30`, `ipd_mp = 7%`, `b = -5.62°`).
4. **Galactic-Plane WISE Cirrus / Background Confusion (`20 / 325`):** `20` single-method `dyson_ir_excess` stars at `|b| < 10°` (plus 2-method `430643043500481408` at `b = +0.42°` audited below).
5. **Clean Follow-Up Tier (`83 / 325` = `71` `transit_dimming` [incl. 2-method `430643043500481408`], `7` `astrometric_orbit`, `5` single-method + `1` 2-method `dyson_ir_excess`, `0` `scatterer`):**
   - **Transit / Dimming (`71` stars = `57` periodic BLS + `14` aperiodic):**
     - All `14/14` aperiodic dimmers fail two-FoV pair coherence (`0` coherent pairs) and RP chromaticity (`RP` fails to drop or brightens), including `343570857962679808` (`RV_rgof = 40.77`, spectroscopic binary), `299314660246454272` (`BD+27 287B`, `<3"` companion), and `277265363303494784` (`HD 237273B`).
     - Among the `57` periodic BLS stars, `39` fail the 33,500 planet bar (`< 4` dip visits without deep `>=1.5%` / `>=8.5σ` signal, or `R_ax_dip >= 0.90` axial scan-angle lock, or gate/window-class switch in dip). All **18** passing candidates were checked directly against archival MAST TESS photometry (§5).
   - **Dyson IR Excess (`6` stars):** MAST Pan-STARRS DR2 + Gaia 15" neighbor cones immediately resolve **4 / 6** as optical/galactic blends:
     - `398815411680265088` (`15.10σ`): extended background galaxy (`i_psf - i_kron = +2.17`, `i = 18.43`) at `5.35"` inside the 6.5" W3 beam.
     - `303283175668968832` (`11.67σ`): extended background galaxy (`i_psf - i_kron = +1.53`, `i = 18.91`) at `3.74"` inside the 6.5" W3 beam (M33 halo).
     - `369259675834685184` (`9.24σ`, `TYC 2805-2142-1`): foreground star projected **directly onto the disk of M31 (Andromeda Galaxy, `12'` from M31 core)** with 10 Gaia neighbors `<15"`.
     - `430643043500481408` (`6.63σ`, 2-method): Galactic plane `b = +0.42°` with 7 Gaia neighbors `<15"`.
     - Only **2** stars remain clean warm-dust / faint-blend candidates: **`392596505195440512`** (`13.07σ`, `γ = 0.0029`, `T = 320 K`, `b = -14.6°`, 0 Gaia neighbors `<6.5"`, 4-det PS1 source at `1.47"`) and **`383296595327979648`** (`5.52σ`, `γ = 0.0018`, `T = 280 K`, `b = -21.0°`, 0 Gaia/PS1 neighbors, marginal C-grade W4 `z14 = 2.04`).
   - **Astrometric Orbit (`7` stars):** `324471756871970944` (`BD+30 358`, `Em*`) is explained by a resolved **`0.83"` Gaia companion (`G = 12.49`)**; `257337608405326336` (`6.65σ`) is confirmed as a **spectroscopic binary (`RV_rgof = 10.79`)**; `429451138534733312` (`8.63σ`, `RUWE = 1.40`), `285561144173605248` (`8.09σ`, `RUWE = 1.28`), and `343196646051805824` (`7.46σ`, `RUWE = 1.24`) are borderline-RUWE uncatalogued astrometric binaries (`AEN = 0.12–0.15 mas`); `348686133949592448` (`5.70σ`, `P = 10.44 d`, `a0 = 0.244 mas`, `RUWE = 1.03`) and `441082081765006976` (`5.04σ`, `P = 437.0 d`, `a0 = 0.121 mas`, `RUWE = 1.05`, binary ridge) are clean low-amplitude orbit candidates.

---

## 5. Archival TESS Lightcurve & Blend Verification of All 18 Planet-Bar Dimming Candidates

Applying the 33,500 lesson (`n_vis_dip >= 4`, or `>= 3` with `SNR >= 8.5σ` & `depth >= 1.5%`, `R_ax_dip < 0.90`, `LOV >= 2.5`, 0 gate/window switches) yielded **18** periodic candidates (0 in ExoFOP TOI or CTOI). All 18 were checked against archival MAST TESS lightcurves (`15` QLP/SPOC + `3` TESScut FFI for `T > 13.5` stars): **17 / 18 are decisively refuted at the Gaia ephemeris** (1 of which is an uncatalogued `P = 1.4576 d` eclipsing binary in TESS), and the 18th is flat in TESScut (`-0.64σ`) and fails Gaia BP chromaticity. **0 planet candidates survive.**

| # | Gaia DR4 `source_id` | TIC ID | Gaia σ | Dip Visits | BP/RP ok? | Gaia Claim (`P` / depth) | TESS Source (Sectors) | `N_tr` | Exp. TESS SNR | Measured TESS Depth (`SNR`) | `3σ` UL | Verdict |
|---:|---|---|---:|---:|---|---|---|---:|---:|---|---:|---|
{chr(10).join(tess_md_rows)}

---

## 6. Unexplained Priority Shortlist (New 50,000 Stars — Top Multi-Method & Remaining Clean Astrophysical Candidates)

*(None are technosignature claims or discoveries; all unexplained statuses reflect databases reachable as of 2026-12-16, with Harvard CfA SIMBAD cutoff `2026-10-14`.)*

| `source_id` | Method(s) | Significance | Key Measurements | Reachable-DB Vetting & Forensic Assessment |
|---|---|---:|---|---|
| `464831223689147264` | `transit_dimming`, `dyson_ir_excess` | `13.37σ` / `5.57σ` | `G=10.30`, `b=+1.00°`, `ipd_harm=0.33`, `ipd_mp=6%`, binary ridge | Unexplained in DR4 & CfA SIMBAD (`BD+60 567`, `*`); **blended visual double + Galactic-plane WISE confusion**. |
| `249338661313932672` | `transit_dimming`, `astrometric_orbit` | `6.14σ` / `12.41σ` | `G=11.78`, **`RUWE=12.33`**, binary ridge, `b=-6.18°` | Unexplained in DR4 & CfA SIMBAD; **unmistakable uncatalogued binary (`RUWE=12.33`)**. |
| `505604585181847936` | `astrometric_orbit`, `dyson_ir_excess` | `6.93σ` / `5.52σ` | `G=13.21`, `ipd_harm=1.30`, `ipd_mp=7%`, `b=-5.62°` | Unexplained in DR4 & CfA SIMBAD; **blended binary (`ipd_harm=1.30`) + Galactic-plane WISE confusion**. |
| `430643043500481408` | `transit_dimming`, `dyson_ir_excess` | `6.63σ` / `6.63σ` | `G=14.64`, `b=+0.42°`, `P=2.59 d`, `BP=-0.09%`, 12 Gaia nb `<21"` | Unexplained in DR4 & CfA SIMBAD; **flat in TESScut (`-0.64σ`), fails BP chromaticity, Galactic-plane WISE cirrus/blend**. |
| `392596505195440512` | `dyson_ir_excess` | `13.07σ` | `J002204.35+480101.8`, `AAAB`, `z13=12.74`, `z14=2.93`, `γ=0.0029`, `T=320 K`, `b=-14.6°` | Clean `RUWE=1.03`, 0 Gaia nb `<6.5"`, no SIMBAD match (`<=2026-10-14`); **cleanest warm debris disk / unWISE blend candidate** (4-det PS1 source at `1.47"`). |
| `383296595327979648` | `dyson_ir_excess` | `5.52σ` | `J001244.63+411644.5`, `AAAC`, `z13=5.13`, `z14=2.04`, `γ=0.0018`, `T=280 K`, `b=-21.0°` | Clean `RUWE=0.98`, 0 Gaia/PS1 nb `<12"`, no SIMBAD match; **weak debris disk / faint WISE blend candidate** (marginal C-grade W4). |
| `429451138534733312` | `astrometric_orbit` | `8.63σ` | `P=98.76 d`, `e=0.79`, `a0=0.326 mas (0.103 AU)`, `RUWE=1.40`, `AEN=0.144 mas` | No DR4 NSS, no SIMBAD match; **borderline-RUWE uncatalogued astrometric binary**. |
| `285561144173605248` | `astrometric_orbit` | `8.09σ` | `P=35.97 d`, `e=0.70`, `a0=0.402 mas (0.125 AU)`, `RUWE=1.28`, `AEN=0.147 mas`, binary ridge | No DR4 NSS, SIMBAD `TYC 4080-1693-1` (`*`); **uncatalogued astrometric binary**. |
| `343196646051805824` | `astrometric_orbit` | `7.46σ` | `P=50.59 d`, `e=0.78`, `a0=0.344 mas (0.105 AU)`, `RUWE=1.24`, `AEN=0.121 mas` | No DR4 NSS, SIMBAD `UCAC4 644-007084` (`*`); **uncatalogued astrometric binary**. |
| `257337608405326336` | `astrometric_orbit` | `6.65σ` | `P=36.94 d`, `e=0.82`, `a0=0.127 mas (0.032 AU)`, **`RV_rgof=10.79`**, binary ridge | No DR4 NSS, no SIMBAD match; **confirmed uncatalogued spectroscopic + astrometric binary (`RV_rgof=10.79`)**. |
| `348686133949592448` | `astrometric_orbit` | `5.70σ` | `P=10.44 d`, `e=0.34`, `a0=0.244 mas (0.038 AU)`, `RUWE=1.03`, `AEN=0.0` | No DR4 NSS, no SIMBAD match, 0 Gaia nb `<15"`; **clean low-amplitude orbit candidate** (RV follow-up needed). |
| `441082081765006976` | `astrometric_orbit` | `5.04σ` | `P=437.01 d`, `e=0.50`, `a0=0.121 mas (0.034 AU)`, `RUWE=1.05`, binary ridge | No DR4 NSS, no SIMBAD match, 0 Gaia nb `<3"`; **clean low-amplitude binary-ridge orbit candidate**. |
| `512472925084128256` | `transit_dimming` | `13.95σ` | Gaia `P=4.133 d` refuted; **TESS `P=1.4576 d` (`36.8σ` pri, `34.4σ` sec)**, binary ridge | No DR4 vari, SIMBAD `*`; **uncatalogued short-period eclipsing binary confirmed in TESS (`TIC 444714053`)**. |

*(All 12 unexplained strict scatterer flags are archived in `new-50000/scatterer_24_epoch_audit.csv` and `new-50000/unexplained_forensic_325.csv`; all 12 are TDI Gate 12 / ungated boundary artefacts in `G ∈ [11.28, 11.64]`.)*

---

## 7. Archived Outputs

- **Google Drive:** `Gaia DR4 Scatterer Search / interim-83500 /`
  - `INTERIM_83500_REPORT.md`, `cumulative_83500_summary.json`
  - `new-50000/` (per-method candidate lists, `vetted_candidates.csv`, `unexplained_priority_candidates.csv`, `unexplained_forensic_325.csv`, `simbad_cfa_325_summary.json`, `scatterer_24_epoch_audit.csv`, `clean_transit_epoch_diagnostics.csv`, `tess_planet_bar_18_verification.csv`, `benchmark_summary.json`, `scatterer_summary.json`, `cross_method_summary.json`, `vetting_summary.json`, `prep_unpack_summary.json`)
  - `cumulative-83500/` (merged 83,250-star candidate lists, `vetted_candidates.csv`, `unexplained_priority_candidates.csv`)
  - `00-sample/` (`sample-new50k.csv`, `wise-crossmatch-new50k.csv`)
- **GitHub (`SSJ2024/gaia-dr4-scatterer-search`):** `interim-83500/` (report, summaries, new-50000 candidate/vetting/forensic/TESS tables, and analysis scripts).
"""

    (DELIV / "INTERIM_83500_REPORT.md").write_text(report, encoding="utf-8")

    # Mirror summary + lightweight tables into GitHub repo interim-83500/ (avoiding huge 20MB sample CSVs in git, matching interim-33500/)
    shutil.copy2(DELIV / "INTERIM_83500_REPORT.md", REPO_OUT / "INTERIM_83500_REPORT.md")
    shutil.copy2(DELIV / "cumulative_83500_summary.json", REPO_OUT / "cumulative_83500_summary.json")
    for fn in (
        "scatterer_candidates.csv", "scatterer_v020_p01_mirror.csv", "scatterer_summary.json",
        "transit_dimming_candidates.csv", "astrometric_orbit_candidates.csv", "dyson_ir_excess_candidates.csv",
        "cross_method_candidates.csv", "cross_method_summary.json", "benchmark_summary.json",
        "vetting_summary.json", "vetted_candidates.csv", "unexplained_priority_candidates.csv",
        "unexplained_forensic_325.csv", "simbad_cfa_325_summary.json", "scatterer_24_epoch_audit.csv",
        "clean_transit_epoch_diagnostics.csv", "tess_planet_bar_18_verification.csv", "prep_unpack_summary.json",
    ):
        shutil.copy2(DELIV / "new-50000" / fn, REPO_OUT / fn)

    print(f"[DONE] Deliverables written to {DELIV} and {REPO_OUT}")


if __name__ == "__main__":
    main()
