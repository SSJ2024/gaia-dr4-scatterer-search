"""Build ranked follow-up report, CSV table, JSON, and plots under
interim-151786/followup-13/ for the 13 clean new candidates from interim-151786.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Dict, List

import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-151786-work")
F13_WORK = WORK / "followup-13"
OUT = REPO / "interim-151786" / "followup-13"
PLOTS_OUT = OUT / "plots"
OUT.mkdir(parents=True, exist_ok=True)
PLOTS_OUT.mkdir(parents=True, exist_ok=True)

RANKED_SPEC: List[Dict] = [
    {
        "rank": 1, "source_id": 880706378604221056, "name": "TYC 2467-136-1",
        "tier": "Tier 1 — High-Confidence Uncatalogued Binary",
        "verdict": "Strongest uncatalogued astrometric + spectroscopic binary (triple confirmation: AL -79.2%, RV_rgof=23.4, dPM=25.0σ)",
        "mass_or_ir": "M1≈0.68 M☉; M2_dark=0.153 M☉ (160 M_Jup, K1=3.4 km/s) or MS 0.16–0.51 M☉ (a≈2.5 AU ≈ 27 mas)",
        "settling_obs": "4–6 optical RV epochs over 1–2 yr + AO/speckle imaging (27 mas binary is directly resolvable).",
    },
    {
        "rank": 2, "source_id": 858331488776414592, "name": "TYC 3831-284-1",
        "tier": "Tier 1 — High-Confidence Uncatalogued Binary",
        "verdict": "Cleanest multi-cycle binary (12.5 full orbits, exact 2D-LS match P=147.7 d, RV_rgof=12.3, dPM=6.3σ, 0 neighbors <15\")",
        "mass_or_ir": "M1≈1.04 M☉; M2_dark=0.069 M☉ (72.4 M_Jup BD boundary, K1=3.4 km/s) or equal-mass MS 0.96 M☉ (binary ridge)",
        "settling_obs": "5–6 high-resolution optical spectra over 3–5 months (separates SB2 equal-mass MS binary from SB1 72 M_Jup BD).",
    },
    {
        "rank": 3, "source_id": 846077294245906688, "name": "Gaia DR4 846077294245906688",
        "tier": "Tier 1 — Intriguing Compact/WD Binary Candidate",
        "verdict": "3.94 full orbits (exact 2D-LS P=457.2 d, AL -61.0%, dPM=10.9σ), single-star MS CMD, NO MS solution fits a0=0.361 AU; quiet RV (rgof=1.02 -> face-on i<15° or <6\" visual neighbor)",
        "mass_or_ir": "M1≈0.97 M☉; M2_dark=0.380 M☉ (398 M_Jup, K1 sin i=8.9 km/s), MS solutions=[] (a0 > max_a0_MS=0.332 AU -> dark WD candidate)",
        "settling_obs": "AO/speckle imaging (check the <6\" Gaia neighbor) + 4–6 optical RV epochs (σ < 0.2 km/s) over 6–12 months.",
    },
    {
        "rank": 4, "source_id": 559607751609306112, "name": "Gaia DR4 559607751609306112",
        "tier": "Tier 1 — Substellar / Long-P Binary Candidate",
        "verdict": "Isolated fgk_ms star with 15.7σ DR4–DR3 dPM, AL -50.9%, RUWE=1.17; small photocenter a0=0.046 AU allows a 15.6 M_Jup substellar companion or near-equal-mass binary",
        "mass_or_ir": "M1≈0.92 M☉; M2_dark=0.0149 M☉ (15.6 M_Jup super-Jupiter/BD, K1=0.31 km/s) or equal-mass MS 0.90 M☉",
        "settling_obs": "4–6 precise optical RV epochs (σ < 0.05 km/s) over 1–2 yr + AO/speckle imaging (~10 mas).",
    },
    {
        "rank": 5, "source_id": 634754045605308800, "name": "AllWISE J093043.81+203147.8",
        "tier": "Tier 1 — Cleanest Unblended IR-Excess Candidate",
        "verdict": "Strongest completely isolated IR excess (W3 5.88σ = 1.23× photosphere + W4 2.15σ, 0 neighbors <15\" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.05σ rules out companion)",
        "mass_or_ir": "T_dust≈202 K, L_IR/L*≈0.0068, R_dust≈0.79 AU (warm debris disk vs faint r>21 background dusty galaxy in 6.5\" W3 beam)",
        "settling_obs": "High-resolution 10–12 μm imaging (N-band AO / JWST MIRI) + unWISE W3/W4 centroid check.",
    },
    {
        "rank": 6, "source_id": 604378383324816256, "name": "Gaia DR4 604378383324816256",
        "tier": "Tier 2 — Solid Long-Period Binary",
        "verdict": "Strongest DR4–DR3 PM anomaly in set (34.3σ, AL -82.9%, P~5–7+ yr); 1 Gaia neighbor <6\" (contratio=1.04)",
        "mass_or_ir": "M1≈0.96 M☉; M2_dark=0.105 M☉ (110 M_Jup, K1=1.94 km/s) or MS 0.11–0.84 M☉",
        "settling_obs": "AO/speckle imaging (separate <6\" visual neighbor from ~11 mas inner orbit) + 4–5 RV epochs over 1–2 yr.",
    },
    {
        "rank": 7, "source_id": 670041359471343616, "name": "Gaia DR4 670041359471343616",
        "tier": "Tier 2 — Multi-Cycle Dark/WD Binary Candidate",
        "verdict": "26.7 full orbits (exact 2D-LS P=68.44 d, AL -43.1%, RUWE=1.17, dPM=2.35σ, 0 neighbors <6\"), NO MS solution fits a0=0.108 AU -> dark WD binary candidate",
        "mass_or_ir": "M1≈0.69 M☉; M2_dark=0.337 M☉ (353 M_Jup, K1 sin i=24.8 km/s), MS solutions=[] (a0 > max_a0_MS=0.084 AU)",
        "settling_obs": "4–5 optical RV epochs over 2–4 months (K1 ≈ 25 km/s easily measured even at G=14.8).",
    },
    {
        "rank": 8, "source_id": 813301986493904128, "name": "AllWISE J093112.71+404125.2",
        "tier": "Tier 2 — Clean Dual-Band (AABB) IR-Excess Candidate",
        "verdict": "Best dual-band W3+W4 isolated IR excess (ph_qual=AABB, W3 2.6σ + W4 3.95σ, 0 neighbors <15\" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.21σ)",
        "mass_or_ir": "T_dust≈141 K, L_IR/L*≈0.0076, R_dust≈2.05 AU (cool debris disk vs faint background dusty galaxy)",
        "settling_obs": "High-resolution 10–20 μm imaging (JWST MIRI / ground N-band AO) + unWISE W3/W4 centroid check.",
    },
    {
        "rank": 9, "source_id": 737237080593304704, "name": "Gaia DR4 737237080593304704",
        "tier": "Tier 2 — Clean Short-Period Binary Candidate",
        "verdict": "70.6 full orbits (exact 2D-LS P=25.93 d, AL -42.9%, RUWE=1.09, 0 neighbors <15\", quiet TESS contratio=0.007)",
        "mass_or_ir": "M1≈0.87 M☉; M2_dark=0.186 M☉ (195 M_Jup, K1 sin i=13.1 km/s) or MS 0.19–0.66 M☉",
        "settling_obs": "4–5 optical RV epochs over 1–2 months (K1 ≈ 13 km/s settles orbit in ~3 weeks).",
    },
    {
        "rank": 10, "source_id": 863113745882193280, "name": "AllWISE J114539.76+625356.2",
        "tier": "Tier 2 — Clean Moderate-SNR IR-Excess Candidate",
        "verdict": "Isolated high-latitude (b=+52.6°) IR excess (W3 3.59σ + W4 2.60σ, AAAC, 0 neighbors <15\" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=0.92σ)",
        "mass_or_ir": "T_dust≈168 K, L_IR/L*≈0.0039, R_dust≈1.30 AU (debris disk vs faint background dusty galaxy)",
        "settling_obs": "High-resolution 10–12 μm imaging + unWISE W3/W4 centroid check.",
    },
    {
        "rank": 11, "source_id": 568956864618940800, "name": "AllWISE J020150.45+811734.4",
        "tier": "Tier 2 — Clean IR-Excess Candidate (Mild W2 Scatter)",
        "verdict": "Isolated IR excess (W3 3.71σ + W4 2.01σ, AAAC, 0 neighbors <6\", NEOWISE-R co-moving, dPM=0.17σ), mild NEOWISE W2 scatter (χ²=4.5)",
        "mass_or_ir": "T_dust≈184 K, L_IR/L*≈0.0024, R_dust≈1.46 AU (warm debris disk vs variable background AGN)",
        "settling_obs": "High-resolution 10–12 μm imaging + epoch-level NEOWISE W2 variability inspection.",
    },
    {
        "rank": 12, "source_id": 843677472680850432, "name": "TYC 3824-603-1",
        "tier": "Tier 3 — Real Binary with Aliased Pipeline Period",
        "verdict": "Real binary (dPM=7.94σ, binary ridge), but pipeline P=28.55 d is an alias (implies unphysical 21 M☉ & K1=263 km/s vs RV_rgof=-0.47); 2D-LS peak at P=325 d gives physical binary + <6\" neighbor",
        "mass_or_ir": "M1≈1.05 M☉; at 2D-LS P=325 d: M2_dark=0.264 M☉ (277 M_Jup, K1=6.8 km/s) or MS 0.28–0.75 M☉",
        "settling_obs": "AO/speckle imaging (check <6\" neighbor) + 4–5 RV epochs over 6–12 months to lock true period.",
    },
    {
        "rank": 13, "source_id": 844901091682648320, "name": "AllWISE J114010.61+563128.4",
        "tier": "Tier 3 — Compromised (8.64\" SDSS Galaxy Blend)",
        "verdict": "Likely W3 PSF-wing contamination from catalogued z=0.113 galaxy SDSS J114011.57+563132.7 (cz=33,770 km/s) at 8.64\" (found by 60\" Harvard CfA SIMBAD cone); W4 upper limit (AAAU)",
        "mass_or_ir": "Apparent W3=1.22 mJy (8.96σ, T≈210 K), but 8.64\" galaxy sits directly in 6.5\" W3 beam wings",
        "settling_obs": "10–12 μm imaging or unWISE W3 cutout to verify W3 centroid shift toward SDSS J114011.57+563132.7.",
    },
]


def main() -> None:
    full = json.loads((F13_WORK / "followup_13_full_analysis.json").read_text(encoding="utf-8"))

    # Copy plots and full JSON into repo deliverable folder
    for p in sorted((F13_WORK / "plots").glob("*.png")):
        shutil.copy2(p, PLOTS_OUT / p.name)
    shutil.copy2(F13_WORK / "followup_13_full_analysis.json", OUT / "followup_13_full_analysis.json")

    # Build ranked CSV
    csv_rows = []
    for sp in RANKED_SPEC:
        sid = sp["source_id"]
        st = full["stars"][str(sid)]
        g4c = st["gaia_dr4_cached_0809utc"]
        tinfo = st["tess_qlp_spoc"]
        if st["group"] == "astrometric_orbit":
            o = st["deep_orbit"]
            sig_str = f"{st['pipeline_significance']:.2f}σ; P={o['p_pipeline_d']:.1f}d (2D-LS={o['p_2d_ls_peak_d']:.1f}d), a0={o['a0_au_pipeline']:.3f}AU, AL -{o['al_rms_drop_pct']:.1f}%"
            plot_fn = o["plot_file"]
        else:
            dy = st["deep_dyson"]
            sig_str = f"{st['pipeline_significance']:.2f}σ; W3 exc={dy['w3_exc_mjy']:.2f}mJy ({dy['w3_exc_sigma']:.1f}σ), ph={dy['ph_qual']}, T={dy['t_dust_k']:.0f}K, L_IR/L*={dy['l_ir_over_l_star']:.4f}"
            plot_fn = dy["plot_file"]
        csv_rows.append({
            "rank": sp["rank"],
            "source_id": sid,
            "name": sp["name"],
            "method": st["group"],
            "tier": sp["tier"],
            "phot_g_mean_mag": round(st["phot_g_mean_mag"], 3),
            "distance_pc": round(st["distance_pc"], 1),
            "pipeline_sig": round(st["pipeline_significance"], 2),
            "signal_summary": sig_str,
            "mass_or_ir_summary": sp["mass_or_ir"],
            "rv_rgof": g4c.get("rv_rgof"),
            "dpm_dr4_dr3_sigma": g4c.get("dpm_dr4_minus_dr3_sigma"),
            "tess_status": tinfo.get("status"),
            "tess_cdpp_ppm": tinfo.get("cdpp_1hr_ppm"),
            "verdict": sp["verdict"],
            "settling_observation": sp["settling_obs"],
            "plot_file": f"plots/{plot_fn}",
        })
    df_rank = pd.DataFrame(csv_rows)
    df_rank.to_csv(OUT / "followup_13_ranked_table.csv", index=False)

    # Build comprehensive markdown report
    md = [
        "# Deep Multi-Archive Follow-Up of the 13 Clean New Candidates (`interim-151786 / followup-13`)",
        "",
        "**Date:** 18 December 2026  ",
        "**Scope:** All 13 clean new candidates from `interim-151786` (`batch-0168`–`batch-0304`, `68,453` new stars): **8 uncatalogued astrometric orbits** and **5 clean unblended Dyson IR-excess candidates**.  ",
        "**Epistemic & Wording Policy:** *No technosignature claim is made. Candidates are not discoveries. \"Uncatalogued\" means uncatalogued in the databases that could be reached (with archive cutoffs and maintenance windows noted explicitly below).*",
        "",
        "---",
        "",
        "## 1. Archive Reachability Summary",
        "",
        "| Archive / Service | Status | Notes |",
        "|---|---|---|",
        f"| **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu`) | **OK (13/13)** | Live `60\"` cone + cached `6\"` cone HTTP 200; **data ingested to `2026-10-14`** (post-October catalogue entries may still appear uncatalogued). Found `8.64\"` galaxy `SDSS J114011.57+563132.7` near `844901091682648320`. |",
        "| **CDS Strasbourg primary SIMBAD / VizieR** | **Degraded / Unreachable** | Primary SIMBAD TAP HTTP 404 & VizieR timeouts due to ongoing CDS Strasbourg cybersecurity incident. |",
        "| **ESA Gaia DR4 & DR3 TAP** (`nss_*`, `vari_*`, `RV_rgof`, `dPM`, `60\"` nb) | **Pre-maintenance 08:08–08:09 UTC live cache** | All 13 stars verified across 10 DR4/DR3 `nss_*`/`vari_*` tables (`0/13` in any NSS table; `846077294245906688` in `vari_summary` without class), `RV_rgof`, `AEN`, `DR4–DR3 dPM`, and `60\"` neighbors at 08:08–08:09 UTC prior to ESA's scheduled 09:00–11:00 UTC (10:00–12:00 CET) maintenance window. |",
        "| **IRSA AllWISE (`15\"` cone + 2MASS JHK)** | **OK (13/13)** | Full W1–W4 photometry, `ext_flg`, `nb`, `ph_qual`, `cc_flags`, 2MASS `JHK`. |",
        "| **IRSA NEOWISE-R multi-epoch (`10 yr` W1/W2 + PM drift)** | **OK (13/13)** | `280–509` epochs per IR-excess star over `~9.96 yr`; tests W1/W2 variability & co-moving proper-motion drift. |",
        "| **MAST Pan-STARRS DR2 (`15\"` cone)** | **OK (13/13)** | `g, r, i, z, y` PSF & Kron magnitudes (`psf − kron` extendedness) + optical neighbor audit. |",
        "| **MAST TIC v8 + Archival TESS QLP/SPOC** | **OK (13/13 TIC; 11/13 TESS LCs)** | `11/13` have archival QLP light curves (`2–4` sectors); `670041359471343616` (`G=14.76`) & `844901091682648320` (`G=14.53`) are fainter than QLP's `T=13.5` primary cutoff. |",
        "| **NASA Exoplanet Archive & TESS TOI** | **OK (13/13, 0 matches)** | Checked `pscomppars` (`15\"`) and `toi` (`13` TICs); `0` matches. ExoFOP CTOI CSV download timed out. |",
        "| **Hipparcos-Gaia (Hipparcos-2 / HGCA)** | **OK (0/13 in Hipparcos)** | All 13 stars are fainter than Hipparcos completeness (`G = 10.87–14.76`); **Gaia DR4–DR3 proper-motion anomaly (`dPM`)** evaluated for all 13 instead. |",
        "",
        "---",
        "",
        "## 2. Ranked Summary Table (All 13 Candidates)",
        "",
        "| Rank | `source_id` (Method) | `d` (pc) / `G` | Signal Numbers | Companion Mass / IR Physics | Verdict | Settling Observation |",
        "|---:|---|---:|---|---|---|---|",
    ]
    for row in csv_rows:
        md.append(
            f"| **{row['rank']}** | `{row['source_id']}` ({row['method']}) | {row['distance_pc']:.1f} / {row['phot_g_mean_mag']:.2f} | "
            f"{row['signal_summary']} | {row['mass_or_ir_summary']} | {row['verdict']} | {row['settling_observation']} |"
        )

    md += ["", "---", "", "## 3. Candidate-by-Candidate Deep Dossiers", ""]
    for sp, row in zip(RANKED_SPEC, csv_rows):
        sid = sp["source_id"]
        st = full["stars"][str(sid)]
        g4c = st["gaia_dr4_cached_0809utc"]
        tinfo = st["tess_qlp_spoc"]
        nw = st.get("neowise_r") or {}
        md += [
            f"### Rank {sp['rank']}: `{sid}` — {sp['name']} (`{st['group']}`)",
            f"- **Tier:** {sp['tier']}",
            f"- **Coordinates & Distance:** `RA = {st['ra']:.5f}°`, `Dec = {st['dec']:+.5f}°` (`b = {st['b']:+.1f}°`), **`d = {st['distance_pc']:.1f} pc`**, `G = {st['phot_g_mean_mag']:.2f}`, `BP − RP = {st['bp_rp']:.2f}`, CMD band `{st['cmd_band']}`.",
            f"- **Signal:** {row['signal_summary']}.",
            f"- **Physical Interpretation:** {sp['mass_or_ir']}.",
            f"- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `{st.get('simbad_cfa_60', [])[:2]}`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = {g4c.get('rv_rgof')}`, `DR4–DR3 dPM = {g4c.get('dpm_dr4_minus_dr3_sigma')}σ`, `Gaia nb <6\" = {g4c.get('gaia_nb_6arcsec')}`, `<15\" = {g4c.get('gaia_nb_15arcsec')}`); TESS: `{tinfo.get('status')}` (`{tinfo.get('n_sectors', 0)}` sectors, `CDPP = {tinfo.get('cdpp_1hr_ppm')} ppm`, `contratio = {tinfo.get('contratio')}`); NEOWISE-R: `{nw.get('n_epochs')}` epochs over `{nw.get('mjd_span_yr')} yr` (`W1 χ² = {nw.get('w1_red_chi2')}`, `W2 χ² = {nw.get('w2_red_chi2')}`, `PM_NW = ({nw.get('pmra_neowise_masyr')}, {nw.get('pmdec_neowise_masyr')})` vs. `PM_Gaia = ({st['pmra']:.1f}, {st['pmdec']:.1f}) mas/yr`).",
            f"- **Assessment:** {sp['verdict']}.",
            f"- **Settling Observation:** {sp['settling_obs']}",
            f"- **Diagnostic Plot:** `plots/{Path(row['plot_file']).name}`",
            "",
        ]

    (OUT / "FOLLOWUP_13_REPORT.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"Built followup-13 deliverables in {OUT}: {len(list(OUT.iterdir()))} items + {len(list(PLOTS_OUT.glob('*.png')))} PNGs")


if __name__ == "__main__":
    main()
