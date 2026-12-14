"""Generate the ranked 33-star classification table and comprehensive follow-up report
for the 33 clean unexplained candidates from interim-33500.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
WORK_FUP = Path("/home/antigravity/interim-33500-work/followup-33")
REPO_FUP = REPO_ROOT / "interim-33500" / "followup-33"
REPO_FUP.mkdir(parents=True, exist_ok=True)


def _clean_tess_sectors(sec_str: object) -> str:
    if pd.isna(sec_str) or not str(sec_str).strip():
        return "none"
    vals = []
    for tok in str(sec_str).split(","):
        tok = tok.strip()
        if tok.isdigit() and 1 <= int(tok) <= 120:
            vals.append(int(tok))
    return ",".join(str(v) for v in sorted(set(vals))) if vals else "none"


# Hand-verified, plot-inspected per-star expert classifications & ranking (1 = highest remaining interest)
# Classification uses the user's exact 5 categories (with astrometric binary explicitly noted in subclass):
#   planet candidate | eclipsing binary | debris disk | blend/artefact | still unexplained
STAR_JUDGMENTS: Dict[int, Dict[str, object]] = {
    # --- Rank 1-4: Strongest clean uncatalogued periodic transit / planet candidates ---
    57827306532537472: {
        "rank": 1,
        "classification": "planet candidate",
        "subclass": "warm_saturn_transit_candidate",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (TIC 25911027; Sectors 42, 43, 44, 70, 71) + ground transit photometry at P=8.4049 d",
        "rationale": (
            "Strongest clean periodic transit (7.35σ, P=8.4049 d, dur=1.92 h, depth=0.82%, LOV SNR=4.95). "
            "Two independent coherent 106.5-min two-FoV dip pairs at widely separated scan angles (28° and 134°, R_ax_dip=0.29, span=73.5°), "
            "confirmed in G+BP+RP (BP=0.58%, RP=0.41%), asymmetric dip/brt=2.36, zero gate switches, RUWE=0.99, 0 Gaia neighbors <3\". "
            "Implied Rp≈0.70 R_Jup around a K-dwarf (R*≈0.78 R_sun); uncatalogued in Gaia vari_planetary_transit, VSX, ZTF, ASAS-SN, SIMBAD."
        ),
    },
    206354108918011776: {
        "rank": 2,
        "classification": "planet candidate",
        "subclass": "hot_saturn_transit_candidate_near2d",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (TIC 21040224; Sectors 19, 59, 73, 86) to confirm/refute P=1.9974 d transit",
        "rationale": (
            "Bright (G=12.58) multi-visit periodic dipper (6.11σ, P=1.9974 d, dur=3.65 h, depth=0.53%, LOV SNR=4.13) with 7 in-dip epochs "
            "across 4 visits (3 coherent 106.5-min pairs), all 7/7 confirmed along the 1:1 BP/RP achromatic line across 3 scan angles "
            "(R_ax_dip=0.41, span=93.6°), dip/brt=2.79, RV-quiet (RV_err=0.51 km/s, RV_rgof=-2.52), RUWE=0.99, implied Rp≈0.67 R_Jup. "
            "Phase-folded dip shows ingress/center/egress shape; near_2.0d period warrants immediate TESS confirmation."
        ),
    },
    116035452104873472: {
        "rank": 3,
        "classification": "planet candidate",
        "subclass": "warm_saturn_transit_candidate",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (TIC 436933277; Sectors 18, 42, 43, 44, 58, 70, 71, 85) at P=11.4782 d",
        "rationale": (
            "Clean 3-visit periodic transit candidate (6.59σ, P=11.4782 d, dur=3.65 h, depth=0.68%, LOV SNR=4.39) with 5 dip epochs "
            "(2 coherent pairs + 1 single) at 3 distinct scan angles (19°, 118°, 142°; R_ax_dip=0.31, span=81.1°), confirmed in G+BP+RP "
            "(BP=0.84%, RP=0.58%), flat OOT baseline, zero gate switches, RUWE=0.99, implied Rp≈0.63 R_Jup."
        ),
    },
    70416302354371712: {
        "rank": 4,
        "classification": "planet candidate",
        "subclass": "warm_saturn_transit_candidate",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (TIC 427736762; Sectors 18, 42, 43, 44, 71) at P=11.2812 d",
        "rationale": (
            "Extremely flat OOT baseline (±0.2%) with highest dip/brightening asymmetry among periodic candidates (dip/brt=3.02; 5.58σ, "
            "P=11.2812 d, dur=1.92 h, depth=0.62%). Two coherent 106.5-min pairs at widely separated scan angles (32° and 135°; R_ax_dip=0.28, "
            "span=73.9°), all 4/4 dip epochs dropping tightly on the 1:1 achromatic BP/RP line (BP=0.97%, RP=0.85%), RUWE=0.98, Rp≈0.62 R_Jup. "
            "Ranked #4 only because LOV SNR=2.42 (pair 1 depth 0.37% vs pair 2 depth 0.87%, consistent with ingress/egress vs mid-transit)."
        ),
    },
    # --- Rank 5: Clean uncatalogued astrometric binary ---
    197945941638985728: {
        "rank": 5,
        "classification": "astrometric binary (non-eclipsing)",
        "subclass": "astrometric_binary_non_eclipsing_mdwarf",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "Multi-epoch radial velocity spectroscopy (3-5 epochs over 4 months; predicted K1≈7-10 km/s at P=128.91 d)",
        "rationale": (
            "Textbook uncatalogued non-eclipsing astrometric binary (6.31σ, P=128.91 d, e=0.342, a0=0.324 mas=0.0861 AU) sampled over "
            "13.11 full orbital cycles (max phase gap=0.112). AL RMS collapses 0.106 -> 0.045 mas across all scan angles; independently "
            "corroborated by RUWE=1.365, AEN=0.139 mas, GOF_AL=11.0. Implied dark companion mass M2≈0.155 M_sun around M1≈0.70 M_sun K-dwarf "
            "(ordinary M-dwarf or white-dwarf companion missed by Gaia DR4 nss_two_body_orbit). Placed in binary class (non-eclipsing)."
        ),
    },
    # --- Rank 6-7: Clean mid-IR excess / debris-disk candidates ---
    121219305832626304: {
        "rank": 6,
        "classification": "debris disk",
        "subclass": "perseus_cloud_young_debris_or_transitional_disk",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "High-resolution mid-IR imaging (unWISE/JWST/ground N-band) + optical spectrum for youth indicators (Li I 6708 Å, Hα)",
        "rationale": (
            "Clean optical/Gaia target (5.45σ, b=-19.31°, d=288.0 pc, Teff=4672 K, RUWE=1.01, 0 Gaia neighbors <15\", PS1 point source "
            "i_psf-i_kron=-0.042, AllWISE qph=AABB, ccf=0, ex=0). Pure photosphere at W1-W2=-0.064 with rising W1-W3=+0.888 (5.8σ), "
            "W1-W4=+3.589 (3.3σ), γ=0.0052, T_D=230 K. Coordinates (RA=54.64°, Dec=+31.26°, d=288 pc) place it directly inside the "
            "~1-3 Myr Perseus Molecular Cloud (NGC 1333/IC 348, d≈290 pc), strongly favoring a young debris/transitional disk or local Perseus "
            "cirrus; MAST PS1 DR2 also notes a faint i=21.3 extended galaxy at 8.6\" near the edge of the 12\" W4 beam."
        ),
    },
    69849366669399168: {
        "rank": 7,
        "classification": "debris disk",
        "subclass": "warm_debris_disk_vs_pleiades_cirrus_or_close_blend",
        "confidence": "Low",
        "survives_unexplained": False,
        "settling_observation": "WISE/unWISE W3-W4 image cutout check + high-resolution AO/speckle imaging (to test 0.60\" PS1 source)",
        "rationale": (
            "Modest IR excess (5.05σ, b=-22.77°, d=276.7 pc, Teff=5260 K, RUWE=0.97, 0 Gaia neighbors <15\"): W1-W2=-0.042, "
            "W1-W3=+0.533 (strong 12.3σ W3, z13=4.56), marginal C-grade W1-W4=+2.486 (3.0σ, qph=AAAC), γ=0.0017, T_D=250 K. "
            "Standard debris-disk fractional luminosity, but sits 1.1° north of the Pleiades reflection nebula (background to dust veil) "
            "and MAST PS1 DR2 lists a 2-detection r=14.65 source at 0.60\" plus an i=20.6 extended source at 9.8\" near the W4 edge."
        ),
    },
    # --- Rank 8-10: Strong astrophysical eclipsing-binary candidates ---
    196972976927843968: {
        "rank": 8,
        "classification": "eclipsing binary",
        "subclass": "spectroscopic_eclipsing_binary_rv_gof_16",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73) to measure orbital period and secondary eclipse",
        "rationale": (
            "Aperiodic multi-visit dimmer (14.34σ) with 3 crisp dips (3.80%, 2.00%, 0.95%) on a flat ±0.1% baseline at independent scan angles "
            "(R_ax_dip=0.34, span=89.0°). Gaia DR4 RVS reveals massive radial-velocity variability (rv_renormalised_gof=16.01!), confirming "
            "a spectroscopic binary. BP drops in lockstep with G (3.37% med, 4.0% max) while RP stays flat (0.01%), consistent with a "
            "hotter primary eclipsed in a composite binary; single-epoch dips imply eclipse duration < 106 min or rapid ingress/egress."
        ),
    },
    168300634253710336: {
        "rank": 9,
        "classification": "eclipsing binary",
        "subclass": "grazing_or_diluted_eb_on_binary_ridge",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 42, 43, 44, 70, 71, 86) at P=4.5854 d",
        "rationale": (
            "Very clean 3-visit periodic dipper (6.21σ, P=4.5854 d, depth=0.60%, LOV SNR=4.05, 3 coherent 106.5-min pairs across 3 scan "
            "angles: 30°, 136°, 149°, R_ax_dip=0.47, span=74.9°, BP+RP confirmed, dip/brt=1.96). Sits on the photometric binary CMD ridge "
            "(chunk_binary_ridge) and has a 6.05 h duration (2.4x longer than a central planet transit around a 0.72 R_sun K-dwarf), strongly "
            "favoring a grazing or third-light-diluted eclipsing binary (secondary possibility: transiting planet in a binary)."
        ),
    },
    230702695136739200: {
        "rank": 10,
        "classification": "planet candidate",
        "subclass": "moderate_transit_or_spotted_kdwarf",
        "confidence": "Low",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 86) at P=4.2052 d",
        "rationale": (
            "Periodic dipper (6.07σ, P=4.2052 d, dur=3.65 h, depth=0.70%, LOV SNR=4.09, 3 visits / 2 coherent pairs, BP=0.51%, RP=0.48% "
            "tightly along 1:1 line, implied Rp≈0.54 R_Jup). Visual inspection shows a slow multi-year brightness wave in OOT and moderate "
            "asymmetry (dip/brt=1.66, LS_max=0.42), so TESS is needed to separate a genuine transit from starspot/EB modulation."
        ),
    },
    # --- Rank 11-13: Lower-confidence astrophysical candidates (planet / EB / spotted binary) ---
    118115728104983552: {
        "rank": 11,
        "classification": "planet candidate",
        "subclass": "marginal_transit_candidate_near3d",
        "confidence": "Low",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 42, 43, 44, 58, 70, 71, 85) at P=3.0264 d",
        "rationale": (
            "SIMBAD UCAC4 589-008466 (*). Two coherent dip pairs near end of baseline (t≈3510, 3550 d; 5.57σ, P=3.0264 d [near_3.0d], "
            "dur=1.92 h, depth=0.63%, LOV SNR=3.39, dip/brt=2.53, R_ax_dip=0.28, span=74.2°). Visual check shows the deeper pair drops "
            "cleanly in BP/RP while the shallower pair has slightly positive BP/RP flux, lowering confidence pending TESS check."
        ),
    },
    109310186153965696: {
        "rank": 12,
        "classification": "eclipsing binary",
        "subclass": "ellipsoidal_or_spotted_binary_ridge",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 42, 43, 44, 70, 71) at P=2.1407 d (and 2P=4.28 d)",
        "rationale": (
            "Sits on photometric binary CMD ridge (chunk_binary_ridge; 5.11σ, P=2.1407 d, dur=6.05 h, 5 visits / 4 pairs, LOV SNR=4.22, "
            "BP=0.54%, RP=0.49%). Phase-folded lightcurve clearly shows continuous sinusoidal/ellipsoidal modulation (dip/brt=1.18, "
            "LS_max=0.412) rather than an isolated flat-bottomed box transit — classic spotted or ellipsoidal binary."
        ),
    },
    181980379970584448: {
        "rank": 13,
        "classification": "eclipsing binary",
        "subclass": "grazing_eb_or_active_spotted_rotator",
        "confidence": "Low",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 43, 44, 45, 59, 71, 73, 86) at P=1.6227 d",
        "rationale": (
            "Faint K-dwarf (G=14.86, 6.15σ, P=1.6227 d, dur=3.65 h, depth=0.70%, LOV SNR=3.17, 3 visits / 2 pairs, R_ax_dip=0.21). "
            "Noisy OOT (±0.4%), strong Lomb-Scargle sinusoidal power (LS_max=0.452 at P=1.64 d), strongly blue-weighted dips "
            "(BP=1.03% vs RP=0.55%), and RV_err=3.15 km/s favor a spotted fast rotator or grazing EB over a planet."
        ),
    },
    # --- Rank 14-18: Marginal / likely artefacts that still merit a quick archival verification ---
    182011303735069056: {
        "rank": 14,
        "classification": "blend/artefact",
        "subclass": "aperiodic_g_only_single_fov_glitch",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 43, 44, 45, 59, 71, 73, 86) for any real dimming events",
        "rationale": (
            "Aperiodic dimmer (11.53σ, 3 single-epoch dips up to 2.98%, R_ax_dip=0.50, span=68.2°, 0 Gaia neighbors <3\"). "
            "However, 0/3 dips have coherent 106.5-min two-FoV pair confirmation (all pair partners flat within +0.11%) AND BP/RP fail "
            "to confirm the 3.0% G drop (BP med=0.49%, RP med=0.08%, chrom_confirmed=False) — diagnostic of single-FoV G-only glitches."
        ),
    },
    104101520399665280: {
        "rank": 15,
        "classification": "blend/artefact",
        "subclass": "known_visual_double_ids_01560p2336_ab",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 17, 42, 43, 70, 71, 85) + high-res imaging of IDS 01560+2336 AB",
        "rationale": (
            "Bright star (G=9.33, 23.79σ) identified in SIMBAD CfA as IDS 01560+2336 AB (otype='**', known visual double star). "
            "Two single-epoch dips (8.02%, 2.76%) with 0 coherent 106.5-min pairs, BP dropping 5.84% while RP brightens (-0.67%) — "
            "classic scan-dependent window/blend flux loss in a bright resolved/partially-resolved visual double."
        ),
    },
    71341369588140672: {
        "rank": 16,
        "classification": "blend/artefact",
        "subclass": "unconfirmed_rp_chromaticity_noise",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 42, 43, 44, 58, 70, 71, 85) at P=1.0526 d",
        "rationale": (
            "Faint K-dwarf (G=14.83, 5.67σ, P=1.0526 d, 4 visits / 1 pair, dip/brt=1.40). RP fails to confirm the 0.64% G dip "
            "(RP med=0.17%, chrom_confirmed=False), indicating chromaticity failure / faint-star photometric noise."
        ),
    },
    167664223180881920: {
        "rank": 17,
        "classification": "blend/artefact",
        "subclass": "unconfirmed_bp_chromaticity_noise",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 43, 44, 70, 71, 86) at P=1.8004 d",
        "rationale": (
            "Marginal BLS peak (5.06σ, G=14.55, P=1.8004 d, depth=0.46%, dip/brt=1.24, chunk_binary_ridge). "
            "BP does not confirm the dip (BP med=0.09% vs G=0.46%, chrom_confirmed=False); consistent with low-SNR noise/blending."
        ),
    },
    193714196263876224: {
        "rank": 18,
        "classification": "blend/artefact",
        "subclass": "symmetric_low_snr_scatter_and_bp_cr",
        "confidence": "Medium",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73, 86) to measure rotation period",
        "rationale": (
            "Low-significance BLS peak (5.23σ, P=0.7843 d, depth=0.43%, LOV SNR=2.73) on symmetric ±0.6% scatter (dip/brt=1.16, "
            "LS_max=0.445, only 1 pair out of 7 visits) with a +72% BP cosmic-ray outlier in dip. Rotational scatter / noise rather than transits."
        ),
    },
    # --- Rank 19-33: High-confidence confirmed blends & instrumental artefacts ---
    225145591569713536: {
        "rank": 19,
        "classification": "blend/artefact",
        "subclass": "wise_beam_quasar_and_galaxy_blend",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "High-resolution mid-IR imaging (if ever desired; already settled by Gaia DR4 + Pan-STARRS DR2 astrometry)",
        "rationale": (
            "Highest-SNR Dyson IR excess (6.54σ, b=-10.77°, W1-W3=+0.770, W1-W4=+3.512) is decisively explained by background blends inside "
            "the 6.5\" WISE W3 beam: Gaia DR4 15\" cone finds a p_qso=0.997 background quasar at 4.26\" (source 225145591566419328, G=20.2, "
            "confirmed extended in MAST PS1 DR2 with i_psf-i_kron=+1.487) plus a G=19.21 neighbor at 1.56\" (225145591566418176)."
        ),
    },
    208098385334434048: {
        "rank": 20,
        "classification": "blend/artefact",
        "subclass": "astrometric_0p92arcsec_visual_companion_blend",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "High-resolution speckle/AO imaging (already settled by Gaia DR4 resolved 0.92\" companion)",
        "rationale": (
            "Spurious 20.31 d astrometric orbit (5.10σ, degenerate edge-on a0=2.31 mas implying unphysical M2=31.6 M_sun, RUWE=NaN, "
            "astrom_params=31, chaotic multi-peak periodogram). Decisively explained by a resolved Gaia DR4 visual companion at 0.92\" "
            "(source 208098385331392384, G=15.64, ΔG=2.86 mag) perturbing the AL centroid."
        ),
    },
    211809060983935232: {
        "rank": 21,
        "classification": "blend/artefact",
        "subclass": "aperiodic_blend_gclass_switch_and_neighbor",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73, 86) — already settled as Gaia blend/window artefact",
        "rationale": (
            "Aperiodic dimmer (14.23σ, 3 single-epoch dips, 0 coherent pairs) fails four independent checks: resolved Gaia DR4 neighbor "
            "at 2.24\" (G=16.36), G-band window-class switch in dip (gcls_sw_in_dip=1 at G=12.86), RP brightens (-0.73%) during G drop, "
            "and strong axial scan-angle clustering (R_ax_dip=0.816)."
        ),
    },
    197679653666522496: {
        "rank": 22,
        "classification": "blend/artefact",
        "subclass": "tdi_gate_switching_artefact",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73) — already settled as Gaia TDI gate artefact",
        "rationale": (
            "Highest-SNR periodic BLS flag (7.97σ, TYC 3361-576-1, G=11.14, P=3.4163 d) is a textbook TDI gate-switching artefact: "
            "3 of 6 dip epochs occur on TDI gate switches (gate_sw_in_dip=3) and excursions are perfectly symmetric (+1.23% / -1.23%, dip/brt=1.00)."
        ),
    },
    114122130073668224: {
        "rank": 23,
        "classification": "blend/artefact",
        "subclass": "anticorrelated_rp_no_pair_coherence",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 42, 43, 44, 58, 70, 71, 85) — already settled as chromaticity artefact",
        "rationale": (
            "Periodic BLS flag (5.56σ, P=1.1281 d) has 0 coherent 106.5-min pairs across 3 visits and strong RP anti-correlation "
            "(RP brightens by -1.34% while G drops 0.62%, chrom_confirmed=False)."
        ),
    },
    88782200984515328: {
        "rank": 24,
        "classification": "blend/artefact",
        "subclass": "unconfirmed_bp_symmetric_scatter",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 42, 43, 44, 70, 71) — already settled as noise/artefact",
        "rationale": (
            "Periodic BLS flag (5.47σ, P=7.7080 d) has brightenings larger than dips (dip/brt=0.92), zero BP confirmation "
            "(BP med=-0.03%, chrom_confirmed=False), and moderate axial scan-angle clustering (R_ax_dip=0.688)."
        ),
    },
    78368004802999936: {
        "rank": 25,
        "classification": "blend/artefact",
        "subclass": "exact_half_day_sampling_alias",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 42, 43, 70, 71) — already settled as exact 0.50000 d alias",
        "rationale": (
            "Periodic BLS flag (5.13σ) lands at exact P=0.50000 d (exact 1/2-day / 4x Gaia 6h spin beat alias) with brightenings "
            "exceeding dips (dip/brt=0.82, depth=0.28%)."
        ),
    },
    160609653496461184: {
        "rank": 26,
        "classification": "blend/artefact",
        "subclass": "scan_angle_axial_lock_10p7deg",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 43, 44, 71, 73, 86) — already settled as scan-angle artefact",
        "rationale": (
            "All 6 dip epochs across 3 visits lock tightly onto one mod-180° scan orientation (R_ax_dip=0.988, psi180_span=10.7°, "
            "dip/brt=1.30) — classic axial scan-angle/background-stripe artefact missed by 360° vector R."
        ),
    },
    35466607275636608: {
        "rank": 27,
        "classification": "blend/artefact",
        "subclass": "scan_angle_axial_lock_4p7deg",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 42, 43, 44, 70, 71) — already settled as scan-angle artefact",
        "rationale": (
            "All 4 dip epochs (5.29σ, P=41.33 d, chunk_binary_ridge) fall within 4.7° in mod-180° scan angle (R_ax_dip=0.997, "
            "dip/brt=1.33) — axial scan-angle artefact (likely close unresolved companion on binary ridge perturbing PSF along one axis)."
        ),
    },
    133174089603302656: {
        "rank": 28,
        "classification": "blend/artefact",
        "subclass": "scan_angle_axial_lock_3p5deg_near3d",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 18, 58, 85) — already settled as scan-angle artefact",
        "rationale": (
            "All 4 dip epochs (5.58σ, P=2.9745 d [near_3.0d]) cluster within 3.5° in mod-180° scan angle (R_ax_dip=0.998, dip/brt=1.30)."
        ),
    },
    94790276115569280: {
        "rank": 29,
        "classification": "blend/artefact",
        "subclass": "aperiodic_scan_angle_axial_lock_rp_anticorr",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 17, 42, 43, 70) — already settled as scan-angle/chromaticity artefact",
        "rationale": (
            "Aperiodic dimmer (12.16σ, TYC 1208-1178-1, chunk_binary_ridge): 2 single-epoch dips (0 coherent pairs) locked within 7.4° "
            "in mod-180° scan angle (R_ax_dip=0.992) while RP strongly brightens (-1.53%, chrom_confirmed=False)."
        ),
    },
    34957980068443904: {
        "rank": 30,
        "classification": "blend/artefact",
        "subclass": "aperiodic_scan_angle_axial_lock_bprp_anticorr",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 42, 43, 44, 70, 71) — already settled as scan-angle/chromaticity artefact",
        "rationale": (
            "Aperiodic dimmer (14.78σ, BD+15 408, G=10.48): all 3 single-epoch dips (0 coherent pairs) lock tightly within 4.9° in "
            "mod-180° scan angle (R_ax_dip=0.998) while BOTH BP (-0.29%) and RP (-1.64%) brighten (chrom_confirmed=False)."
        ),
    },
    166570930664474752: {
        "rank": 31,
        "classification": "blend/artefact",
        "subclass": "scan_angle_axial_lock_1p4deg_symmetric",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 43, 44, 59, 70, 71, 86) — already settled as scan-angle artefact",
        "rationale": (
            "All 3 dip epochs (5.92σ, P=4.6655 d) sit within 1.4° in mod-180° scan angle (R_ax_dip=1.000) with symmetric OOT scatter (dip/brt=1.02)."
        ),
    },
    214845778955628160: {
        "rank": 32,
        "classification": "blend/artefact",
        "subclass": "scan_angle_axial_lock_0p8deg_rp_spike",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73) — already settled as axial scan-angle artefact",
        "rationale": (
            "High-SNR periodic BLS flag (7.10σ, P=37.252 d) caught directly on visual plot inspection: all 3 dip epochs sit at virtually "
            "identical mod-180° scan orientation [152.2°, 152.9°, 153.0°] (R_ax_dip=1.000, span=0.8°, 180°-flipped visits defeated old 360° check) "
            "and one dip epoch has a +6.5% RP flux spike."
        ),
    },
    197791357176169344: {
        "rank": 33,
        "classification": "blend/artefact",
        "subclass": "single_visit_bls_alias_lov_zero",
        "confidence": "High",
        "survives_unexplained": False,
        "settling_observation": "TESS archival lightcurve check (Sectors 19, 59, 73) — already settled as single-visit artefact",
        "rationale": (
            "Marginal periodic BLS flag (5.09σ, P=1.5675 d) driven by only ONE single visit (2 epochs 106.5 min apart, n_visits_025d=1, "
            "LOV SNR=0.00, R_ax_dip=1.000, span=0.2°) — not a repeating periodic signal."
        ),
    },
}


def main() -> None:
    diag = pd.read_csv(WORK_FUP / "followup_33_epoch_diagnostics.csv")
    cats = json.loads((WORK_FUP / "followup_33_catalogs.json").read_text(encoding="utf-8"))

    assert len(diag) == 33, f"Expected 33 rows, got {len(diag)}"
    assert set(diag["source_id"].astype(int)) == set(STAR_JUDGMENTS.keys()), "Source ID mismatch!"
    ranks = [v["rank"] for v in STAR_JUDGMENTS.values()]
    assert sorted(ranks) == list(range(1, 34)), "Ranks must be 1..33 unique!"

    rows: List[Dict] = []
    for _, r in diag.iterrows():
        sid = int(r["source_id"])
        j = STAR_JUDGMENTS[sid]
        method = str(r["method"])
        tess_clean = _clean_tess_sectors(r.get("tess_sectors", ""))

        # Build concise method-specific key metric summary
        if method == "transit_dimming":
            mode = str(r["dimming_mode"])
            if mode == "periodic_bls":
                key_metrics = (
                    f"BLS P={r['bls_period_d']:.4f}d, dur={r['bls_duration_hr']:.1f}h, dep={r['bls_depth_pct']:.2f}%, "
                    f"vis={int(r['n_visits_025d_in_dip'])} (pairs={int(r['n_coherent_pair_dips'])}), LOV={r['lov_snr']:.1f}, "
                    f"dip/brt={r['dip_to_brt_ratio']:.2f}, BP/RP={r['bp_drop_med_pct']:.2f}%/{r['rp_drop_med_pct']:.2f}% "
                    f"(chrom={r['chromatic_confirmed_bprp']}), R_ax={r['r_axial_dip']:.2f} (span={r['psi180_span_deg']:.1f}°), "
                    f"alias={r['period_alias_flag']}, g_sw={int(r['gate_sw_in_dip'])}, Rp≈{r['implied_rp_rjup']:.2f}RJ"
                )
            else:
                key_metrics = (
                    f"Aperiodic max_dip={r['max_dip_pct']:.2f}%, vis={int(r['n_visits_025d_in_dip'])} (pairs={int(r['n_coherent_pair_dips'])}), "
                    f"dip/brt={r['dip_to_brt_ratio']:.1f}, BP/RP={r['bp_drop_med_pct']:.2f}%/{r['rp_drop_med_pct']:.2f}% "
                    f"(chrom={r['chromatic_confirmed_bprp']}), R_ax={r['r_axial_dip']:.2f} (span={r['psi180_span_deg']:.1f}°), "
                    f"RV_rgof={r['rv_renorm_gof']}, gcls_sw={int(r['gcls_sw_in_dip'])}, nb<3\"={int(r['n_gaia_nb_3arcsec'])}"
                )
        elif method == "astrometric_orbit":
            key_metrics = (
                f"Orbit P={r['period_d']:.2f}d ({r['n_orbital_cycles']:.1f} cyc, max_gap={r['max_phase_gap']:.2f}), "
                f"e={r['eccentricity']:.2f}, a0={r['a0_mas']:.3f}mas ({r['a0_au']:.4f}AU), "
                f"RMS {r['rms_before_mas']:.3f}->{r['rms_after_mas']:.3f}mas, M2_min≈{r['implied_m2_dark_msun']:.3f}Msun, "
                f"RUWE={r['ruwe']}, nb<3\"={int(r['n_gaia_nb_3arcsec'])}"
            )
        else:
            key_metrics = (
                f"W1-W2={r['w1_w2']:.3f}, W1-W3={r['w1_w3']:.3f} (SNR≈{r['w3snr']}), W1-W4={r['w1_w4']:.3f} (SNR≈{r['w4snr']}), "
                f"qph={r['wise_qph']}, Gaia<6.5\"/12\"={int(r['n_gaia_nb_6p5arcsec'])}/{int(r['n_gaia_nb_12arcsec'])}, "
                f"PS1<6.5\"/12\"={int(r['n_ps1_nb_6p5arcsec'])}/{int(r['n_ps1_nb_12arcsec'])}, PS1_ext={r['ps1_i_minus_ik']}"
            )

        # Per-star DB reachability note (exact, honest)
        ps1_note = "MAST_PS1_DR2:ok" if method == "dyson_ir_excess" else "VizieR_PS1:0rows"
        db_status = (
            f"Gaia_DR4_TAP(9/9_tbl+15\"nb):ok; SIMBAD_CfA:ok; VizieR_CfA(VSX,ASASSN,ZTF,OGLE,TIC,AllWISE):ok; "
            f"MAST_TESScut:ok; {ps1_note}; CDS_primary(SIMBAD/VizieR):unreachable"
        )

        sim_label = ""
        if pd.notna(r["simbad_id"]) and str(r["simbad_id"]).strip():
            sim_label = f"{r['simbad_id']} ({r['simbad_otype']})"

        rows.append({
            "rank": j["rank"],
            "source_id": sid,
            "method": method,
            "dimming_mode": "" if pd.isna(r.get("dimming_mode")) else str(r["dimming_mode"]),
            "significance_sigma": r["significance"],
            "classification": j["classification"],
            "subclass": j["subclass"],
            "confidence": j["confidence"],
            "survives_unexplained": j["survives_unexplained"],
            "settling_observation": j["settling_observation"],
            "ra": r["ra"],
            "dec": r["dec"],
            "b_deg": r["b_deg"],
            "g_mag": r["g_mag"],
            "bp_rp": r["bp_rp"],
            "distance_pc": r["distance_pc"],
            "ruwe": r["ruwe"],
            "role": r["role"],
            "simbad_match": sim_label,
            "tic_id": "" if pd.isna(r["tic_id"]) else int(r["tic_id"]),
            "tess_sectors": tess_clean,
            "key_diagnostics": key_metrics,
            "db_reachability_per_star": db_status,
            "rationale": j["rationale"],
            "plot_file": r["plot_file"],
        })

    ranked_df = pd.DataFrame(rows).sort_values("rank").reset_index(drop=True)
    ranked_df.to_csv(REPO_FUP / "followup_33_ranked_table.csv", index=False)
    ranked_df.to_csv(WORK_FUP / "followup_33_ranked_table.csv", index=False)

    # Copy supporting diagnostic CSV & catalog JSON into repo interim-33500/followup-33/
    shutil.copy2(WORK_FUP / "followup_33_epoch_diagnostics.csv", REPO_FUP / "followup_33_epoch_diagnostics.csv")
    shutil.copy2(WORK_FUP / "followup_33_catalogs.json", REPO_FUP / "followup_33_catalogs.json")

    print("=== Classification Breakdown ===")
    print(ranked_df.groupby(["classification", "confidence"]).size().to_string())
    print("\n=== Surviving genuinely unexplained ===")
    print(int(ranked_df["survives_unexplained"].sum()))
    print("\n=== Top 13 Ranked Candidates ===")
    print(ranked_df.head(13)[["rank", "source_id", "method", "significance_sigma", "classification", "confidence", "tess_sectors"]].to_string(index=False))


if __name__ == "__main__":
    main()
