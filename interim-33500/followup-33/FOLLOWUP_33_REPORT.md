# Deep Individual Follow-Up of the 33 Clean Unexplained Candidates (Interim 33,500-Star Run)

> **Scope & Epistemic Note:** This report documents the individual epoch-level, multi-band, astrometric, mid-IR, and archival-catalog follow-up of all **33 stars** classified as `genuinely_unexplained_clean` in the 33,500-star interim analysis (`interim-33500/unexplained_forensic_241.csv`): **28 `transit_dimming`** (6 aperiodic + 22 periodic BLS at 5.0–8.0σ), **2 `astrometric_orbit`**, and **3 `dyson_ir_excess`** (`|b| > 10°`, 5.05–6.54σ). **No technosignature claim is made.**

---

## 1. Executive Summary

After visual inspection of all 33 multi-panel diagnostic plots (`plots/transit_*.png`, `plots/orbit_*.png`, `plots/dyson_*.png`), live retries of Gaia DR4 TAP, SIMBAD, VizieR, MAST Pan-STARRS DR2, and MAST TESScut, plus new **mod-180° axial scan-angle**, **BP/RP chromaticity**, **106.5-min two-FoV pair coherence**, **Gaia 15" neighbor**, and **Pan-STARRS DR2 optical blend** checks:

- **Zero (0 / 33) stars survive as genuinely unexplained.**
- **20 / 33 (60.6%)** resolve decisively or plausibly as **blends or instrumental artefacts** (`blend/artefact`: 16 High confidence, 4 Medium confidence), including:
  - The highest-SNR Dyson IR-excess star (`225145591569713536`, 6.54σ), explained by a Gaia DR4 `p_qso = 0.997` background quasar at `4.26"` (extended in PS1 DR2, `i_psf - i_kron = +1.49`) plus a `G = 19.21` neighbor at `1.56"` inside the 6.5" WISE W3 beam.
  - The spurious 20.3-day astrometric orbit (`208098385334434048`, 5.10σ, `M2 = 31.6 M_sun`, `RUWE = NaN`), explained by a resolved `0.92"` Gaia DR4 visual companion (`208098385331392384`, `G = 15.64`).
  - **8 periodic/aperiodic dimmers** caught by our newly introduced **mod-180° axial scan-angle concentration metric (`R_ax_dip ≥ 0.988`, `psi180_span ≤ 10.7°`)** — 180°-flipped visits previously defeated the 360° circular resultant check.
  - **1 known bright visual double star** (`104101520399665280` = SIMBAD `IDS 01560+2336 AB`, `**`, 23.79σ), **1 TDI gate-switching artefact** (`197679653666522496`, 7.97σ, 3 gate switches in dip), **1 exact 0.50000 d alias** (`78368004802999936`), **1 single-visit BLS flag** (`197791357176169344`, `LOV SNR = 0.0`), and **7 unconfirmed BP/RP chromaticity / G-only glitch / symmetric scatter artefacts**.
- **13 / 33 (39.4%)** remain **legitimate, uncatalogued astrophysical candidates** fitting standard stellar/planetary classes — every one settleable by a single archival TESS lightcurve check, radial-velocity series, or mid-IR/AO cutout check:
  - **`planet candidate` (6 stars; 4 Medium, 2 Low):** Led by 4 clean, achromatic, coherent-pair K-dwarf periodic transit candidates (`57827306532537472`, `206354108918011776`, `116035452104873472`, `70416302354371712`) with implied `R_p ≈ 0.62–0.70 R_Jup` (Saturn-to-sub-Jupiter class), `RUWE = 0.98–0.99`, wide scan-angle spread (`73.5°–93.6°`), and `4–8` existing TESS archival sectors each.
  - **`astrometric binary (non-eclipsing)` (1 star; High):** `197945941638985728` (6.31σ) — textbook uncatalogued `P = 128.91 d`, `e = 0.342`, `a0 = 0.324 mas = 0.0861 AU` orbit over 13.11 cycles (`max_phase_gap = 0.112`, `RUWE = 1.365`, `AEN = 0.139 mas`, `M2_dark ≈ 0.155 M_sun` M-dwarf/WD companion).
  - **`eclipsing binary` (4 stars; 1 High, 2 Medium, 1 Low):** Led by `196972976927843968` (14.34σ aperiodic dips up to 3.8% + Gaia DR4 `rv_renormalised_gof = 16.01` spectroscopic binary) and two clean periodic binaries on the photometric binary CMD ridge (`168300634253710336`, `109310186153965696`).
  - **`debris disk` (2 stars; 1 Medium, 1 Low):** `121219305832626304` (5.45σ, clean in Gaia & PS1 within 6.5", sitting directly inside the ~1–3 Myr Perseus Molecular Cloud at `d = 288 pc`, `γ = 0.0052`, `T_D = 230 K`, with a faint `i = 21.3` extended PS1 galaxy at `8.6"` near the W4 edge) and `69849366669399168` (5.05σ, `12.3σ` W3, marginal `3.0σ` C-grade W4, `1.1°` north of Pleiades dust veil with a 2-detection PS1 source at `0.60"`).

| Final Classification | High Conf. | Medium Conf. | Low Conf. | Total | Survives as `still unexplained` |
|---|---:|---:|---:|---:|---:|
| `planet candidate` | 0 | 4 | 2 | **6** | 0 |
| `astrometric binary (non-eclipsing)` | 1 | 0 | 0 | **1** | 0 |
| `eclipsing binary` | 1 | 2 | 1 | **4** | 0 |
| `debris disk` | 0 | 1 | 1 | **2** | 0 |
| `blend/artefact` | 16 | 4 | 0 | **20** | 0 |
| `still unexplained` | 0 | 0 | 0 | **0** | **0** |
| **Total** | **18** | **11** | **4** | **33** | **0** |

---

## 2. Database Retry Results (Exact Verified Reachability)

Every database requested for retry was queried live (full raw results saved in `followup_33_catalogs.json`). Where primary CDS Strasbourg endpoints remained unreachable from this environment, official CfA Harvard mirrors and MAST APIs answered with HTTP 200 for 33/33 stars:

| Service / Catalog | Endpoint Used | Status | Coverage | Matches on the 33 Stars |
|---|---|---|---|---|
| **Gaia DR4 `gaia_source` (extra RV/astrom/DSC)** | `gea.esac.esa.int/tap-server/tap/sync` | **Answered (HTTP 200)** | 33 / 33 | 33 rows (caught `RV_rgof = 16.01` on `196972976927843968`, `AEN = 0.139 mas` on `197945941638985728`) |
| **Gaia DR4 `vari_planetary_transit`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `vari_eclipsing_binary`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `vari_classifier_result`** | ESA TAP (retried after initial 503) | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `vari_rotation_modulation`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `vari_microlensing`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `vari_yso`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `nss_two_body_orbit`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `nss_non_linear_spectro`** | ESA TAP (retried after initial 503) | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 `nss_vim_fl`** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | **0 hits** |
| **Gaia DR4 15" neighbor cone** | ESA TAP | **Answered (HTTP 200)** | 33 / 33 | Caught `4.26"` QSO + `1.56"` star (`225145591569713536`), `0.92"` companion (`208098385334434048`), `2.24"` neighbor (`211809060983935232`) |
| **SIMBAD (CDS primary)** | `simbad.cds.unistra.fr` | **Unreachable (HTTP 404)** | 0 / 33 | Fell back to CfA mirror |
| **SIMBAD (CfA Harvard mirror)** | `simbad.harvard.edu/simbad/sim-tap/sync` | **Answered (HTTP 200)** | 33 / 33 | **6 matches:** `IDS 01560+2336 AB (**)` on `104101520399665280`, plus 5 ordinary stars (`BD+15 408`, `TYC 1208-1178-1`, `TYC 3361-576-1`, `UCAC4 589-008466`, `Gaia DR3 197945941638985728`) |
| **VizieR TAP (CDS primary)** | `tapvizier.cds.unistra.fr` | **Unreachable (timeout)** | 0 / 33 | Fell back to VizieR CfA `asu-tsv` |
| **VizieR VSX (`B/vsx/vsx`)** | `vizier.cfa.harvard.edu/viz-bin/asu-tsv` | **Answered (HTTP 200)** | 33 / 33 | **0 matches** |
| **VizieR ASAS-SN (`II/366/catv2021`)** | VizieR CfA | **Answered (HTTP 200)** | 33 / 33 | **0 matches** |
| **VizieR ZTF Var (`J/ApJS/249/18/table2`)** | VizieR CfA | **Answered (HTTP 200)** | 33 / 33 | **0 matches** |
| **VizieR OGLE (`J/AcA/66/405/ecl`)** | VizieR CfA | **Answered (HTTP 200)** | 33 / 33 | **0 matches** (all 33 stars are Northern sky `Dec ∈ [+16°, +51°]`, outside OGLE's southern bulge/Magellanic footprint) |
| **VizieR TIC 8.2 (`IV/39/tic82`)** | VizieR CfA | **Answered (HTTP 200)** | 33 / 33 | **33 / 33 matched** (stellar radii, masses, TIC IDs, contamination ratios) |
| **VizieR AllWISE (`II/328/allwise`)** | VizieR CfA | **Answered (HTTP 200)** | 33 / 33 | **32 / 33 matched** (all 3 Dyson stars matched with full `W1–W4`, `qph`, `ccf`, `ex`, `var`, 2MASS `JHK`) |
| **Pan-STARRS DR1 (VizieR `II/349/ps1`)** | VizieR CfA | **0 rows returned** | 33 / 33 | Replaced with direct MAST Pan-STARRS DR2 API for Dyson stars |
| **Pan-STARRS DR2 (MAST API)** | `catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv` | **Answered (HTTP 200)** | 3 / 3 Dyson | Full 15" optical catalogs + `iMeanPSFMag - iMeanKronMag` extendedness for all 3 Dyson stars |
| **MAST TESScut sector availability** | `mast.stsci.edu/tesscut/api/v0.1/sector` | **Answered (HTTP 200)** | 33 / 33 | **33 / 33 observed by TESS** (2–8 standard sectors each) |

---

## 3. Method-by-Method Findings

### 3.1 Transit / Dimming (28 Stars: 6 Aperiodic + 22 Periodic BLS)

#### A. Why 18 of 28 Dimmers Were Eliminated as `blend/artefact`
Visual inspection of all 28 lightcurve/phase/scan-angle/chromaticity figures uncovered four clear artefact populations that slipped past the interim filters:

1. **Mod-180° Axial Scan-Angle Lock (8 stars):** In Gaia, a scan at angle `ψ` and a reverse scan at `ψ + 180°` share the exact same across-scan/along-scan CCD orientation (`ψ mod 180°`). Our earlier 360° circular resultant `R(ψ)` cancelled opposite scans, letting stars whose dips fall strictly within `0.2°–10.7°` of a single CCD orientation pass (`R_ax_dip = R(2ψ) ≥ 0.988`). Specifically:
   - Periodic (6): `214845778955628160` (`7.10σ`, all 3 dips at `152.2°, 152.9°, 153.0°`, `span = 0.8°`), `166570930664474752` (`span = 1.4°`), `133174089603302656` (`span = 3.5°`, also `near_3.0d`), `35466607275636608` (`span = 4.7°`), `160609653496461184` (`span = 10.7°`), and `197791357176169344` (`span = 0.2°`, single visit only, `LOV SNR = 0.0`).
   - Aperiodic (2): `34957980068443904` (`BD+15 408`, `span = 4.9°`, BP & RP brighten) and `94790276115569280` (`TYC 1208-1178-1`, `span = 7.4°`, RP brightens `-1.53%`).
2. **Known Visual Doubles / Resolved Neighbors / Gate & Window Switches (3 stars):**
   - `104101520399665280` (`23.79σ`, `G = 9.33`): SIMBAD = **`IDS 01560+2336 AB`** (`**`), 0 coherent 106.5-min pairs, RP brightens `-0.67%`.
   - `211809060983935232` (`14.23σ`): Gaia DR4 neighbor at `2.24"` (`G = 16.36`), G-band window-class switch in dip (`gcls_sw = 1`), RP brightens `-0.73%`, `R_ax_dip = 0.816`.
   - `197679653666522496` (`7.97σ`, `TYC 3361-576-1`, `G = 11.14`): 3 TDI gate switches in dip (`gate_sw_in_dip = 3`), perfectly symmetric `+1.23% / -1.23%` (`dip/brt = 1.00`).
3. **BP/RP Chromaticity Failures & Single-FoV G-Only Glitches (5 stars):** `182011303735069056` (aperiodic `11.53σ`, 0 coherent 106.5-min pairs, `BP = 0.49%`, `RP = 0.08%` vs `G = 2.98%`), `114122130073668224` (0 pairs, `RP = -1.34%`), `88782200984515328` (`BP = -0.03%`, `dip/brt = 0.92`), `71341369588140672` (`RP = 0.17%`), `167664223180881920` (`BP = 0.09%`).
4. **Exact Sampling Alias & Low-SNR Symmetric Scatter (2 stars):** `78368004802999936` (`P = 0.50000 d` exact half-day beat alias, `dip/brt = 0.82`) and `193714196263876224` (symmetric `±0.6%` scatter, `dip/brt = 1.16`, `LOV SNR = 2.73`, `+72%` BP cosmic ray).

#### B. The 10 Surviving Astrophysical Dimmers (6 `planet candidate`, 4 `eclipsing binary`)
- **Top 4 Clean Planet Candidates (Medium confidence):**
  1. **`57827306532537472`** (`7.35σ`, `P = 8.4049 d`, `dur = 1.92 h`, `depth = 0.82%`, `LOV SNR = 4.95`, 2 coherent 106.5-min pairs at `ψ = 28°` & `134°`, `dip/brt = 2.36`, `BP = 0.58%`, `RP = 0.41%`, `R_p ≈ 0.70 R_Jup`, `TIC 25911027`, TESS Sectors `42, 43, 44, 70, 71`).
  2. **`206354108918011776`** (`6.11σ`, `G = 12.58`, `P = 1.9974 d`, `dur = 3.65 h`, `depth = 0.53%`, `LOV SNR = 4.13`, **7/7 dip epochs across 4 visits / 3 coherent pairs** tightly on the 1:1 BP/RP line across 3 scan angles `span = 93.6°`, `dip/brt = 2.79`, `RV_rgof = -2.52`, `R_p ≈ 0.67 R_Jup`, `TIC 21040224`, TESS Sectors `19, 59, 73, 86`; `near_2.0d` period requires immediate TESS confirmation).
  3. **`116035452104873472`** (`6.59σ`, `P = 11.4782 d`, `dur = 3.65 h`, `depth = 0.68%`, `LOV SNR = 4.39`, 3 visits / 2 coherent pairs at `19°, 118°, 142°`, `BP = 0.84%`, `RP = 0.58%`, `R_p ≈ 0.63 R_Jup`, `TIC 436933277`, TESS Sectors `18, 42, 43, 44, 58, 70, 71, 85`).
  4. **`70416302354371712`** (`5.58σ`, `P = 11.2812 d`, `dur = 1.92 h`, `depth = 0.62%`, `LOV SNR = 2.42`, flattest OOT baseline `±0.2%`, `dip/brt = 3.02`, 2 coherent pairs at `32°` & `135°`, all 4/4 BP & RP points on 1:1 line `BP = 0.97%`, `RP = 0.85%`, `R_p ≈ 0.62 R_Jup`, `TIC 427736762`, TESS Sectors `18, 42, 43, 44, 71`).
- **2 Lower-Confidence Planet Candidates (Low confidence):** `230702695136739200` (`6.07σ`, `P = 4.2052 d`, slow multi-year OOT brightness wave) and `118115728104983552` (`UCAC4 589-008466`, `5.57σ`, `P = 3.0264 d` `near_3.0d`, 2 pairs late in mission, weaker BP/RP on shallower pair).
- **4 Eclipsing Binary Candidates:**
  - `196972976927843968` (**High**, aperiodic `14.34σ`, 3 crisp dips `3.80%, 2.00%, 0.95%`, Gaia DR4 **`rv_renormalised_gof = 16.01`** confirms spectroscopic binary).
  - `168300634253710336` (**Medium**, `6.21σ`, `P = 4.5854 d`, 3 clean coherent pairs at 3 scan angles, sits on `chunk_binary_ridge` with 6.05 h eclipse duration -> grazing/diluted EB).
  - `109310186153965696` (**Medium**, `5.11σ`, `P = 2.1407 d`, `chunk_binary_ridge`, clear sinusoidal/ellipsoidal modulation in phase plot).
  - `181980379970584448` (**Low**, `6.15σ`, `P = 1.6227 d`, `LS_max = 0.452`, strongly blue-weighted `BP = 1.03% > RP = 0.55%`, `RV_err = 3.15 km/s` -> grazing EB or active spotted rotator).

---

### 3.2 Astrometric Orbit Wobble (2 Stars)

1. **`197945941638985728`** (`6.31σ`, SIMBAD `Gaia DR3 197945941638985728`, `PM*`) — **`astrometric binary (non-eclipsing)` (High confidence):**
   - Clean Keplerian orbit at `P = 128.91 d`, `e = 0.342`, photocenter semi-major axis `a0 = 0.324 mas = 0.0861 AU` (`d = 265.7 pc`), sampled over **13.11 full cycles** (`baseline = 1690 d`) with complete sky-ellipse coverage (`max_phase_gap = 0.112`).
   - AL residuals collapse from `0.106 mas` to `0.045 mas` across all scan angles; independently confirmed by `RUWE = 1.365`, `astrometric_excess_noise = 0.139 mas`, `astrometric_gof_al = 11.0`, and `0` Gaia neighbors `< 3"`.
   - For `M1 ≈ 0.70 M_sun`, the minimum dark-companion mass is `M2_min ≈ 0.155 M_sun` — an ordinary uncatalogued M-dwarf (or white-dwarf) companion missed by Gaia DR4 `nss_two_body_orbit`.
   - **Settling observation:** 3–5 epochs of optical radial-velocity spectroscopy over 4 months (`K1 ≈ 7–10 km/s`).
2. **`208098385334434048`** (`5.10σ`, `P = 20.31 d`) — **`blend/artefact` (High confidence):**
   - Degenerate needle-like sky fit (`a0 = 2.31 mas = 0.613 AU`, unphysical `M2 = 31.6 M_sun`, `RUWE = NaN`, `astrometric_params = 31`, forest of periodogram aliases).
   - Gaia DR4 15" neighbor query caught a resolved **`0.92"` visual companion (`208098385331392384`, `G = 15.64`, `ΔG = 2.86 mag`)**, fully explaining the missing RUWE and centroid wobble.

---

### 3.3 Dyson Infrared Excess at `|b| > 10°` (3 Stars)

1. **`225145591569713536`** (`6.54σ`, `J034513.94+410726.2`, `b = -10.77°`, `d = 287.4 pc`) — **`blend/artefact` (High confidence):**
   - Gaia DR4 15" cone directly resolves **two sources inside the 6.5" WISE W3 beam**: a **`p_qso = 0.997` background quasar at `4.26"`** (`225145591566419328`, `G = 20.2`, confirmed extended galaxy morphology in MAST Pan-STARRS DR2 with `i_psf - i_kron = +1.487`) plus a `G = 19.21` neighbor at `1.56"` (`225145591566418176`). Completely explained by mid-IR QSO/galaxy blending.
2. **`121219305832626304`** (`5.45σ`, `J033833.85+311530.5`, `b = -19.31°`, `d = 288.0 pc`, `Teff = 4672 K`, `RUWE = 1.01`) — **`debris disk` (Medium confidence):**
   - **0 Gaia neighbors within 15"**, clean PS1 DR2 point source (`i_psf - i_kron = -0.042`), clean AllWISE flags (`qph = AABB`, `ccf = 0`, `ex = 0`), photospheric `W1 - W2 = -0.064`, rising `W1 - W3 = +0.888` (`5.8σ`), `W1 - W4 = +3.589` (`3.3σ`), `γ = 0.0052`, `T_D = 230 K`.
   - Coordinates `(RA = 54.64°, Dec = +31.26°, d = 288.0 pc)` place it **directly inside the ~1–3 Myr Perseus Molecular Cloud (NGC 1333 / IC 348, `d ≈ 290–300 pc`)**, making a young transitional/debris disk (or local Perseus W3/W4 cloud cirrus) the strongly favored astrophysical explanation. Note also that MAST PS1 DR2 reveals a faint `i = 21.3` extended galaxy (`i_psf - i_kron = +1.31`) at `8.6"` and an `r = 17.9` source at `9.0"` near the edge of the 12" W4 beam (outside the 6.5" W3 beam).
   - **Settling observation:** High-resolution mid-IR imaging (unWISE/ground N-band/JWST) + optical spectrum checking Li I 6708 Å and Hα youth indicators.
3. **`69849366669399168`** (`5.05σ`, `J034630.25+251346.3`, `b = -22.77°`, `d = 276.7 pc`, `Teff = 5260 K`, `RUWE = 0.97`) — **`debris disk` (Low confidence):**
   - **0 Gaia neighbors within 15"**, strong W3 (`W1 - W3 = +0.533`, `12.3σ`, `z13 = 4.56`), marginal C-grade W4 (`W1 - W4 = +2.486`, `3.0σ`, `qph = AAAC`), `γ = 0.0017`, `T_D = 250 K`.
   - Modest excess typical of a warm debris disk, but located `1.1°` north of the Pleiades reflection nebulosity (foreground dust veil at `~136 pc`), and MAST PS1 DR2 lists a 2-detection `r = 14.65` source at `0.60"` (possible close blend or diffraction artefact) plus an `i = 20.6` extended source at `9.8"` near the W4 edge.
   - **Settling observation:** WISE/unWISE W3–W4 cutout inspection + high-resolution AO/speckle imaging.

---

## 4. Complete Ranked Table of All 33 Stars (Rank 1 = Highest Remaining Interest)

Full machine-readable columns (including coordinates, RUWE, TIC IDs, per-star DB reachability, and detailed rationales) are saved in [`followup_33_ranked_table.csv`](followup_33_ranked_table.csv) and [`followup_33_epoch_diagnostics.csv`](followup_33_epoch_diagnostics.csv).

| Rank | Gaia DR4 `source_id` | Method (Mode) | σ | Classification | Conf. | Survives Unexpl.? | Key Diagnostic Summary | One Settling Observation |
|---:|---|---|---:|---|---|---|---|---|
| 1 | `57827306532537472` | `transit_dimming` (BLS) | 7.35 | `planet candidate` | Medium | No | `P=8.4049 d`, `1.9 h`, `0.82%`, 2 coherent pairs (`28°/134°`, `R_ax=0.29`), `LOV=5.0`, `dip/brt=2.36`, `BP/RP` ok, `Rp≈0.70 RJ` | TESS lightcurve check (`TIC 25911027`; Sectors 42, 43, 44, 70, 71) + ground transit photometry |
| 2 | `206354108918011776` | `transit_dimming` (BLS) | 6.11 | `planet candidate` | Medium | No | `G=12.58`, `P=1.9974 d` (`near_2d`), `3.6 h`, `0.53%`, 4 vis / 3 pairs, **7/7** BP/RP ok, `span=93.6°`, `dip/brt=2.79`, `RV_rgof=-2.52`, `Rp≈0.67 RJ` | TESS lightcurve check (`TIC 21040224`; Sectors 19, 59, 73, 86) |
| 3 | `116035452104873472` | `transit_dimming` (BLS) | 6.59 | `planet candidate` | Medium | No | `P=11.4782 d`, `3.6 h`, `0.68%`, 3 vis / 2 pairs (`19°/118°/142°`, `R_ax=0.31`), `LOV=4.4`, `BP/RP` ok, `Rp≈0.63 RJ` | TESS lightcurve check (`TIC 436933277`; Sectors 18, 42–44, 58, 70, 71, 85) |
| 4 | `70416302354371712` | `transit_dimming` (BLS) | 5.58 | `planet candidate` | Medium | No | `P=11.2812 d`, `1.9 h`, `0.62%`, flattest OOT, `dip/brt=3.02`, 2 pairs (`32°/135°`, `R_ax=0.28`), **4/4** BP/RP on 1:1 line, `LOV=2.4`, `Rp≈0.62 RJ` | TESS lightcurve check (`TIC 427736762`; Sectors 18, 42, 43, 44, 71) |
| 5 | `197945941638985728` | `astrometric_orbit` | 6.31 | `astrometric binary (non-eclipsing)` | High | No | `P=128.91 d` (13.1 cyc, `gap=0.11`), `e=0.34`, `a0=0.324 mas` (`0.086 AU`), RMS `0.106→0.045 mas`, `RUWE=1.37`, `M2≈0.16 M☉` | Multi-epoch RV spectroscopy (3–5 epochs over 4 months; `K1≈7–10 km/s`) |
| 6 | `121219305832626304` | `dyson_ir_excess` | 5.45 | `debris disk` | Medium | No | `b=-19.3°`, `d=288 pc` (Perseus Cloud), `W1-W3=0.89` (`5.8σ`), `W1-W4=3.59` (`3.3σ`), `γ=0.0052`, 0 Gaia nb `<15"`, PS1 `i=21.3` ext at `8.6"` | High-res mid-IR imaging (unWISE/N-band) + optical spectrum (Li I / Hα) |
| 7 | `69849366669399168` | `dyson_ir_excess` | 5.05 | `debris disk` | Low | No | `b=-22.8°`, `d=277 pc` (`1.1°` N of Pleiades), `W1-W3=0.53` (`12.3σ`), `W1-W4=2.49` (`3.0σ`, C-grade), 0 Gaia nb `<15"`, 2-det PS1 at `0.60"` | WISE/unWISE cutout check + high-res AO/speckle imaging |
| 8 | `196972976927843968` | `transit_dimming` (aper.) | 14.34 | `eclipsing binary` | High | No | 3 crisp dips (`3.8%, 2.0%, 1.0%`), `span=89.0°`, `BP` drops `3.4%`, **Gaia DR4 `RV_rgof=16.01`** (spectroscopic binary) | TESS lightcurve check (`TIC 440340602`; Sectors 19, 59, 73) |
| 9 | `168300634253710336` | `transit_dimming` (BLS) | 6.21 | `eclipsing binary` | Medium | No | `P=4.5854 d`, `6.05 h` (long for planet), `0.60%`, 3 clean pairs (`span=74.9°`), `LOV=4.1`, `BP/RP` ok, **binary CMD ridge** | TESS lightcurve check (`TIC 26649116`; Sectors 18, 42–44, 70, 71, 86) |
| 10 | `230702695136739200` | `transit_dimming` (BLS) | 6.07 | `planet candidate` | Low | No | `P=4.2052 d`, `3.6 h`, `0.70%`, 3 vis / 2 pairs, `LOV=4.1`, `BP/RP` ok, slow multi-year OOT wave (`dip/brt=1.66`, `LS=0.42`) | TESS lightcurve check (`TIC 409774325`; Sectors 19, 59, 86) |
| 11 | `118115728104983552` | `transit_dimming` (BLS) | 5.57 | `planet candidate` | Low | No | `UCAC4 589-008466`, `P=3.0264 d` (`near_3d`), `1.9 h`, `0.63%`, 2 late pairs (`dip/brt=2.53`, `R_ax=0.28`), weaker BP/RP on 1st pair | TESS lightcurve check (`TIC 405479423`; Sectors 18, 42–44, 58, 70, 71, 85) |
| 12 | `109310186153965696` | `transit_dimming` (BLS) | 5.11 | `eclipsing binary` | Medium | No | `P=2.1407 d`, `6.05 h`, 5 vis / 4 pairs, **binary CMD ridge**, continuous sinusoidal/ellipsoidal modulation (`dip/brt=1.18`) | TESS lightcurve check (`TIC 371425794`; Sectors 42, 43, 44, 70, 71) |
| 13 | `181980379970584448` | `transit_dimming` (BLS) | 6.15 | `eclipsing binary` | Low | No | `G=14.86`, `P=1.6227 d`, noisy OOT, `LS=0.45`, blue-weighted `BP=1.03% > RP=0.55%`, `RV_err=3.15 km/s` (grazing EB / spotted) | TESS lightcurve check (`TIC 2149300`; Sectors 19, 43–45, 59, 71, 73, 86) |
| 14 | `182011303735069056` | `transit_dimming` (aper.) | 11.53 | `blend/artefact` | Medium | No | 3 single-epoch dips (`2.98%`), **0 coherent pairs** (partners flat `+0.11%`), unconfirmed in BP/RP (`0.49% / 0.08%`) | TESS lightcurve check (`TIC 2433051`; Sectors 19, 43–45, 59, 71, 73, 86) |
| 15 | `104101520399665280` | `transit_dimming` (aper.) | 23.79 | `blend/artefact` | High | No | **SIMBAD `IDS 01560+2336 AB` (`**`)**, `G=9.33`, 0 coherent pairs, RP brightens (`-0.67%`) | TESS lightcurve check (`TIC 118183742`; Sectors 17, 42, 43, 70, 71, 85) + AO imaging |
| 16 | `71341369588140672` | `transit_dimming` (BLS) | 5.67 | `blend/artefact` | Medium | No | `G=14.83`, `P=1.0526 d`, RP fails to confirm (`0.17%` vs `G=0.64%`, `chrom=False`) | TESS lightcurve check (Sectors 18, 42–44, 58, 70, 71, 85) |
| 17 | `167664223180881920` | `transit_dimming` (BLS) | 5.06 | `blend/artefact` | Medium | No | `G=14.55`, `P=1.8004 d`, BP fails to confirm (`0.09%` vs `G=0.46%`, `chrom=False`) | TESS lightcurve check (Sectors 43, 44, 70, 71, 86) |
| 18 | `193714196263876224` | `transit_dimming` (BLS) | 5.23 | `blend/artefact` | Medium | No | `P=0.7843 d`, symmetric `±0.6%` scatter (`dip/brt=1.16`, `LOV=2.7`), `+72%` BP cosmic ray | TESS lightcurve check (Sectors 19, 59, 73, 86) |
| 19 | `225145591569713536` | `dyson_ir_excess` | 6.54 | `blend/artefact` | High | No | **Gaia `p_qso=0.997` QSO at `4.26"`** (PS1 `ext=+1.49`) + `G=19.21` star at `1.56"` inside 6.5" W3 beam | Already settled by Gaia DR4 + PS1 DR2 astrometry |
| 20 | `208098385334434048` | `astrometric_orbit` | 5.10 | `blend/artefact` | High | No | **Gaia `0.92"` companion (`G=15.64`)**, degenerate `M2=31.6 M☉`, `RUWE=NaN`, `astrom_params=31` | Already settled by Gaia DR4 resolved companion |
| 21 | `211809060983935232` | `transit_dimming` (aper.) | 14.23 | `blend/artefact` | High | No | Gaia `2.24"` neighbor (`G=16.36`), `gcls_sw=1`, RP brightens (`-0.73%`), `R_ax=0.82`, 0 pairs | Already settled (TESS Sectors 19, 59, 73, 86) |
| 22 | `197679653666522496` | `transit_dimming` (BLS) | 7.97 | `blend/artefact` | High | No | `TYC 3361-576-1`, **`gate_sw_in_dip=3`**, symmetric `+1.23%/-1.23%` (`dip/brt=1.00`) | Already settled as TDI gate artefact |
| 23 | `114122130073668224` | `transit_dimming` (BLS) | 5.56 | `blend/artefact` | High | No | `P=1.1281 d`, 0 coherent pairs, **RP anti-correlated (`-1.34%`)** | Already settled as chromaticity artefact |
| 24 | `88782200984515328` | `transit_dimming` (BLS) | 5.47 | `blend/artefact` | High | No | `P=7.7080 d`, `dip/brt=0.92`, **`BP=-0.03%`** (`chrom=False`), `R_ax=0.69` | Already settled as chromaticity/noise artefact |
| 25 | `78368004802999936` | `transit_dimming` (BLS) | 5.13 | `blend/artefact` | High | No | **Exact `P=0.50000 d`** (`1/2d_alias`), `dip/brt=0.82` | Already settled as exact 0.5 d beat alias |
| 26 | `160609653496461184` | `transit_dimming` (BLS) | 5.24 | `blend/artefact` | High | No | **Mod-180° scan-angle lock** (`R_ax=0.988`, `span=10.7°`), `dip/brt=1.30` | Already settled as scan-angle artefact |
| 27 | `35466607275636608` | `transit_dimming` (BLS) | 5.29 | `blend/artefact` | High | No | **Mod-180° scan-angle lock** (`R_ax=0.997`, `span=4.7°`, binary ridge) | Already settled as scan-angle artefact |
| 28 | `133174089603302656` | `transit_dimming` (BLS) | 5.58 | `blend/artefact` | High | No | **Mod-180° scan-angle lock** (`R_ax=0.998`, `span=3.5°`, `near_3.0d`) | Already settled as scan-angle artefact |
| 29 | `94790276115569280` | `transit_dimming` (aper.) | 12.16 | `blend/artefact` | High | No | `TYC 1208-1178-1`, **scan-angle lock** (`R_ax=0.992`, `span=7.4°`), RP brightens (`-1.53%`), 0 pairs | Already settled as scan-angle/chromaticity artefact |
| 30 | `34957980068443904` | `transit_dimming` (aper.) | 14.78 | `blend/artefact` | High | No | `BD+15 408`, **scan-angle lock** (`R_ax=0.998`, `span=4.9°`), BP & RP brighten, 0 pairs | Already settled as scan-angle/chromaticity artefact |
| 31 | `166570930664474752` | `transit_dimming` (BLS) | 5.92 | `blend/artefact` | High | No | **Mod-180° scan-angle lock** (`R_ax=1.000`, `span=1.4°`), `dip/brt=1.02` | Already settled as scan-angle artefact |
| 32 | `214845778955628160` | `transit_dimming` (BLS) | 7.10 | `blend/artefact` | High | No | **Mod-180° scan-angle lock** (`R_ax=1.000`, `span=0.8°`, `[152.2°, 152.9°, 153.0°]`) + `+6.5%` RP spike | Already settled as axial scan-angle artefact |
| 33 | `197791357176169344` | `transit_dimming` (BLS) | 5.09 | `blend/artefact` | High | No | **Single visit only** (`n_vis=1`, `LOV SNR=0.00`, `R_ax=1.000`, `span=0.2°`) | Already settled as single-visit BLS artefact |

---

## 5. Concrete Pipeline Vetoes to Add Before the 50,000-Star Run

This deep follow-up directly identifies four low-cost, deterministic vetoes to fold into `technosig_pipelines` before scaling to 50k–1M stars:

1. **Mod-180° Axial Scan-Angle Veto (`R_axial_dip = R(2ψ) ≥ 0.90` or `psi180_span < 15°`):** Immediately removes **8 / 28** false-positive transit dimmers caused by 180°-symmetric scan-angle/CCD orientation locking.
2. **BP/RP Chromatic Confirmation & Two-FoV Pair Coherence Veto:** Requiring `BP` and `RP` to drop in step with `G` (`≥ 40%` of G drop) plus `≥ 1` coherent 106.5-min pair (for dips > 2 h) or `RV_rgof` cross-check removes **6 / 28** G-only glitches, visual-double window artefacts, and anti-correlated chromaticity false positives.
3. **Leave-One-Visit-Out (`LOV SNR ≥ 2.5`) + TDI Gate-Switch & Exact-0.5d Alias Veto:** Removes single-visit BLS artefacts (`197791357176169344`), multi-gate bright-star switchers (`197679653666522496`), and exact half-day aliases (`78368004802999936`).
4. **Automated Gaia DR4 15" + MAST Pan-STARRS DR2 Beam-Neighbor Veto:** Immediately catches resolved companions inside `3"` for `astrometric_orbit` (`208098385334434048`) and optical/QSO/galaxy blends inside `6.5"`/`12"` WISE beams for `dyson_ir_excess` (`225145591569713536`).
