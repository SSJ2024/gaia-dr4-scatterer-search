# Interim 33,500-Star Analysis Report (`batch-0001` – `batch-0067`)

- **Source Data (Google Drive):** `Gaia DR4 Scatterer Search / 1m / chunk-002 / batch-0001` to `batch-0067 / raw` (note: located under `chunk-002` rather than `chunk-000`; `batch-0068` and `batch-0069` were also present on Drive and excluded to match the requested 67-batch / 33,500-star cut).
- **Prep & Data Hygiene:**
  - All 67 batches downloaded and unpacked into `transits_clean.parquet` (466.8 MB total): **33,486 unique stars**, **2,114,446 joined transits** (`1,894,291` passing full hygiene).
  - Handled duplicate Drive filenames in `batch-0004`, `batch-0040`, and `batch-0058` (deduplicated by filename keeping the largest file) and 250 Flatiron Gaia DR4 per-star HDF5 files (`flatiron_*.h5`) in `batch-0063` (all 500 stars of `batch-0063` recovered).
  - Sample table (`sample-33500.csv`, via ESA Gaia DR4 TAP): **33,486 stars** (`20,812 chunk_fgk_ms`, `12,674 chunk_binary_ridge`), sky footprint `RA ∈ [0.00°, 90.02°]`, `Dec ∈ [0.27°, 59.07°]`, `b ∈ [-61.18°, +15.27°]` (sweeping across Taurus/Pleiades and the Galactic plane in Auriga/Perseus), `G ∈ [9.00, 15.00]`, `d ∈ [10.0, 344.2] pc`.
  - AllWISE cross-match (`wise-crossmatch.csv`, via `gaiadr4.dr3_neighbourhood -> gaiadr3.allwise_best_neighbour -> gaiadr1.allwise_original_valid`): **31,327 / 33,486 (93.6%)** matched; **26,722** passed strict Wright+2014/Suazo+2024 quality gates (`cc_flags == "0000"`, `sep <= 3"`, `ph_qual` A/B in W1 and A/B/C in W3).
- **Thresholds (Preregistered Bar):** `significance >= 5.0 σ` and global Benjamini–Hochberg FDR `bh_q < 0.01`, using the current fixed versions with scan-angle pre-whitening and all vetoes enabled. **No technosignature is claimed.**

---

## 1. Per-Method Analysis & Flag Counts

| Method | Pipeline Version / Vetoes | Stars Analysed (`ok`) | Flags Above Preregistered Bar (`>=5σ`, `q<0.01`) | Hit Rate | Notes |
|---|---|---:|---:|---:|---|
| **(1) Scatterer VIM** (`scatterer`) | `v0.2.0-trackb-veto`: M1 `3ψ,5ψ` AL + `2ψ,4ψ` G + gate offsets, dimming-mirror veto (`<5σ`), `r_AL > 10 R_sun`, `K=200` + deep `K=50k–200k` slides | **32,009** | **0** | **0.000%** | `1,537` unvetoed `>=5σ`; `543` coupled (`emp_p<0.05` pre-mirror); `106` intermediate `emp_p<0.01` + mirror veto (see §4 for 5.2× `G≈11.2–11.7` gate-boundary pileup). |
| **(2) Transit / Dimming** (`transit_dimming`) | `2ψ,4ψ` pre-whitening, harmonic-period veto, `K=100` time-slide veto (`emp_p<0.05`) | **32,097** | **542** | **1.689%** | `465` periodic BLS + `77` aperiodic Boyajian-style dimmers (`64` scan-period vetoed; `383` FGK MS, `159` binary ridge). |
| **(3) Astrometric Orbit** (`astrometric_orbit`) | `2ψ–6ψ` pre-whitening, harmonic-period veto, `e<0.85` veto, `astro_scanangle_sig35 >= 4` partial-arc veto, `K=200` time-slide veto | **31,845** | **2,849** | **8.946%** | Strong 2.25× binary-ridge enrichment (`1,630/11,854 = 13.75%` binary ridge vs `1,219/19,991 = 6.10%` FGK MS); `3,352` scan-period vetoed, `483` `sig35` partial-arc vetoed. |
| **(4) Dyson IR Excess** (`dyson_ir_excess`) | Wright+2014 / Suazo+2024 `(BP-RP)_0` locus, `cc_flags="0000"`, `ph_qual` A/B/C | **26,722** | **60** | **0.225%** | Locus scatter: `σ(W1-W3) = 0.0696`, `σ(W1-W4) = 0.6697` (`40` FGK MS, `20` binary ridge). Includes known Pleiades debris disk **HD 23514** (`24.4σ`). |

Calibration medians across the `32,009` clean stars (`scatterer`): `AL RMS (M1) = 0.038 mas`, `G RMS = 2.623 mmag`, `ρ_wf = +0.0007`.

---

## 2. Cross-Method Matches (Strict Preregistered Bar)

- **Total unique stars flagged (`>= 1` method):** **3,396**
- **Flagged by `>= 2` methods:** **55** (`28 chunk_binary_ridge`, `27 chunk_fgk_ms`)
  - `transit_dimming ∩ astrometric_orbit`: **49**
  - `astrometric_orbit ∩ dyson_ir_excess`: **6**
  - `transit_dimming ∩ dyson_ir_excess`: **0**
  - Any overlap with strict `scatterer`: **0**
- **Flagged by `>= 3` methods:** **0**
- **Flagged by all `4` methods:** **0**

*(Audit note on the `106` sub-FDR `scatterer` `emp_p < 0.01` + mirror-veto stars: `5` overlap `transit_dimming`, `16` overlap `astrometric_orbit`, `0` overlap `dyson_ir_excess`, `0` overlap 2+ other methods.)*

---

## 3. Literature & Database Vetting Outcomes

Vetting (`technosig_pipelines/vetting.py`, 3.0" proper-motion-propagated J2016→J2000 radius) was run on **all 3,396** flagged candidates (all 55 multi-method matches + all 3,341 single-method flags above the preregistered bar):

- **Overall:** **3,155 / 3,396 (92.9%) explained**, **241 / 3,396 (7.1%) unexplained**.
- **Multi-method (`2+` methods, `N = 55`):** **52 / 55 (94.5%) explained**, **3 / 55 (5.5%) unexplained**.
  - Among the 52 explained `2+` stars: `47` carry Gaia DR4 NSS binary/orbital/SB1/JerkColour solutions (`Orbital`, `OrbitalAlternative`, `SB1`, `AstroSpectroSB1`, `JerkColour`) and `45` carry Gaia DR4 variability flags (primarily `SOLARLIKE` / eclipsing binaries).
- **By Method:**
  - `scatterer`: `0` total (`0` explained, `0` unexplained)
  - `transit_dimming`: `542` total — **480 explained (88.6%)**, **62 unexplained**
  - `astrometric_orbit`: `2,849` total — **2,693 explained (94.5%)**, **156 unexplained**
  - `dyson_ir_excess`: `60` total — **34 explained (56.7%)**, **26 unexplained**
- **Explained Breakdown (`N = 3,155`):**
  - Known binaries / Gaia DR4 NSS (`Orbital`, `SB1`, `AstroSpectroSB1`, `Acceleration`, `VIM`): **2,631**
  - Known Gaia DR4 Variables (`SOLARLIKE`, `ECL`, `RS`, etc.): **1,561** (including **17** explicit eclipsing-binary tags)
  - Known Exoplanets / TESS TOIs: **3** (`TOI-2537 c` / `TOI-2537.01` [CP] via `astrometric_orbit`; `TOI-4614.01` [PC] via `astrometric_orbit`; `TOI-6062.01` [PC] via `transit_dimming`)
  - Microlensing (`vari_microlensing`): **0** matches among the 3,396 flagged stars (and `0` among the 241 unexplained after live TAP retry).
- **Database Reachability:**
  - **Queried (live/local):** `gaia_dr4_sample` (local, 3,396 rows), `gaia_dr4_tap` (live ESA TAP: 4/6 tables completed on full 3,396; `vari_yso` & `vari_ml` re-verified live on the 241 unexplained with 0 hits; `vari_planetary_transit` returned HTTP 503 on ESA TAP), `nasa_exoplanet_archive` (6,477 rows), `tess_toi` (8,183 rows), `kepler_koi` (9,564 rows), `k2_planets` (4,086 rows).
  - **Unreachable / Not Exercised from VM:** `simbad` (HTTP 404), `vizier` (`vsx`, `ztf`, `asassn`, `panstarrs`, `ogle`: timed out), `ads` (`ADS_API_TOKEN` not set).

---

## 4. Explicit Separation of Artefacts, Uncatalogued Binaries, Noise & Microlensing

Forensic audit of the **241** vetting-unexplained candidates (`unexplained_forensic_241.csv`) and the **106** sub-FDR scatterer survivors separates them cleanly (`146 + 50 + 11 + 1 + 33 = 241`):

1. **Uncatalogued Binaries (`146 / 241`):**
   - **140** single-method `astrometric_orbit` flags + **all 3** unexplained 2-method flags (`60117417451985664` with `RUWE=4.45`, `64031026012894848` with `RUWE=1.82`, `183555872757239808` with `RUWE=2.44` + Galactic-plane IR) + `2` `transit_dimming` + `1` `dyson_ir_excess` (`65226195153096192`, `RUWE=4.30`) show unmistakable binary signatures (`RUWE > 1.4`, binary CMD ridge, `ipd_gof_harmonic_amplitude` up to `1.00`, or `ipd_frac_multi_peak >= 2%`) that lacked a formal DR4 NSS table entry (often because `P ≈ 1900 d` sits near the mission baseline).
2. **Scan-Angle & Blended Visual-Double Artefacts (`50 / 241`):**
   - `30` `transit_dimming`, `11` `astrometric_orbit`, `8` `dyson_ir_excess` have elevated `ipd_gof_harmonic_amplitude >= 0.15`, `astro_scanangle_sig35 >= 4`, or `phot_g_scanangle_sig24 >= 4`.
   - Crucially, the highest-SNR unexplained `transit_dimming` star **`66814302260735104`** (`356.3σ`) has `ipd_frac_multi_peak = 47%` and `max_dim_frac = 3.00` (>100% drop, i.e., `2ψ/4ψ` harmonic over-subtraction on a blended visual double).
3. **Galactic-Plane WISE Cirrus / Background Confusion & Known Debris Disks (`11 + 1 = 12 / 241`):**
   - `11` single-method `dyson_ir_excess` (plus 2-method `183555872757239808` counted in binaries above) lie deep in the Galactic plane (`|b| < 10°`, e.g., `182642870087225216` at `b = -0.03°`, `181192511169675904` at `b = -1.65°`) where AllWISE W3/W4 (6.5"/12" PSF) is heavily contaminated by ISM cirrus/nebular emission or YSOs.
   - **`64808204638390912`** (`24.40σ`, `J034638.40+225510.7`, `d = 139.9 pc`, `G = 9.32`) is **`HD 23514`**, the well-known Pleiades extreme warm-dust debris disk (Rhee et al. 2008; JWST MIRI silicate dust from planetary embryo collision), missed by automated vetting only because SIMBAD/ADS were unreachable.
4. **TDI Gate-Boundary & Window-Class Artefacts (Scatterer Sub-FDR Tail & 2 Transit Flags):**
   - Among the `106` sub-FDR (`emp_p < 0.01`, mirror `< 5σ`) scatterer stars, **56 / 106 (52.8%)** pile up at **`G ∈ [11.2, 11.7]`** vs. **10.1%** of the full sample (**5.2× enrichment**) right on the **Gaia TDI Gate 12 / ungated boundary**; of the remaining 50, 45 are known DR4 NSS/variables, 4 are high-RUWE/gate-edge stars, and 1 (`31905220393623552`, `5.58σ`, `bh_q=1.0`) is statistical noise.
   - The single star hitting `0/200,000` scatterer time-slide exceedances (`196386078237184640`, `TB=66.8σ`, `m2_lens_chi2_gain=3122`) is a known Gaia DR4 non-single variable (`non_single_star = 8`, `VARIABLE:SOLARLIKE`).
   - Among clean unexplained `transit_dimming` stars, `197679653666522496` (`G = 11.14`, 5 gates) and `211809060983935232` (`G = 12.86`, `g_class` 1↔2) exhibit gate/window-class switching inside their top dips.
5. **Microlensing:** `0` confirmed Gaia DR4 microlensing events among the 3,396 flagged stars.
6. **Genuinely Clean Unexplained Follow-Up Tier (`33 / 241`, plus `HD 23514`):**
   - `28` `transit_dimming` (6 clean aperiodic dips + 22 periodic BLS at `5.0–8.0σ`, consistent with uncatalogued detached eclipsing binaries / transiting companions / residual BLS tail noise), `2` `astrometric_orbit` (`197945941638985728` borderline `RUWE = 1.37`; `208098385334434048` 5-param `RUWE = NaN`), and `3` `dyson_ir_excess` at `|b| > 10°` (`5.05–6.54σ`, all consistent with ordinary faint debris disks or background WISE blends pending SIMBAD/VizieR/imaging checks).

---

## 5. Shortlist of Top Unexplained Candidates (All 3 Multi-Method + Cleanest Single-Method)

| `source_id` | Method(s) | Significance | Key Measurements | Why Vetting Did Not Explain It / Forensic Assessment |
|---|---|---:|---|---|
| `60117417451985664` | `astrometric_orbit`, `dyson_ir_excess` | `15.72σ` / `7.01σ` | `P=1923 d`, `a0=0.30 AU`, `RUWE=4.45`, `z13=6.91`, `z14=1.16` | `non_single_star=0` in DR4 (baseline-edge period); **likely uncatalogued binary** (`RUWE=4.45`, binary ridge, `ipd_harm=1.00`, no W4 excess). |
| `64031026012894848` | `transit_dimming`, `astrometric_orbit` | `13.22σ` / `9.02σ` | Aperiodic dips `3.2%/2.0%` (same gate), `P=163.2 d`, `a0=0.154 AU`, `RUWE=1.82` | `non_single_star=0`, `NON_VARIABLE` in DR4, SIMBAD/VSX unreachable; **likely uncatalogued eclipsing/active binary or triple** (`RUWE=1.82`, `ipd_harm=0.55`). |
| `183555872757239808` | `astrometric_orbit`, `dyson_ir_excess` | `7.97σ` / `6.40σ` | `P=132.2 d`, `a0=0.165 AU`, `RUWE=2.44`, `sig35=7.70`, `b=-1.25°`, `z13=5.58`, `z14=3.14` | `non_single_star=0`, SIMBAD/VizieR unreachable; **likely uncatalogued binary + Galactic-plane WISE cirrus/YSO confusion** (`RUWE=2.44`, `b=-1.25°`). |
| `104101520399665280` | `transit_dimming` | `23.79σ` | Aperiodic dips `8.0%` & `2.8%` on 2 visits (`G=9.33`, same gate 8, `RUWE=1.02`, `d=101.9 pc`) | `NON_VARIABLE` in DR4, no TOI/ExoArchive match, SIMBAD/VSX unreachable; **cleanest deep-dip candidate — likely uncatalogued detached eclipsing binary (EA)**. |
| `34957980068443904` | `transit_dimming` | `14.78σ` | Aperiodic dips `3.1%/1.4%/1.0%` on 3 visits (`G=10.48`, same gate 10, `RUWE=0.99`) | `NON_VARIABLE` in DR4, SIMBAD/VSX unreachable; **likely uncatalogued detached EB or grazing eclipse**. |
| `196972976927843968` | `transit_dimming` | `14.34σ` | Aperiodic dips `3.8%/2.0%/1.0%` on 3 visits (`G=12.70`, same gate 0, `RUWE=0.94`) | `NON_VARIABLE` in DR4, SIMBAD/VSX unreachable; **clean multi-visit dipper — likely uncatalogued EB/variable**. |
| `94790276115569280` | `transit_dimming` | `12.16σ` | Aperiodic dips `3.2%/2.5%` on 2 visits (`G=10.90`, same gate 10, binary ridge, `RUWE=0.99`) | `NON_VARIABLE` in DR4, SIMBAD/VSX unreachable; **binary CMD ridge — likely detached EB**. |
| `182011303735069056` | `transit_dimming` | `11.53σ` | Aperiodic dips `3.0%/2.3%` on 2 visits (`G=13.32`, same gate 0, `RUWE=1.05`, `b=-1.9°`) | `NON_VARIABLE` in DR4, SIMBAD/VSX unreachable; **clean 2-visit dipper — likely EB or foreground/starspot dip**. |
| `57827306532537472` | `transit_dimming` | `7.35σ` | Periodic BLS `P=8.405 d`, depth `0.82%`, coherent two-FoV pair (`G=13.67`, `RUWE=0.99`) | `NON_VARIABLE` in DR4, `vari_planetary_transit` returned 503, no TOI match; **clean transiting companion / grazing EB candidate**. |
| `214845778955628160` | `transit_dimming` | `7.10σ` | Periodic BLS `P=37.252 d`, depth `0.90%`, coherent two-FoV pair (`G=14.32`, `RUWE=0.98`) | `NON_VARIABLE` in DR4, `vari_planetary_transit` returned 503, no TOI match; **clean periodic dip candidate / BLS noise check needed**. |
| `225145591569713536` | `dyson_ir_excess` | `6.54σ` | `J034513.94+410726.2`, `AAAB`, `z13=5.66`, `z14=3.26`, `γ=0.0046`, `T_D=220 K`, `b=-10.8°` | Clean `RUWE=1.02`, no DR4 vari/NSS, SIMBAD/VizieR unreachable; **low-`γ` warm debris disk or background WISE galaxy/cirrus blend** (requires WISE/Pan-STARRS image inspection). |
| `197945941638985728` | `astrometric_orbit` | `6.31σ` | `P=128.9 d`, `e=0.34`, `a0=0.086 AU`, `RUWE=1.37`, `sig35=3.58` | `non_single_star=0` in DR4; **borderline uncatalogued astrometric binary** (`RUWE=1.37` just under `1.4` cut). |
| `121219305832626304` | `dyson_ir_excess` | `5.45σ` | `J033833.85+311530.5`, `AABB`, `z13=4.33`, `z14=3.31`, `γ=0.0052`, `T_D=230 K`, `b=-19.3°` | Clean `RUWE=1.01`, no DR4 vari/NSS, SIMBAD/VizieR unreachable; **Perseus/Taurus-edge (`b=-19.3°`) debris disk or WISE background blend**. |
| `69849366669399168` | `dyson_ir_excess` | `5.05σ` | `J034630.25+251346.3`, `AAAC`, `z13=4.56`, `z14=2.16`, `γ=0.0017`, `T_D=250 K`, `b=-22.8°` | Clean `RUWE=0.97`, no DR4 vari/NSS, SIMBAD/VizieR unreachable; **near Pleiades (`ra=56.6°, dec=+25.2°`), weak `5.05σ` W3/W4 excess (debris disk or background blend)**. |

Full machine-readable tables (`vetted_candidates.csv`, `unexplained_priority_candidates.csv`, `unexplained_forensic_241.csv`, per-method candidate CSVs, and `sample-33500.csv` / `wise-crossmatch.csv`) are archived on Google Drive under `Gaia DR4 Scatterer Search / interim-33500 /`.
