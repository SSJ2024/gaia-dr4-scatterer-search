# Interim 83,500-Star Analysis Report (`batch-0001` – `batch-0167`)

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
  4. **`dyson_ir_excess` (`15,894` dropped in new 50k / `22,658` cumulative):** `3,996` stars (`2,159` in `33500`, `6,155` cumulative) lacked an AllWISE match via `gaiadr4.dr3_neighbourhood -> gaiadr3.allwise_best_neighbour` (`45,768 / 49,764 = 92.0%` matched in new 50k; `77,095 / 83,250 = 92.6%` cumulative), and `11,898` matched stars (`4,605` in `33500`, `16,503` cumulative) failed strict Wright+2014 / Suazo+2024 WISE quality gates (`cc_flags != "0000"`, `sep > 3"`, or `ph_qual` worse than A/B in W1 or A/B/C in W3 — higher Galactic-plane crowding in batches 68–167 raised the WISE confusion veto rate). Locus scatter on new 50k: `σ(W1-W3) = 0.0636`, `σ(W1-W4) = 0.6243`.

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
  - Known binaries / Gaia DR4 NSS (`Orbital`, `SB1`, `AstroSpectroSB1`, `Acceleration`, `VIM`, `NSS_*`): **`4,035`** new / **`6,666`** cumulative.
  - Known Gaia DR4 Variables (`SOLARLIKE`, `ECL`, `RS`, etc.): **`2,893`** new / **`4,454`** cumulative (including **`44`** explicit eclipsing-binary tags in new 50k / **`61`** cumulative).
  - Known Exoplanets / TESS TOIs (`new-50k`: **5**; cumulative: **8**): `358016722764168704` (VARI:SOLARLIKE | NSS:OrbitalAlternative | DR4_VARI:SOLARLIKE | TESS:TOI-6299.01 [PC] (0.88") via `transit_dimming,astrometric_orbit`), `473104258412065408` (NSS:Orbital | TESS:TOI-1677.01 [PC] (1.40") via `astrometric_orbit`), `384251315018012672` (NSS:Orbital | TESS:TOI-1546.01 [PC] (0.55") via `astrometric_orbit`), `423174507685656448` (VARI:SOLARLIKE | DR4_VARI:nan | TESS:TOI-2043.01 [PC] (0.32") via `transit_dimming`), `443040655569966208` (NSS:OrbitalAlternative | TESS:TOI-1567.01 [FP] (2.14") via `astrometric_orbit`).
  - Gaia DR4 `vari_planetary_transit` matches: **`0`** in new 50k.
  - Gaia DR4 `vari_microlensing` matches: **`0`** in new 50k (`0` cumulative).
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
| 1 | `512472925084128256` | `444714053` | 13.95σ | 3 | No | 4.1330 d / 17,610 ppm | QLP (24,25,52,58,85) | 25 | 9.4σ | -63 ± 245 (-0.26σ) | 734 ppm | refuted at Gaia P=4.133d; uncatalogued TESS EB at P=1.4576d (34.4σ secondary) |
| 2 | `379878866512356096` | `194460657` | 13.44σ | 3 | No | 4.9142 d / 17,000 ppm | QLP (17,57,84) | 11 | 8.0σ | 300 ± 339 (0.89σ) | 1,316 ppm | refuted (no transit at Gaia ephemeris) |
| 3 | `381915162045921280` | `115474407` | - | 0 | Yes | 1.4375 d / 6,390 ppm | TESScut-FFI (17,57) | 32 | 20.4σ | 139 ± 230 (0.60σ) | 831 ppm | refuted (no transit at Gaia ephemeris - TESScut FFI) |
| 4 | `376621150997987712` | `196673249` | 7.15σ | 5 | Yes | 2.2942 d / 5,710 ppm | QLP (17,57,85) | 24 | 20.0σ | -20 ± 262 (-0.08σ) | 787 ppm | refuted (no transit at Gaia ephemeris) |
| 5 | `430643043500481408` | `428412453` | - | 0 | Yes | 2.5897 d / 3,840 ppm | TESScut-FFI (17,18,58) | 27 | 2.4σ | -802 ± 1,256 (-0.64σ) | 3,769 ppm | rejected (flat in TESScut -0.64σ; fails Gaia BP chromaticity -0.09% & crowded b=+0.42°) |
| 6 | `428224461512096640` | `327370905` | - | 0 | Yes | 2.2161 d / 5,180 ppm | TESScut-FFI (17,18,57) | 30 | 39.7σ | -26 ± 93 (-0.28σ) | 278 ppm | refuted (no transit at Gaia ephemeris - TESScut FFI) |
| 7 | `382455498995139328` | `191132851` | 6.32σ | 4 | Yes | 2.3342 d / 6,220 ppm | QLP (57,84) | 18 | 17.8σ | 462 ± 297 (1.55σ) | 1,353 ppm | refuted (no transit at Gaia ephemeris) |
| 8 | `501707366210229888` | `331616619` | 6.23σ | 5 | Yes | 7.8426 d / 5,250 ppm | QLP (19,25,26,52,53,59) | 14 | 18.1σ | -254 ± 272 (-0.93σ) | 816 ppm | refuted (no transit at Gaia ephemeris) |
| 9 | `380954940502268160` | `115547445` | 6.14σ | 4 | Yes | 2.5897 d / 6,130 ppm | QLP (17,57,84) | 23 | 91.0σ | 15 ± 66 (0.23σ) | 213 ppm | refuted (no transit at Gaia ephemeris) |
| 10 | `346731030476290560` | `238721756` | 6.14σ | 6 | Yes | 2.8239 d / 4,580 ppm | QLP (18,58,85) | 20 | 13.0σ | -244 ± 290 (-0.84σ) | 869 ppm | refuted (no transit at Gaia ephemeris) |
| 11 | `276990760273672064` | `9133198` | 6.08σ | 4 | No | 2.7278 d / 6,100 ppm | QLP (19,59,73,86) | 22 | 12.8σ | -771 ± 300 (-2.57σ) | 900 ppm | refuted (no transit at Gaia ephemeris) |
| 12 | `443447337433413760` | `252836701` | 5.82σ | 4 | Yes | 2.4165 d / 5,530 ppm | QLP (18,58,59,86) | 31 | 8.0σ | 648 ± 290 (2.23σ) | 1,520 ppm | refuted (no transit at Gaia ephemeris) |
| 13 | `503154254792355968` | `418346798` | 5.81σ | 4 | Yes | 4.3533 d / 5,260 ppm | QLP (19,20,40,52,53,59) | 33 | 27.1σ | -118 ± 185 (-0.64σ) | 554 ppm | refuted (no transit at Gaia ephemeris) |
| 14 | `329769689227192064` | `184677728` | 5.60σ | 8 | Yes | 1.1478 d / 4,110 ppm | QLP (18,58,85) | 46 | 24.7σ | -110 ± 161 (-0.68σ) | 483 ppm | refuted (no transit at Gaia ephemeris) |
| 15 | `360997400003534336` | `53755656` | 5.57σ | 7 | Yes | 0.9488 d / 4,180 ppm | QLP (17,57,84) | 56 | 22.3σ | 27 ± 185 (0.15σ) | 582 ppm | refuted (no transit at Gaia ephemeris) |
| 16 | `379974730182191104` | `194438302` | 5.32σ | 12 | Yes | 1.5406 d / 3,560 ppm | QLP (17,57,84) | 40 | 24.8σ | -396 ± 140 (-2.83σ) | 420 ppm | refuted (no transit at Gaia ephemeris) |
| 17 | `474054476977191936` | `317759979` | 5.15σ | 7 | Yes | 1.0168 d / 3,950 ppm | QLP (19,59,86) | 45 | 21.9σ | -480 ± 172 (-2.79σ) | 515 ppm | refuted (no transit at Gaia ephemeris) |
| 18 | `274220781247582464` | `252235248` | 5.01σ | 4 | Yes | 5.2665 d / 5,210 ppm | QLP (59,73,86) | 6 | 13.7σ | 7 ± 274 (0.02σ) | 828 ppm | refuted (no transit at Gaia ephemeris) |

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
