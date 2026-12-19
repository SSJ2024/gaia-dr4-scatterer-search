# Gaia DR4 Interim 200,000 Analysis Report

**Date:** 19 December 2026  
**Scope:** New batches `batch-0305` through `batch-0405` inclusive (`101` batches, `50,473` unique stars unpacked; `batch-0406`+ excluded) merged with `interim-151786` (`batch-0001`–`batch-0304`, `151,703` unique stars; `0` overlap) for **`202,176` cumulative unique stars**.

> **Scope & Wording Notice:** No technosignature claim and no planet claim are made in this report. Every flagged target is a candidate only. "Unexplained" means unexplained by the catalogues that were reachable at runtime (see Section 5 for degraded/unreachable services).

## 1. Headline Numbers (New 50,473 vs. Cumulative 202,176)

| Metric | New (`batch-0305`–`0405`) | Cumulative (`batch-0001`–`0405`) |
|---|---:|---:|
| Unique stars analysed | **50,473** (101 batches) | **202,176** (405 batches, 0 overlap) |
| Scatterer `v0.2.1` ok / dropped | 48,194 / 2,279 | 192,891 / 9,285 |
| Scatterer strict flags **before** Gate 12 veto (`v0.2.0`) | **37** (30 killed directly by Gate 12) | — (30 new + 20 in `1–167` Gate 12 artefacts) |
| Scatterer strict flags **after** Gate 12 veto (`v0.2.1`, `K=2M`) | **5** (4 DR4 VARI/NSS + 1 Gate 10→12/0 edge case) | **9** (8 DR4 VARI/NSS + 1 Gate 10→12/0 edge case) |
| Scatterer **unexplained** after Gate 12 veto (`v0.2.1`) | **1** automated (`1048566482354147072`, Gate 10→12/0 artefact) → **0 clean physical** | **1** automated → **0 clean physical** |
| Transit dimming ok / dropped / flags | 48,297 / 2,176 / **1,234** (1,005 BLS, 229 aper.) | 193,395 / 8,781 / **4,102** |
| Planet-bar candidates → TESS outcomes | **29** tested: **19** refuted (15 flat + 4 blends), **10** no TESS LC (unverified), **0** surviving | **73** tested: **54** refuted/rejected, **19** no TESS LC (unverified), **0** surviving |
| Astrometric orbit ok / dropped / flags | 48,011 / 2,462 / **4,299** | 192,041 / 10,135 / **17,112** |
| Dyson IR excess ok / dropped / flags | 41,946 / 8,527 / **63** | 159,611 / 42,565 / **345** |
| Unique stars flagged (≥1 method, `v0.2.1`) | **5,494** (106 in ≥2, 1 in 3) | **21,198** (368 in ≥2, 2 in 3) |
| Vetting (automated): explained / unexplained | **5,097** / **397** | **19,765** / **1,453** |
| Vetting (post-mirrors + DR3 NSS + `v0.2.1`): explained / unexplained | **5,124** / **370** | **19,823** / **1,375** |
| Clean shortlist (surviving archival & epoch audits) | **14** (9 orbits, 5 IR excess, 0 scatterers, 0 planets) | **31** surviving post-follow-ups (21 orbits, 10 IR excess, 0 scatterers, 0 planets) |

## 2. Scatterer VIM Pipeline (`v0.2.1-gate12-veto`): Pre- vs. Post-Gate-12 Audit

- **Sample:** `48,194` / `50,473` stars analysed (`2,279` dropped with `< 15` hygiene-passing transits). Calibration medians: `al_rms_m1 = 0.0393 mas`, `g_mmag_rms = 2.536 mmag`, `rho_wf_star = -0.0007`.
- **Intermediate tier (`p < 0.01 + mirror veto`):** `391` pre-Gate-12 → **`278` (`71.1%`) automatically removed by Gate 12 veto `v0.2.1`** → `113` surviving (`36` Track A, `77` Track B).
- **Strict preregistered bar BEFORE Gate 12 veto (`v0.2.0`):** **`37` strict flags** (`0` Track A, `37` Track B), of which **`30`** were Gate 12 artefacts hitting `0/200,000` exceedances (and `2` non-Gate-12 stars dropped above BH `q = 0.01` once Gate 12 inflation of the BH rank was removed).
- **Strict preregistered bar AFTER Gate 12 veto (`v0.2.1`, deep slides `K = 50,000 → 2,000,000`):** **`5` strict flags** (`0` Track A, `5` Track B):
  - `1046278570454716288` (`G=13.64`, `237.9σ`, `q=0.0096`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.
  - `1184990277355214336` (`G=13.61`, `31.0σ`, `q=0.0060`): **Explained** — Gaia DR4 `non_single_star = 8` (`RUWE = 1.87`).
  - `1039174179151356416` (`G=13.12`, `23.8σ`, `q=0.0060`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.
  - `1072812603531573120` (`G=13.60`, `19.6σ`, `q=0.0060`): **Explained** — Gaia DR4 `non_single_star = 8`.
  - `1048566482354147072` (`G=11.06`, `29.0σ`, `q=0.0060`, `DR4 RUWE = 1.71`, `DR3 RUWE = 2.22`, `non_single_star = 0`, `chunk_binary_ridge`): **Automated unexplained (`1`), refuted by epoch audit as a Gate 10→12/0 TDI-gate edge-case artefact.** Its baseline gate at `G = 11.06` is `gate_mode = 10` (`91` transits, median `f_rel = +0.00001`), while all `12` brightest transits (`f_rel = +1.1%` to `+2.85%`) occur exclusively on `gate_mode = 12` (`12` transits, median `+1.41%`) or `gate_mode = 0` (`5` transits, median `+2.03%`) with `n_unique_gates_transit = 2–3` and **zero BP/RP brightening (`< 0.005 mag`)**. It slipped past `v0.2.1` only because `v0.2.1` assumed a `gate_mode = 0` baseline (`G ~ 11.8–13.0`). Recommended future `v0.2.2` hardening: generalize the Gate 12 veto to require brightening on `gate_mode == source_gate_baseline`. **Clean unexplained physical scatterers: `0` (new and cumulative).**

## 3. Transit Dimming & Archival TESS Verification (All 29 Planet-Bar Candidates)

- `48,297` stars ok (`2,176` dropped: `1,782` zero hygiene-ok epochs + `394` insufficient epochs), `1,234` FDR flags (`1,005` periodic BLS, `229` aperiodic).
- Automated vetting explained `1,028` (`206` automated unexplained). After VizieR-CfA vetting and forensic cuts, `140` clean unexplained `transit_dimming` stars remained, of which **`29`** passed the `interim-33500` planet bar.
- **Archival MAST TESS QLP/SPOC verification across all `29` candidates:**
  - **`15` `refuted_by_tess`:** TESS precision rules out the Gaia BLS signal at `5.3σ–59.3σ` expected SNR (`exact_snr = -2.9` to `+0.8σ`).
  - **`4` `refuted_by_tess_blend`:** Gaia ephemeris refuted (`exact_snr = -2.7` to `-0.15σ` vs `18.3σ–50.8σ` expected), and blind TESS signals are off-target aperture blends or single-event scattered-light spikes (`LAG/SML = 1.57, 2.01, 2.21, 3.04`).
  - **`10` `no_archival_tess_lc` (unverified):** All faint (`G = 14.33–14.90`, `T = 13.58–14.12`) with no QLP/SPOC light curve on MAST. Not claimed as planet candidates.
  - **`0` surviving planet candidates** (cumulative across `202,176` stars: `73` tested, `54` refuted/rejected, `19` faint no TESS LC unverified, **`0` surviving**).

| `source_id` | TIC | G | T | Gaia P (d) | Depth (ppm) | TESS | Sec | Exp SNR | Exact SNR | Verdict |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| `1235562383394024704` | 72635604 | 13.03 | 12.42 | 1.59489 | 12540 | QLP | 1 | 35.4 | -0.93 | `refuted_by_tess` |
| `1146519980407474944` | 137607630 | 14.02 | 13.36 | 0.56442 | 3410 | QLP | 6 | 37.9 | -2.90 | `refuted_by_tess` |
| `1002080505120931968` | 444946518 | 14.16 | 13.44 | 1.51416 | 6520 | QLP | 4 | 31.2 | -0.95 | `refuted_by_tess_blend` |
| `1054944749306174720` | 99920739 | 13.03 | 12.46 | 4.35331 | 7420 | QLP | 4 | 50.8 | -2.66 | `refuted_by_tess_blend` |
| `1339935856828627968` | 85589292 | 13.53 | 12.87 | 0.78426 | 3900 | QLP | 5 | 31.9 | 0.79 | `refuted_by_tess` |
| `1016090276123573504` | 456335996 | 14.16 | 13.38 | 1.76947 | 6020 | QLP | 2 | 23.0 | -0.48 | `refuted_by_tess` |
| `1309394005085098880` | 21862493 | 14.60 | 13.80 | 1.62274 | 3620 | none | 0 | — | — | `no_archival_tess_lc` |
| `1152340348288632192` | 387019020 | 14.12 | 13.46 | 0.88530 | 4260 | QLP | 6 | 36.4 | -0.87 | `refuted_by_tess` |
| `1062352846337004928` | 142870564 | 14.00 | 13.31 | 1.65108 | 5290 | QLP | 6 | 25.7 | 0.84 | `refuted_by_tess` |
| `1352523894872427904` | 57232839 | 14.25 | 13.48 | 12.09006 | 5840 | QLP | 6 | 11.1 | -0.03 | `refuted_by_tess` |
| `1313504426225758336` | 230227008 | 14.54 | 13.76 | 0.90076 | 4810 | none | 0 | — | — | `no_archival_tess_lc` |
| `1353187793737262208` | 57331870 | 13.71 | 12.95 | 1.43753 | 3730 | QLP | 6 | 37.6 | -1.30 | `refuted_by_tess` |
| `1264131749933219712` | 229661728 | 14.33 | 13.58 | 3.02639 | 5200 | none | 0 | — | — | `no_archival_tess_lc` |
| `1342711028472945408` | 157519436 | 13.12 | 12.40 | 1.20901 | 3840 | QLP | 6 | 59.3 | -0.19 | `refuted_by_tess` |
| `1074693867926571392` | 153950640 | 14.54 | 13.76 | 0.68282 | 3670 | none | 0 | — | — | `no_archival_tess_lc` |
| `1356214680528517504` | 57331238 | 14.44 | 13.70 | 3.30004 | 4650 | none | 0 | — | — | `no_archival_tess_lc` |
| `1138350231056193920` | 441621590 | 14.48 | 13.67 | 0.93249 | 4070 | none | 0 | — | — | `no_archival_tess_lc` |
| `1140858217079591040` | 138469219 | 13.45 | 12.76 | 2.45866 | 4550 | QLP | 6 | 39.0 | -1.98 | `refuted_by_tess_blend` |
| `1055648471107670016` | 99869534 | 13.71 | 12.99 | 1.54061 | 3870 | QLP | 6 | 31.0 | -0.03 | `refuted_by_tess` |
| `1141494559434247168` | 138418403 | 14.13 | 13.32 | 4.20516 | 6550 | QLP | 6 | 30.0 | 0.47 | `refuted_by_tess` |
| `1336813866576518144` | 9531101 | 14.02 | 13.37 | 1.48818 | 4260 | QLP | 4 | 15.2 | -0.78 | `refuted_by_tess` |
| `1062985679704140160` | 86376112 | 14.86 | 14.08 | 2.41647 | 4180 | none | 0 | — | — | `no_archival_tess_lc` |
| `1146853098070840960` | 156101699 | 14.90 | 14.09 | 4.35331 | 4520 | none | 0 | — | — | `no_archival_tess_lc` |
| `1274831269384723968` | 229903129 | 14.90 | 14.12 | 1.01681 | 4040 | none | 0 | — | — | `no_archival_tess_lc` |
| `1326372251323911808` | 224320577 | 12.78 | 12.21 | 6.26202 | 7110 | QLP | 5 | 25.6 | -0.93 | `refuted_by_tess` |
| `1183151722115036288` | 4073594 | 14.07 | 13.33 | 0.98221 | 3500 | QLP | 1 | 5.3 | -0.75 | `refuted_by_tess` |
| `1078944957836706048` | 142587978 | 13.54 | 12.90 | 0.75757 | 3700 | QLP | 6 | 18.3 | -0.15 | `refuted_by_tess_blend` |
| `1215024949296520448` | 355792572 | 14.71 | 13.91 | 12.30120 | 4600 | none | 0 | — | — | `no_archival_tess_lc` |
| `1337261677046472448` | 462642088 | 13.48 | 12.79 | 1.62274 | 4270 | QLP | 6 | 34.8 | -1.28 | `refuted_by_tess` |

## 4. Clean New Shortlist (14 Candidates: 9 Astrometric Orbits + 5 IR Excess)

After removing `1` Gaia DR3 NSS acceleration binary (`1262126172005336704`, `Acceleration9`, `22.05σ`), `2` uncatalogued high-DR3-RUWE binaries with NULL DR4 `ruwe` (`1093161333948803968` DR3 RUWE `3.28`, `1047033075950466304` DR3 RUWE `2.14`), `1` single-visit astrometric outlier (`1155815526586247424`), `10` WISE/Pan-STARRS/Gaia blends, and `1` SDSS DR16 background galaxy in the WISE beam (`1228889309886097536`, `SDSS J142008.87+151242.9`, `r=16.58`, `6.42"`), **`14` clean new candidates** survive:

### 4a. Clean Low-RUWE Uncatalogued Astrometric Orbits (9 Candidates)

| `source_id` | G | Dist (pc) | Sig (σ) | P (d) | e | `a0` (AU) | DR4 / DR3 RUWE | `RV_rgof` | dPM (σ) | AL RMS Drop | Max Visit χ² |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `1132680049591918336` | 13.68 | 209.6 | 10.03 | 109.62 | 0.82 | 0.0644 | 1.18 / 1.11 | — | 5.74 | -59.9% | 0.128 |
| `1197073802769489664` | 10.67 | 312.2 | 9.06 | 108.08 | 0.55 | 0.0825 | 1.25 / 1.25 | 28.58 | 0.23 | -63.3% | 0.224 |
| `1327265226564308608` | 13.26 | 213.2 | 8.96 | 83.72 | 0.42 | 0.0455 | 1.23 / 1.37 | — | — | -54.4% | 0.334 |
| `1116354981980390144` | 14.53 | 308.7 | 8.04 | 22.92 | 0.10 | 0.0570 | 1.20 / 1.23 | — | 3.16 | -37.3% | 0.116 |
| `1116435555566716800` | 11.42 | 265.9 | 7.20 | 136.54 | 0.84 | 0.0443 | 1.02 / 0.90 | 3.49 | 8.39 | -40.0% | 0.106 |
| `1209148025286394240` | 14.49 | 293.7 | 5.96 | 42.54 | 0.09 | 0.0484 | 1.15 / 1.10 | — | — | -38.5% | 0.220 |
| `1306733186946513792` | 13.26 | 296.1 | 5.84 | 410.62 | 0.63 | 0.0237 | 1.05 / 1.07 | — | — | -21.7% | 0.212 |
| `1214539652352281472` | 11.75 | 298.3 | 5.12 | 33.74 | 0.73 | 0.0446 | 1.04 / 1.11 | — | — | -28.4% | 0.153 |
| `1362800961337519488` | 12.64 | 246.6 | 5.12 | 107.43 | 0.63 | 0.0161 | 1.02 / 1.15 | — | — | -33.0% | 0.126 |

### 4b. Clean Unblended Dyson / IR-Excess Candidates (5 Candidates — No Technosignature Claim)

| `source_id` | AllWISE | G | Dist (pc) | b (°) | Sig (σ) | `ph_qual` | `z_W1-W3` | `z_W1-W4` | T (K) | `γ_IR` | dPM (σ) |
|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `1073307383764524800` | `J102605.88+692041.3` | 13.11 | 307.6 | 42.8 | 23.90 | `AAAB` | 23.42 | 4.80 | 380 | 0.0081 | 2.00 |
| `1322459536117148288` | `J161059.66+320423.5` | 12.24 | 281.0 | 46.7 | 7.67 | `AAAA` | 3.97 | 6.57 | 130 | 0.0060 | — |
| `1062059242373025408` | `J111522.70+691902.9` | 14.19 | 264.3 | 45.5 | 7.67 | `AAAB` | 6.43 | 4.18 | 210 | 0.0051 | 0.70 |
| `1079578654491675904` | `J113911.85+754610.0` | 13.51 | 305.2 | 40.5 | 5.87 | `AAAC` | 5.17 | 2.77 | 250 | 0.0022 | 0.53 |
| `1319958628200791808` | `J155357.07+290348.1` | 13.00 | 304.5 | 50.0 | 5.46 | `AAAB` | 2.86 | 4.65 | 150 | 0.0026 | 6.10 |

## 5. Databases Reached vs. Degraded / Unreachable

- **Reached (live HTTP 200):** ESA Gaia DR4 TAP (`6/6` tables + `dr3_neighbourhood`), Gaia DR3 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`), NASA Exoplanet Archive, TESS TOI, Kepler KOI, K2, ExoFOP CTOI, MAST TIC / TESS QLP & SPOC / Pan-STARRS DR2, IRSA AllWISE (`allwise_p3as_psd`), **Harvard CfA VizieR mirror** (`vizier.cfa.harvard.edu`: `397/397` across VSX, ASAS-SN, ZTF, SB9, WDS, plus SDSS DR16 / GLADE / HyperLEDA on clean IR-excess stars — explaining `26` stars).
- **Partially reached / degraded:** **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu`, data ingested to `2026-10-14`) answered HTTP 200 on the first `50/397` automated unexplained stars (`0` newly explained), then experienced read timeouts under heavy global load while CDS Strasbourg remained down.
- **Unreachable:** CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident), CDS Strasbourg primary VizieR (timeouts), NASA ADS (`ADS_API_TOKEN` not set), Caltech IPAC NED TAP (HTTP 400 on ADQL `objdir` query; substituted with VizieR-CfA SDSS DR16 / HyperLEDA / GLADE + Pan-STARRS Kron-PSF).

## 6. Cumulative Clean Shortlist Reconciliation (202,176 Unique Stars)

- **`interim-83500` (`1–167`, post-`followup-9`):** `5` surviving (`4` orbits + `1` IR excess; `4` of original `9` refuted as blends/artefacts).
- **`interim-151786` (`168–304`, post-`followup-13`):** `12` surviving (`8` orbits [7 Tier 1–2 + 1 real binary with aliased period] + `4` IR excess; `1` of original `13` compromised by an `8.64"` SDSS galaxy).
- **`interim-200000` (`305–405`, new):** `14` surviving (`9` low-RUWE orbits + `5` unblended IR excess; `0` scatterers, `0` surviving planets).
- **Cumulative surviving clean shortlist (`batch-0001`–`batch-0405`):** **`31` candidates** (`21` uncatalogued astrometric orbits + `10` clean unblended Dyson IR-excess candidates, `0` scatterers, `0` surviving planets; `30` strictly Tier 1–2 excluding aliased-period orbit `843677472680850432`).
