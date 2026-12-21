# Gaia DR4 Interim 260,645 Analysis Report

**Date:** 21 December 2026  
**Scope:** New batches `batch-0406` through `batch-0522` inclusive (`117` batches: `batch-0406`–`0411` in `chunk-003` + `batch-0412`–`0522` in `chunk-004`, skipping empty duplicate `batch-0421`, `batch-0523` excluded; **`58,469`** unique stars unpacked) merged with `interim-200000` (`batch-0001`–`batch-0405`, `202,176` unique stars; `0` overlap) for **`260,645` cumulative unique stars**.

> **Scope & Wording Notice:** No technosignature claim and no planet claim are made in this report. Every flagged target is a candidate only. "Unexplained" means unexplained by the catalogues that were reachable at runtime (see Section 5 for degraded/unreachable services).

## 1. Headline Numbers (New 58,469 vs. Cumulative 260,645)

| Metric | New (`batch-0406`–`0522`) | Cumulative (`batch-0001`–`0522`) |
|---|---:|---:|
| Unique stars analysed | **58,469** (117 batches) | **260,645** (522 batches, 0 overlap) |
| Scatterer `v0.2.1` ok / dropped | 55,694 / 2,775 | 248,585 / 12,060 |
| Scatterer strict flags **before** Gate 12 veto (`v0.2.0`, `K=2M`) | **14** (10 killed directly by Gate 12; 1 BH-rank drop) | — (40 new+prev `305–522` + 20 in `1–167` Gate 12 artefacts) |
| Scatterer strict flags **after** Gate 12 veto (`v0.2.1`, `K=2M`) | **3** (3 DR4 `NSS`/`VARI`) | **12** (11 DR4 `VARI`/`NSS` + 1 Gate 10→12/0 edge case) |
| Scatterer **unexplained** after Gate 12 veto (`v0.2.1`) | **0** automated → **0 clean physical** | **1** automated (`1048566482354147072` edge case) → **0 clean physical** |
| Transit dimming ok / dropped / flags | 55,857 / 2,612 / **1,428** (1,152 BLS, 276 aper.) | 249,252 / 11,393 / **5,530** |
| Planet-bar candidates → TESS outcomes | **34** tested: **26** refuted (18 flat + 8 blends), **8** no TESS LC (unverified), **0** surviving | **107** tested: **80** refuted/rejected, **27** no TESS LC (unverified), **0** surviving |
| Astrometric orbit ok / dropped / flags | 55,467 / 3,002 / **4,910** | 247,508 / 13,137 / **22,022** |
| Dyson IR excess ok / dropped / flags | 47,873 / 10,596 / **114** | 207,484 / 53,161 / **459** |
| Unique stars flagged (≥1 method, `v0.2.1`) | **6,331** (124 in ≥2, 0 in 3+) | **27,529** (492 in ≥2, 2 in 3+) |
| Vetting (automated): explained / unexplained | **5,869** / **462** | **25,634** / **1,915** |
| Vetting (post-mirrors + DR3 NSS + `v0.2.1`): explained / unexplained | **5,899** / **432** | **25,722** / **1,807** |
| Clean shortlist (surviving archival & epoch audits) | **29** (14 orbits, 15 IR excess [10 W4-det, 5 W3-only], 0 scatterers, 0 planets) | **60** surviving post-follow-ups (35 orbits, 25 IR excess, 0 scatterers, 0 planets) |

## 2. Scatterer VIM Pipeline (`v0.2.1-gate12-veto`): Pre- vs. Post-Gate-12 Audit

- **Sample:** `55,694` / `58,469` stars analysed (`2,775` dropped with `< 15` hygiene-passing transits). Calibration medians: `al_rms_m1 = 0.0382 mas`, `g_mmag_rms = 2.555 mmag`, `rho_wf_star = -0.0052`.
- **Intermediate tier (`p < 0.01 + mirror veto`):** `255` pre-Gate-12 → **`126` (`49.4%`) automatically removed by Gate 12 veto `v0.2.1`** → `129` surviving (`40` Track A, `90` Track B).
- **Strict preregistered bar BEFORE Gate 12 veto (`v0.2.0`, apples-to-apples `K = 2,000,000`):** **`14` strict flags** (`0` Track A, `14` Track B), of which **`10`** were Gate 12 saturation-boundary artefacts in `G ∈ [11.37, 11.75]` (`63–79%` mixed-gate transits; `6` hit `0/2,000,000` exceedances, `3` hit `p = 2.0e-6`, `1` hit `p = 2.5e-6`), and `1` non-Gate-12 star (`1428036394963105536`, DR4 `VARIABLE` + `non_single_star = 8`, `p = 1.5e-6`) dropped above BH `q = 0.01` (`q = 0.0209`) once Gate 12 BH-rank inflation was removed.
- **Strict preregistered bar AFTER Gate 12 veto (`v0.2.1`, deep slides `K = 50,000 → 2,000,000`):** **`3` strict flags** (`0` Track A, `3` Track B), **all `3/3` explained by Gaia DR4**:
  - `1714798403398927488` (`G=13.53`, `25.95σ`, `q=0.0093`, `RUWE=1.62`): **Explained** — Gaia DR4 `non_single_star = 8` (`phot_variable_flag = POSSIBLE`).
  - `1683921372408265088` (`G=14.93`, `18.81σ`, `q=0.0093`, `RUWE=1.43`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.
  - `1432305038402839040` (`G=12.23`, `12.01σ`, `q=0.0093`, `RUWE=1.18`): **Explained** — Gaia DR4 `VARIABLE` + `non_single_star = 8`.
- **Unexplained scatterers (`v0.2.1`):** **`0` automated, `0` clean physical** in `batch-0406`–`0522` (**`0` clean physical cumulative across `260,645` unique stars**).

## 3. Transit Dimming & Archival TESS Verification (All 34 Planet-Bar Candidates)

- `55,857` stars ok (`2,612` dropped: `2,060` zero hygiene-ok epochs + `552` insufficient epochs), `1,428` FDR flags (`1,152` periodic BLS, `276` aperiodic).
- Automated vetting explained `1,209` (`219` automated unexplained). After VizieR-CfA vetting (`+16` explained) and forensic cuts, `165` clean unexplained `transit_dimming` stars remained, of which **`34`** passed the `interim-33500` planet bar.
- **Archival MAST TESS QLP/SPOC verification across all `34` candidates:**
  - **`18` `refuted_by_tess`:** TESS precision rules out the Gaia BLS ephemeris (`exp_snr = 14.4σ–381.5σ`, `exact_snr = -1.8σ to +2.7σ`). Local BLS peaks `≥ 5.5σ` on all `10` flagged `refuted_by_tess` stars were checked via multi-aperture `LAG/SML` and centroid shifts and confirmed as blends/noise (`LAG/SML = 1.48–2.73`, or `277 ppm` vs `7,940 ppm` expected at `cshift = 4.04σ` for `1466173608608034304`).
  - **`8` `refuted_by_tess_blend`:** Gaia ephemeris refuted and blind/local TESS dips are off-target aperture blends (`LAG/SML = 1.93–2.90`, centroid shifts up to `12.04σ`; includes reclassified `1375735272529042176`, `1382180506612448256`, and `1452774444514365696`).
  - **`8` `no_archival_tess_lc` (unverified):** Faint targets with no QLP/SPOC light curve on MAST. Not claimed as planet candidates.
  - **`0` surviving planet candidates** (cumulative across `260,645` stars: `107` tested, `80` refuted/rejected, `27` no TESS LC unverified, **`0` surviving**).

| `source_id` | TIC | G | T | Gaia P (d) | Depth (ppm) | TESS | Sec | Exp SNR | Exact SNR | Verdict |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| `1614362349824776448` | 158588504 | 13.07 | 12.39 | 0.61545 | 17820 | QLP | 6 | 381.5 | 2.72 | `refuted_by_tess` |
| `1367889879108261248` | 329345155 | 14.43 | 13.66 | 0.88530 | 6820 | none | 0 | — | — | `no_archival_tess_lc` |
| `1466173608608034304` | 166010257 | 11.04 | 10.61 | 1.59489 | 7940 | QLP | 3 | 141.2 | -0.04 | `refuted_by_tess` |
| `1375735272529042176` | 41743601 | 13.58 | 12.94 | 4.66546 | 7280 | QLP | 5 | 29.3 | 2.47 | `refuted_by_tess_blend` |
| `1673995599907861248` | 233168414 | 13.39 | 12.78 | 0.91649 | 4950 | QLP | 6 | 83.7 | 0.16 | `refuted_by_tess` |
| `1610267528004719616` | 313324127 | 14.16 | 13.47 | 0.85517 | 5980 | QLP | 6 | 46.7 | 1.10 | `refuted_by_tess` |
| `1583546543591104000` | 417920302 | 14.00 | 13.27 | 2.63496 | 5700 | QLP | 6 | 35.2 | 0.19 | `refuted_by_tess_blend` |
| `1755461199550868480` | 456629847 | 13.26 | 12.52 | 1.25160 | 5450 | QLP | 2 | 26.8 | 0.50 | `refuted_by_tess` |
| `1683273347742024064` | 148908493 | 14.68 | 13.90 | 2.77543 | 5640 | none | 0 | — | — | `no_archival_tess_lc` |
| `1592018383763111040` | 155915271 | 13.33 | 12.63 | 0.87011 | 4610 | QLP | 6 | 79.4 | 0.22 | `refuted_by_tess` |
| `1368030169920160512` | 313592052 | 12.88 | 12.31 | 0.71923 | 4230 | QLP | 6 | 14.7 | -0.46 | `refuted_by_tess` |
| `1382180506612448256` | 229669089 | 14.09 | 13.43 | 6.26202 | 6400 | QLP | 6 | 20.3 | -0.11 | `refuted_by_tess_blend` |
| `1391023500677065856` | 116439551 | 14.39 | 13.62 | 1.62274 | 6730 | none | 0 | — | — | `no_archival_tess_lc` |
| `1656020405860045568` | 441788636 | 14.16 | 13.46 | 2.54529 | 6840 | QLP | 6 | 39.1 | 1.02 | `refuted_by_tess` |
| `1429558015975805056` | 207462618 | 14.13 | 13.37 | 1.16786 | 4290 | QLP | 6 | 25.2 | 1.22 | `refuted_by_tess_blend` |
| `1577314786563150976` | 417934076 | 14.00 | 13.29 | 1.38861 | 4850 | QLP | 6 | 42.5 | -1.03 | `refuted_by_tess` |
| `1390137156866073344` | 321552932 | 13.13 | 12.50 | 1.73910 | 4860 | QLP | 6 | 56.2 | -4.45 | `refuted_by_tess_blend` |
| `1452774444514365696` | 28171538 | 13.39 | 12.74 | 4.20516 | 4470 | QLP | 3 | 14.4 | -0.52 | `refuted_by_tess_blend` |
| `1490216663731496448` | 116283137 | 10.63 | 9.90 | 4.20516 | 5640 | QLP | 4 | 165.9 | -1.73 | `refuted_by_tess_blend` |
| `1439755844589498624` | 219801756 | 12.50 | 11.87 | 3.13301 | 4780 | QLP | 6 | 76.8 | -0.24 | `refuted_by_tess` |
| `1469633840419508352` | 330802385 | 14.79 | 14.01 | 2.25479 | 4200 | none | 0 | — | — | `no_archival_tess_lc` |
| `1573392072672530816` | 55748665 | 14.13 | 13.43 | 0.91649 | 4340 | QLP | 6 | 35.9 | 0.01 | `refuted_by_tess_blend` |
| `1411068452348843520` | 162616187 | 12.08 | 11.47 | 1.54061 | 5020 | QLP | 6 | 119.2 | -1.23 | `refuted_by_tess` |
| `1729035502727685248` | 160143251 | 14.74 | 13.96 | 1.86380 | 4950 | none | 0 | — | — | `no_archival_tess_lc` |
| `1487595737248500608` | 27490144 | 13.66 | 13.08 | 3.92380 | 4480 | QLP | 4 | 16.3 | 1.42 | `refuted_by_tess` |
| `1744299060582933376` | 283718466 | 13.63 | 12.90 | 3.18773 | 5250 | QLP | 2 | 19.3 | 1.28 | `refuted_by_tess` |
| `1461062357007315072` | 219030045 | 14.89 | 14.13 | 8.85300 | 5440 | none | 0 | — | — | `no_archival_tess_lc` |
| `1738454224272096128` | 270027780 | 12.28 | 11.59 | 4.42933 | 5250 | QLP | 2 | 47.0 | -0.48 | `refuted_by_tess` |
| `1513202396690385536` | 441657946 | 12.27 | 11.80 | 2.25479 | 4770 | QLP | 6 | 93.4 | 0.24 | `refuted_by_tess` |
| `1779339327928909184` | 258040524 | 14.51 | 13.72 | 2.17805 | 4190 | none | 0 | — | — | `no_archival_tess_lc` |
| `1719012870124239360` | 446168733 | 13.12 | 12.54 | 1.70925 | 5190 | QLP | 6 | 71.0 | 0.42 | `refuted_by_tess` |
| `1386429500578185600` | 219473290 | 14.80 | 14.02 | 5.00000 | 5490 | none | 0 | — | — | `no_archival_tess_lc` |
| `1465740568528429312` | 330799225 | 12.38 | 11.90 | 1.23012 | 4740 | QLP | 2 | 64.6 | -0.22 | `refuted_by_tess` |
| `1380165411036051840` | 24076702 | 14.10 | 13.42 | 1.62274 | 4320 | QLP | 3 | 16.4 | -1.79 | `refuted_by_tess` |

## 4. Clean New Shortlist (29 Candidates: 14 Astrometric Orbits + 15 IR Excess)

After removing `2` Gaia DR3 NSS binaries caught by exact string-ID DR3 cone match (`1705625147824786816`: `SB1` `P=24.73 d` + `Acceleration7`, `DR3 RUWE=1.96`; `1581897344869206656`: `SB2C` `P=71.33 d`), `2` uncatalogued high-DR3-RUWE binaries with NULL DR4 `ruwe` (`1726687701803351296` `DR3 RUWE=1.99`, `1369474580305372160` `DR3 RUWE=2.74`), `1` single-visit astrometric outlier (`1781066729415607424`, `max_visit_chi2=0.602`), `19` NED-catalogued background galaxies in the WISE beam, `1` uncatalogued Pan-STARRS DR2 extended galaxy (`1708895095406402048`, `psf-kron=0.65` at `7.8"`), and `12` WISE/Pan-STARRS/Gaia blends, **`29` clean new candidates** survive:

### 4a. Clean Low-RUWE Uncatalogued Astrometric Orbits (14 Candidates)

| `source_id` | G | Dist (pc) | Sig (σ) | P (d) | e | `a0` (AU) | DR4 / DR3 RUWE | `RV_rgof` | dPM (σ) | AL RMS Drop | Max Visit χ² |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `1486022542267636864` | 14.36 | 248.8 | 10.32 | 168.92 | 0.60 | 0.0420 | 1.12 / 1.14 | — | 2.87 | -46.4% | 0.131 |
| `1421238110271856896` | 12.46 | 249.7 | 9.39 | 15.77 | 0.81 | 0.0884 | 1.22 / 1.22 | 21.01 | 4.66 | -55.2% | 0.190 |
| `1493413764370839552` | 12.29 | 247.1 | 8.02 | 94.63 | 0.49 | 0.0434 | 1.10 / 1.03 | 7.43 | 8.23 | -42.6% | 0.252 |
| `1685059126424327168` | 13.79 | 248.6 | 7.48 | 18.22 | 0.32 | 0.0341 | 1.10 / 1.09 | — | 1.76 | -48.0% | 0.119 |
| `1542945496191136896` | 10.99 | 209.6 | 7.31 | 555.91 | 0.78 | 0.0396 | 1.07 / 1.23 | 5.15 | 1.28 | -24.3% | 0.208 |
| `1440675624721207040` | 14.36 | 307.5 | 6.68 | 81.33 | 0.74 | 0.0746 | 1.09 / 1.08 | — | 1.76 | -42.0% | 0.240 |
| `1412948518449212800` | 10.61 | 252.2 | 6.25 | 781.49 | 0.29 | 0.0210 | 1.06 / 1.09 | -0.50 | 2.05 | -40.6% | 0.138 |
| `1374768080254036992` | 11.79 | 218.2 | 6.03 | 1067.09 | 0.83 | 0.0204 | 1.02 / 0.91 | -1.35 | 3.33 | -25.2% | 0.130 |
| `1496950176019564416` | 12.26 | 269.6 | 5.48 | 745.29 | 0.60 | 0.0168 | 1.00 / 1.01 | 4.23 | 5.03 | -19.1% | 0.120 |
| `1697416675048118400` | 14.25 | 283.8 | 5.19 | 19.12 | 0.58 | 0.0601 | 1.09 / 1.11 | — | 2.80 | -35.7% | 0.202 |
| `1372104341536789376` | 10.68 | 219.4 | 5.18 | 752.51 | 0.26 | 0.0116 | 1.00 / 0.93 | 0.36 | 5.97 | -28.5% | 0.181 |
| `1756336582604314240` | 10.96 | 315.6 | 5.12 | 405.29 | 0.58 | 0.0573 | 1.37 / 1.39 | 1.23 | 2.68 | -61.8% | 0.254 |
| `1637681131728566400` | 10.56 | 274.9 | 5.06 | 57.71 | 0.63 | 0.0299 | 1.05 / 1.07 | 39.72 | 3.09 | -16.7% | 0.236 |
| `1411023273589410944` | 10.40 | 159.1 | 5.01 | 603.25 | 0.56 | 0.0167 | 1.07 / 1.22 | 0.06 | 5.93 | -33.8% | 0.116 |

### 4b. Clean Unblended Dyson / IR-Excess Candidates (15 Candidates: 10 W4-Detected + 5 W3-Only — No Technosignature Claim)

| `source_id` | AllWISE | G | Dist (pc) | b (°) | Sig (σ) | `ph_qual` | `z_W1-W3` | `z_W1-W4` | T (K) | `γ_IR` | dPM (σ) |
|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `1365513628322032128` | `J172240.62+480434.0` | 14.74 | 290.0 | 34.3 | 14.39 | `AAAC` | 14.10 | 2.86 | 450 | 0.0097 | 1.16 |
| `1649297854328638208` | `J165343.56+700130.6` | 14.66 | 286.8 | 35.3 | 7.84 | `AAAC` | 7.48 | 2.34 | 340 | 0.0037 | 1.49 |
| `1690616294413761792` | `J122100.67+730043.0` | 11.54 | 280.2 | 43.9 | 7.67 | `AAAB` | 6.85 | 3.46 | 230 | 0.0010 | 5.50 |
| `1378105544720866688` | `J160754.15+355452.2` | 13.61 | 319.5 | 47.7 | 6.92 | `AAAU` | 6.92 | — | 110 | 0.0440 | — |
| `1399646901654172672` | `J160131.32+474641.9` | 13.73 | 315.8 | 47.9 | 6.35 | `AAAU` | 6.35 | — | 110 | 0.0466 | 0.32 |
| `1728845768252356224` | `J145836.28+872751.1` | 13.69 | 202.1 | 29.3 | 6.16 | `AAAC` | 6.03 | 1.24 | 600 | 0.0043 | — |
| `1734996779895201920` | `J205402.37+053922.1` | 14.96 | 277.7 | -24.0 | 6.11 | `AABU` | 6.11 | — | 110 | 0.1348 | — |
| `1718903331278722304` | `J133559.80+810408.9` | 14.05 | 303.1 | 35.9 | 6.10 | `AAAC` | 5.60 | 2.43 | 270 | 0.0024 | 1.20 |
| `1665704182722509440` | `J132444.70+640029.8` | 13.49 | 268.6 | 52.7 | 5.65 | `AAAC` | 4.70 | 3.13 | 220 | 0.0022 | — |
| `1674328339613900672` | `J135857.39+685657.2` | 12.94 | 316.0 | 47.0 | 5.46 | `AAAU` | 5.46 | — | 100 | 0.0592 | — |
| `1712706208866201856` | `J133549.43+750430.5` | 13.08 | 272.1 | 41.7 | 5.43 | `AAAU` | 5.43 | — | 100 | 0.0668 | 1.21 |
| `1436118423901809152` | `J174514.72+610149.8` | 14.68 | 300.1 | 31.4 | 5.36 | `AAAB` | 4.43 | 3.01 | 230 | 0.0025 | 1.51 |
| `1392357483159401472` | `J152039.15+413818.2` | 13.84 | 192.1 | 56.3 | 5.26 | `AAAB` | 1.32 | 5.09 | 120 | 0.0060 | 0.72 |
| `1502699487961531136` | `J135916.06+445432.1` | 12.99 | 238.7 | 67.6 | 5.11 | `AAAB` | 3.97 | 3.21 | 200 | 0.0016 | 2.56 |
| `1569404831194067200` | `J123453.02+532329.3` | 11.57 | 251.9 | 63.6 | 5.08 | `AAAB` | 4.30 | 2.71 | 210 | 0.0008 | 5.56 |

## 5. Databases Reached vs. Degraded / Unreachable

- **Reached (live HTTP 200):** ESA Gaia DR4 TAP (`6/6` tables + `dr3_neighbourhood`), Gaia DR3 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_vim_fl` via exact string-ID 2" cone match), NASA Exoplanet Archive, TESS TOI, Kepler KOI, K2, ExoFOP CTOI, MAST TIC / TESS QLP & SPOC / Pan-STARRS DR2 (incl. Kron-PSF extendedness `<12"`), IRSA AllWISE (`allwise_p3as_psd`), **Caltech IPAC NED TAP** (`objdir`, fixed `prefphytype` column — caught `19` background galaxies inside the WISE beam), **Harvard CfA VizieR mirror** (`vizier.cfa.harvard.edu`: `462/462` across VSX, ASAS-SN, ZTF, SB9, WDS — explaining `28` stars — plus SDSS DR16 / GLADE / HyperLEDA on clean IR-excess stars).
- **Unreachable / degraded:** CDS Strasbourg primary SIMBAD TAP (HTTP 404 — ongoing cybersecurity incident), CDS Strasbourg primary VizieR (timeouts), Harvard CfA SIMBAD mirror (`simbad.harvard.edu` — read timeout on health probe), NASA ADS (`ADS_API_TOKEN` not set).

## 6. Cumulative Clean Shortlist Reconciliation (260,645 Unique Stars)

- **`interim-83500` (`1–167`, post-`followup-9`):** `5` surviving (`4` orbits + `1` IR excess; `4` of original `9` refuted as blends/artefacts).
- **`interim-151786` (`168–304`, post-`followup-13`):** `12` surviving (`8` orbits [7 Tier 1–2 + 1 real binary with aliased period] + `4` IR excess; `1` of original `13` compromised by an `8.64"` SDSS galaxy).
- **`interim-200000` (`305–405`):** `14` surviving (`9` low-RUWE orbits + `5` unblended IR excess; `0` scatterers, `0` surviving planets).
- **`interim-260000` (`406–522`, new):** **`29`** surviving (`14` low-RUWE orbits + `15` unblended IR excess [`10` W4-detected, `5` W3-only]; `0` scatterers, `0` surviving planets).
- **Cumulative surviving clean shortlist (`batch-0001`–`batch-0522`):** **`60` candidates** (**`35`** uncatalogued astrometric orbits + **`25`** clean unblended Dyson IR-excess candidates, **`0` scatterers**, **`0` surviving planets**; `59` strictly Tier 1–2 excluding aliased-period orbit `843677472680850432`).

*(Note on `interim-260000` software fix: fixed `float64` truncation of 19-digit `source_id`/`dr3_source_id` in `scripts/verify_shortlist_new58k.py` `_tap_csv` and fixed NED TAP `pretype` → `prefphytype`.)*
