# Deep Multi-Archive Follow-Up of the 13 Clean New Candidates (`interim-151786 / followup-13`)

**Date:** 18 December 2026  
**Scope:** All 13 clean new candidates from `interim-151786` (`batch-0168`–`batch-0304`, `68,453` new stars): **8 uncatalogued astrometric orbits** and **5 clean unblended Dyson IR-excess candidates**.  
**Epistemic & Wording Policy:** *No technosignature claim is made. Candidates are not discoveries. "Uncatalogued" means uncatalogued in the databases that could be reached (with archive cutoffs and maintenance windows noted explicitly below).*

---

## 1. Archive Reachability Summary

| Archive / Service | Status | Notes |
|---|---|---|
| **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu`) | **OK (13/13)** | Live `60"` cone + cached `6"` cone HTTP 200; **data ingested to `2026-10-14`** (post-October catalogue entries may still appear uncatalogued). Found `8.64"` galaxy `SDSS J114011.57+563132.7` near `844901091682648320`. |
| **CDS Strasbourg primary SIMBAD / VizieR** | **Degraded / Unreachable** | Primary SIMBAD TAP HTTP 404 & VizieR timeouts due to ongoing CDS Strasbourg cybersecurity incident. |
| **ESA Gaia DR4 & DR3 TAP** (`nss_*`, `vari_*`, `RV_rgof`, `dPM`, `60"` nb) | **Pre-maintenance 08:08–08:09 UTC live cache** | All 13 stars verified across 10 DR4/DR3 `nss_*`/`vari_*` tables (`0/13` in any NSS table; `846077294245906688` in `vari_summary` without class), `RV_rgof`, `AEN`, `DR4–DR3 dPM`, and `60"` neighbors at 08:08–08:09 UTC prior to ESA's scheduled 09:00–11:00 UTC (10:00–12:00 CET) maintenance window. |
| **IRSA AllWISE (`15"` cone + 2MASS JHK)** | **OK (13/13)** | Full W1–W4 photometry, `ext_flg`, `nb`, `ph_qual`, `cc_flags`, 2MASS `JHK`. |
| **IRSA NEOWISE-R multi-epoch (`10 yr` W1/W2 + PM drift)** | **OK (13/13)** | `280–509` epochs per IR-excess star over `~9.96 yr`; tests W1/W2 variability & co-moving proper-motion drift. |
| **MAST Pan-STARRS DR2 (`15"` cone)** | **OK (13/13)** | `g, r, i, z, y` PSF & Kron magnitudes (`psf − kron` extendedness) + optical neighbor audit. |
| **MAST TIC v8 + Archival TESS QLP/SPOC** | **OK (13/13 TIC; 11/13 TESS LCs)** | `11/13` have archival QLP light curves (`2–4` sectors); `670041359471343616` (`G=14.76`) & `844901091682648320` (`G=14.53`) are fainter than QLP's `T=13.5` primary cutoff. |
| **NASA Exoplanet Archive & TESS TOI** | **OK (13/13, 0 matches)** | Checked `pscomppars` (`15"`) and `toi` (`13` TICs); `0` matches. ExoFOP CTOI CSV download timed out. |
| **Hipparcos-Gaia (Hipparcos-2 / HGCA)** | **OK (0/13 in Hipparcos)** | All 13 stars are fainter than Hipparcos completeness (`G = 10.87–14.76`); **Gaia DR4–DR3 proper-motion anomaly (`dPM`)** evaluated for all 13 instead. |

---

## 2. Ranked Summary Table (All 13 Candidates)

| Rank | `source_id` (Method) | `d` (pc) / `G` | Signal Numbers | Companion Mass / IR Physics | Verdict | Settling Observation |
|---:|---|---:|---|---|---|---|
| **1** | `880706378604221056` (astrometric_orbit) | 93.7 / 11.54 | 11.24σ; P=1599.4d (2D-LS=2013.3d), a0=0.461AU, AL -79.2% | M1≈0.68 M☉; M2_dark=0.153 M☉ (160 M_Jup, K1=3.4 km/s) or MS 0.16–0.51 M☉ (a≈2.5 AU ≈ 27 mas) | Strongest uncatalogued astrometric + spectroscopic binary (triple confirmation: AL -79.2%, RV_rgof=23.4, dPM=25.0σ) | 4–6 optical RV epochs over 1–2 yr + AO/speckle imaging (27 mas binary is directly resolvable). |
| **2** | `858331488776414592` (astrometric_orbit) | 218.3 / 10.87 | 9.18σ; P=147.7d (2D-LS=148.2d), a0=0.035AU, AL -39.5% | M1≈1.04 M☉; M2_dark=0.069 M☉ (72.4 M_Jup BD boundary, K1=3.4 km/s) or equal-mass MS 0.96 M☉ (binary ridge) | Cleanest multi-cycle binary (12.5 full orbits, exact 2D-LS match P=147.7 d, RV_rgof=12.3, dPM=6.3σ, 0 neighbors <15") | 5–6 high-resolution optical spectra over 3–5 months (separates SB2 equal-mass MS binary from SB1 72 M_Jup BD). |
| **3** | `846077294245906688` (astrometric_orbit) | 193.1 / 12.88 | 9.11σ; P=457.2d (2D-LS=452.6d), a0=0.361AU, AL -61.0% | M1≈0.97 M☉; M2_dark=0.380 M☉ (398 M_Jup, K1 sin i=8.9 km/s), MS solutions=[] (a0 > max_a0_MS=0.332 AU -> dark WD candidate) | 3.94 full orbits (exact 2D-LS P=457.2 d, AL -61.0%, dPM=10.9σ), single-star MS CMD, NO MS solution fits a0=0.361 AU; quiet RV (rgof=1.02 -> face-on i<15° or <6" visual neighbor) | AO/speckle imaging (check the <6" Gaia neighbor) + 4–6 optical RV epochs (σ < 0.2 km/s) over 6–12 months. |
| **4** | `559607751609306112` (astrometric_orbit) | 295.4 / 13.13 | 8.39σ; P=1853.4d (2D-LS=2500.0d), a0=0.046AU, AL -50.9% | M1≈0.92 M☉; M2_dark=0.0149 M☉ (15.6 M_Jup super-Jupiter/BD, K1=0.31 km/s) or equal-mass MS 0.90 M☉ | Isolated fgk_ms star with 15.7σ DR4–DR3 dPM, AL -50.9%, RUWE=1.17; small photocenter a0=0.046 AU allows a 15.6 M_Jup substellar companion or near-equal-mass binary | 4–6 precise optical RV epochs (σ < 0.05 km/s) over 1–2 yr + AO/speckle imaging (~10 mas). |
| **5** | `634754045605308800` (dyson_ir_excess) | 264.3 / 13.97 | 8.71σ; W3 exc=1.10mJy (5.9σ), ph=AAAC, T=202K, L_IR/L*=0.0068 | T_dust≈202 K, L_IR/L*≈0.0068, R_dust≈0.79 AU (warm debris disk vs faint r>21 background dusty galaxy in 6.5" W3 beam) | Strongest completely isolated IR excess (W3 5.88σ = 1.23× photosphere + W4 2.15σ, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.05σ rules out companion) | High-resolution 10–12 μm imaging (N-band AO / JWST MIRI) + unWISE W3/W4 centroid check. |
| **6** | `604378383324816256` (astrometric_orbit) | 288.7 / 11.92 | 7.88σ; P=1912.0d (2D-LS=2500.0d), a0=0.304AU, AL -82.9% | M1≈0.96 M☉; M2_dark=0.105 M☉ (110 M_Jup, K1=1.94 km/s) or MS 0.11–0.84 M☉ | Strongest DR4–DR3 PM anomaly in set (34.3σ, AL -82.9%, P~5–7+ yr); 1 Gaia neighbor <6" (contratio=1.04) | AO/speckle imaging (separate <6" visual neighbor from ~11 mas inner orbit) + 4–5 RV epochs over 1–2 yr. |
| **7** | `670041359471343616` (astrometric_orbit) | 316.2 / 14.76 | 6.11σ; P=68.4d (2D-LS=68.3d), a0=0.108AU, AL -43.1% | M1≈0.69 M☉; M2_dark=0.337 M☉ (353 M_Jup, K1 sin i=24.8 km/s), MS solutions=[] (a0 > max_a0_MS=0.084 AU) | 26.7 full orbits (exact 2D-LS P=68.44 d, AL -43.1%, RUWE=1.17, dPM=2.35σ, 0 neighbors <6"), NO MS solution fits a0=0.108 AU -> dark WD binary candidate | 4–5 optical RV epochs over 2–4 months (K1 ≈ 25 km/s easily measured even at G=14.8). |
| **8** | `813301986493904128` (dyson_ir_excess) | 315.5 / 13.72 | 5.09σ; W3 exc=0.38mJy (2.6σ), ph=AABB, T=141K, L_IR/L*=0.0076 | T_dust≈141 K, L_IR/L*≈0.0076, R_dust≈2.05 AU (cool debris disk vs faint background dusty galaxy) | Best dual-band W3+W4 isolated IR excess (ph_qual=AABB, W3 2.6σ + W4 3.95σ, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.21σ) | High-resolution 10–20 μm imaging (JWST MIRI / ground N-band AO) + unWISE W3/W4 centroid check. |
| **9** | `737237080593304704` (astrometric_orbit) | 289.8 / 13.19 | 6.42σ; P=25.9d (2D-LS=25.9d), a0=0.031AU, AL -42.9% | M1≈0.87 M☉; M2_dark=0.186 M☉ (195 M_Jup, K1 sin i=13.1 km/s) or MS 0.19–0.66 M☉ | 70.6 full orbits (exact 2D-LS P=25.93 d, AL -42.9%, RUWE=1.09, 0 neighbors <15", quiet TESS contratio=0.007) | 4–5 optical RV epochs over 1–2 months (K1 ≈ 13 km/s settles orbit in ~3 weeks). |
| **10** | `863113745882193280` (dyson_ir_excess) | 282.9 / 13.64 | 5.61σ; W3 exc=0.41mJy (3.6σ), ph=AAAC, T=168K, L_IR/L*=0.0039 | T_dust≈168 K, L_IR/L*≈0.0039, R_dust≈1.30 AU (debris disk vs faint background dusty galaxy) | Isolated high-latitude (b=+52.6°) IR excess (W3 3.59σ + W4 2.60σ, AAAC, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=0.92σ) | High-resolution 10–12 μm imaging + unWISE W3/W4 centroid check. |
| **11** | `568956864618940800` (dyson_ir_excess) | 293.1 / 13.40 | 5.05σ; W3 exc=0.48mJy (3.7σ), ph=AAAC, T=184K, L_IR/L*=0.0024 | T_dust≈184 K, L_IR/L*≈0.0024, R_dust≈1.46 AU (warm debris disk vs variable background AGN) | Isolated IR excess (W3 3.71σ + W4 2.01σ, AAAC, 0 neighbors <6", NEOWISE-R co-moving, dPM=0.17σ), mild NEOWISE W2 scatter (χ²=4.5) | High-resolution 10–12 μm imaging + epoch-level NEOWISE W2 variability inspection. |
| **12** | `843677472680850432` (astrometric_orbit) | 303.0 / 11.21 | 5.09σ; P=28.6d (2D-LS=325.2d), a0=0.490AU, AL -26.8% | M1≈1.05 M☉; at 2D-LS P=325 d: M2_dark=0.264 M☉ (277 M_Jup, K1=6.8 km/s) or MS 0.28–0.75 M☉ | Real binary (dPM=7.94σ, binary ridge), but pipeline P=28.55 d is an alias (implies unphysical 21 M☉ & K1=263 km/s vs RV_rgof=-0.47); 2D-LS peak at P=325 d gives physical binary + <6" neighbor | AO/speckle imaging (check <6" neighbor) + 4–5 RV epochs over 6–12 months to lock true period. |
| **13** | `844901091682648320` (dyson_ir_excess) | 287.1 / 14.53 | 11.54σ; W3 exc=1.22mJy (9.0σ), ph=AAAU, T=210K, L_IR/L*=0.0092 | Apparent W3=1.22 mJy (8.96σ, T≈210 K), but 8.64" galaxy sits directly in 6.5" W3 beam wings | Likely W3 PSF-wing contamination from catalogued z=0.113 galaxy SDSS J114011.57+563132.7 (cz=33,770 km/s) at 8.64" (found by 60" Harvard CfA SIMBAD cone); W4 upper limit (AAAU) | 10–12 μm imaging or unWISE W3 cutout to verify W3 centroid shift toward SDSS J114011.57+563132.7. |

---

## 3. Candidate-by-Candidate Deep Dossiers

### Rank 1: `880706378604221056` — TYC 2467-136-1 (`astrometric_orbit`)
- **Tier:** Tier 1 — High-Confidence Uncatalogued Binary
- **Coordinates & Distance:** `RA = 118.72276°`, `Dec = +31.60720°` (`b = +26.5°`), **`d = 93.7 pc`**, `G = 11.54`, `BP − RP = 1.47`, CMD band `binary_ridge_075`.
- **Signal:** 11.24σ; P=1599.4d (2D-LS=2013.3d), a0=0.461AU, AL -79.2%.
- **Physical Interpretation:** M1≈0.68 M☉; M2_dark=0.153 M☉ (160 M_Jup, K1=3.4 km/s) or MS 0.16–0.51 M☉ (a≈2.5 AU ≈ 27 mas).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'TYC 2467-136-1', 'otype': '*', 'sp_type': '', 'nbref': 0, 'rvz_radvel': 39.71, 'sep_arcsec': 0.09}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = 23.42`, `DR4–DR3 dPM = 24.99σ`, `Gaia nb <6" = 0`, `<15" = 1`); TESS: `ok` (`4` sectors, `CDPP = 358.0 ppm`, `contratio = 0.05876817`); NEOWISE-R: `259` epochs over `9.42 yr` (`W1 χ² = 2.2`, `W2 χ² = 1.31`, `PM_NW = (-11.6, -34.51)` vs. `PM_Gaia = (-11.8, -34.5) mas/yr`).
- **Assessment:** Strongest uncatalogued astrometric + spectroscopic binary (triple confirmation: AL -79.2%, RV_rgof=23.4, dPM=25.0σ).
- **Settling Observation:** 4–6 optical RV epochs over 1–2 yr + AO/speckle imaging (27 mas binary is directly resolvable).
- **Diagnostic Plot:** `plots/orbit_880706378604221056.png`

### Rank 2: `858331488776414592` — TYC 3831-284-1 (`astrometric_orbit`)
- **Tier:** Tier 1 — High-Confidence Uncatalogued Binary
- **Coordinates & Distance:** `RA = 172.92055°`, `Dec = +59.28289°` (`b = +55.0°`), **`d = 218.3 pc`**, `G = 10.87`, `BP − RP = 0.82`, CMD band `binary_ridge_075`.
- **Signal:** 9.18σ; P=147.7d (2D-LS=148.2d), a0=0.035AU, AL -39.5%.
- **Physical Interpretation:** M1≈1.04 M☉; M2_dark=0.069 M☉ (72.4 M_Jup BD boundary, K1=3.4 km/s) or equal-mass MS 0.96 M☉ (binary ridge).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'TYC 3831-284-1', 'otype': '*', 'sp_type': '', 'nbref': 1, 'rvz_radvel': -47.93, 'sep_arcsec': 0.02}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = 12.3`, `DR4–DR3 dPM = 6.31σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`4` sectors, `CDPP = 272.0 ppm`, `contratio = 0.00152077922`); NEOWISE-R: `372` epochs over `9.96 yr` (`W1 χ² = 1.32`, `W2 χ² = 0.97`, `PM_NW = (2.71, 13.13)` vs. `PM_Gaia = (4.3, 9.5) mas/yr`).
- **Assessment:** Cleanest multi-cycle binary (12.5 full orbits, exact 2D-LS match P=147.7 d, RV_rgof=12.3, dPM=6.3σ, 0 neighbors <15").
- **Settling Observation:** 5–6 high-resolution optical spectra over 3–5 months (separates SB2 equal-mass MS binary from SB1 72 M_Jup BD).
- **Diagnostic Plot:** `plots/orbit_858331488776414592.png`

### Rank 3: `846077294245906688` — Gaia DR4 846077294245906688 (`astrometric_orbit`)
- **Tier:** Tier 1 — Intriguing Compact/WD Binary Candidate
- **Coordinates & Distance:** `RA = 174.61065°`, `Dec = +58.44288°` (`b = +56.2°`), **`d = 193.1 pc`**, `G = 12.88`, `BP − RP = 1.22`, CMD band `fgk_ms`.
- **Signal:** 9.11σ; P=457.2d (2D-LS=452.6d), a0=0.361AU, AL -61.0%.
- **Physical Interpretation:** M1≈0.97 M☉; M2_dark=0.380 M☉ (398 M_Jup, K1 sin i=8.9 km/s), MS solutions=[] (a0 > max_a0_MS=0.332 AU -> dark WD candidate).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'SDSS J113828.96+582552.3', 'otype': 'QSO', 'sp_type': '', 'nbref': 3, 'rvz_radvel': 143068.86, 'sep_arcsec': 45.86}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = 1.02`, `DR4–DR3 dPM = 10.89σ`, `Gaia nb <6" = 1`, `<15" = 2`); TESS: `ok` (`4` sectors, `CDPP = 992.0 ppm`, `contratio = 0.5279566`); NEOWISE-R: `389` epochs over `9.96 yr` (`W1 χ² = 1.42`, `W2 χ² = 1.49`, `PM_NW = (-16.78, 8.38)` vs. `PM_Gaia = (-16.7, 7.8) mas/yr`).
- **Assessment:** 3.94 full orbits (exact 2D-LS P=457.2 d, AL -61.0%, dPM=10.9σ), single-star MS CMD, NO MS solution fits a0=0.361 AU; quiet RV (rgof=1.02 -> face-on i<15° or <6" visual neighbor).
- **Settling Observation:** AO/speckle imaging (check the <6" Gaia neighbor) + 4–6 optical RV epochs (σ < 0.2 km/s) over 6–12 months.
- **Diagnostic Plot:** `plots/orbit_846077294245906688.png`

### Rank 4: `559607751609306112` — Gaia DR4 559607751609306112 (`astrometric_orbit`)
- **Tier:** Tier 1 — Substellar / Long-P Binary Candidate
- **Coordinates & Distance:** `RA = 25.02558°`, `Dec = +74.27315°` (`b = +11.7°`), **`d = 295.4 pc`**, `G = 13.13`, `BP − RP = 1.08`, CMD band `fgk_ms`.
- **Signal:** 8.39σ; P=1853.4d (2D-LS=2500.0d), a0=0.046AU, AL -50.9%.
- **Physical Interpretation:** M1≈0.92 M☉; M2_dark=0.0149 M☉ (15.6 M_Jup super-Jupiter/BD, K1=0.31 km/s) or equal-mass MS 0.90 M☉.
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 15.66σ`, `Gaia nb <6" = 0`, `<15" = 2`); TESS: `ok` (`4` sectors, `CDPP = 1130.0 ppm`, `contratio = 0.03854049`); NEOWISE-R: `432` epochs over `9.95 yr` (`W1 χ² = 1.44`, `W2 χ² = 2.23`, `PM_NW = (6.28, -33.3)` vs. `PM_Gaia = (6.0, -30.4) mas/yr`).
- **Assessment:** Isolated fgk_ms star with 15.7σ DR4–DR3 dPM, AL -50.9%, RUWE=1.17; small photocenter a0=0.046 AU allows a 15.6 M_Jup substellar companion or near-equal-mass binary.
- **Settling Observation:** 4–6 precise optical RV epochs (σ < 0.05 km/s) over 1–2 yr + AO/speckle imaging (~10 mas).
- **Diagnostic Plot:** `plots/orbit_559607751609306112.png`

### Rank 5: `634754045605308800` — AllWISE J093043.81+203147.8 (`dyson_ir_excess`)
- **Tier:** Tier 1 — Cleanest Unblended IR-Excess Candidate
- **Coordinates & Distance:** `RA = 142.68250°`, `Dec = +20.52988°` (`b = +43.9°`), **`d = 264.3 pc`**, `G = 13.97`, `BP − RP = 1.33`, CMD band `fgk_ms`.
- **Signal:** 8.71σ; W3 exc=1.10mJy (5.9σ), ph=AAAC, T=202K, L_IR/L*=0.0068.
- **Physical Interpretation:** T_dust≈202 K, L_IR/L*≈0.0068, R_dust≈0.79 AU (warm debris disk vs faint r>21 background dusty galaxy in 6.5" W3 beam).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 1.05σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`3` sectors, `CDPP = 2152.0 ppm`, `contratio = None`); NEOWISE-R: `280` epochs over `9.96 yr` (`W1 χ² = 1.09`, `W2 χ² = 1.59`, `PM_NW = (-24.78, -44.96)` vs. `PM_Gaia = (-26.0, -44.7) mas/yr`).
- **Assessment:** Strongest completely isolated IR excess (W3 5.88σ = 1.23× photosphere + W4 2.15σ, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.05σ rules out companion).
- **Settling Observation:** High-resolution 10–12 μm imaging (N-band AO / JWST MIRI) + unWISE W3/W4 centroid check.
- **Diagnostic Plot:** `plots/dyson_634754045605308800.png`

### Rank 6: `604378383324816256` — Gaia DR4 604378383324816256 (`astrometric_orbit`)
- **Tier:** Tier 2 — Solid Long-Period Binary
- **Coordinates & Distance:** `RA = 136.26684°`, `Dec = +12.11731°` (`b = +35.1°`), **`d = 288.7 pc`**, `G = 11.92`, `BP − RP = 0.82`, CMD band `fgk_ms`.
- **Signal:** 7.88σ; P=1912.0d (2D-LS=2500.0d), a0=0.304AU, AL -82.9%.
- **Physical Interpretation:** M1≈0.96 M☉; M2_dark=0.105 M☉ (110 M_Jup, K1=1.94 km/s) or MS 0.11–0.84 M☉.
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = 1.9`, `DR4–DR3 dPM = 34.34σ`, `Gaia nb <6" = 1`, `<15" = 1`); TESS: `ok` (`4` sectors, `CDPP = 550.0 ppm`, `contratio = 1.0377425`); NEOWISE-R: `276` epochs over `9.96 yr` (`W1 χ² = 1.01`, `W2 χ² = 1.54`, `PM_NW = (49.98, -11.85)` vs. `PM_Gaia = (51.0, -12.0) mas/yr`).
- **Assessment:** Strongest DR4–DR3 PM anomaly in set (34.3σ, AL -82.9%, P~5–7+ yr); 1 Gaia neighbor <6" (contratio=1.04).
- **Settling Observation:** AO/speckle imaging (separate <6" visual neighbor from ~11 mas inner orbit) + 4–5 RV epochs over 1–2 yr.
- **Diagnostic Plot:** `plots/orbit_604378383324816256.png`

### Rank 7: `670041359471343616` — Gaia DR4 670041359471343616 (`astrometric_orbit`)
- **Tier:** Tier 2 — Multi-Cycle Dark/WD Binary Candidate
- **Coordinates & Distance:** `RA = 119.29148°`, `Dec = +19.21564°` (`b = +22.8°`), **`d = 316.2 pc`**, `G = 14.76`, `BP − RP = 1.45`, CMD band `fgk_ms`.
- **Signal:** 6.11σ; P=68.4d (2D-LS=68.3d), a0=0.108AU, AL -43.1%.
- **Physical Interpretation:** M1≈0.69 M☉; M2_dark=0.337 M☉ (353 M_Jup, K1 sin i=24.8 km/s), MS solutions=[] (a0 > max_a0_MS=0.084 AU).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 2.35σ`, `Gaia nb <6" = 0`, `<15" = 1`); TESS: `no_tess_lc` (`0` sectors, `CDPP = None ppm`, `contratio = None`); NEOWISE-R: `259` epochs over `9.42 yr` (`W1 χ² = 1.34`, `W2 χ² = 1.44`, `PM_NW = (-4.36, -23.0)` vs. `PM_Gaia = (-5.0, -28.8) mas/yr`).
- **Assessment:** 26.7 full orbits (exact 2D-LS P=68.44 d, AL -43.1%, RUWE=1.17, dPM=2.35σ, 0 neighbors <6"), NO MS solution fits a0=0.108 AU -> dark WD binary candidate.
- **Settling Observation:** 4–5 optical RV epochs over 2–4 months (K1 ≈ 25 km/s easily measured even at G=14.8).
- **Diagnostic Plot:** `plots/orbit_670041359471343616.png`

### Rank 8: `813301986493904128` — AllWISE J093112.71+404125.2 (`dyson_ir_excess`)
- **Tier:** Tier 2 — Clean Dual-Band (AABB) IR-Excess Candidate
- **Coordinates & Distance:** `RA = 142.80295°`, `Dec = +40.69032°` (`b = +46.9°`), **`d = 315.5 pc`**, `G = 13.72`, `BP − RP = 1.14`, CMD band `fgk_ms`.
- **Signal:** 5.09σ; W3 exc=0.38mJy (2.6σ), ph=AABB, T=141K, L_IR/L*=0.0076.
- **Physical Interpretation:** T_dust≈141 K, L_IR/L*≈0.0076, R_dust≈2.05 AU (cool debris disk vs faint background dusty galaxy).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'NVSS J093113+404127', 'otype': 'rG', 'sp_type': '', 'nbref': 0, 'rvz_radvel': 286259.0, 'sep_arcsec': 15.88}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 1.21σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`2` sectors, `CDPP = 1540.0 ppm`, `contratio = None`); NEOWISE-R: `292` epochs over `9.97 yr` (`W1 χ² = 1.06`, `W2 χ² = 1.38`, `PM_NW = (-18.37, -16.95)` vs. `PM_Gaia = (-15.0, -16.5) mas/yr`).
- **Assessment:** Best dual-band W3+W4 isolated IR excess (ph_qual=AABB, W3 2.6σ + W4 3.95σ, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=1.21σ).
- **Settling Observation:** High-resolution 10–20 μm imaging (JWST MIRI / ground N-band AO) + unWISE W3/W4 centroid check.
- **Diagnostic Plot:** `plots/dyson_813301986493904128.png`

### Rank 9: `737237080593304704` — Gaia DR4 737237080593304704 (`astrometric_orbit`)
- **Tier:** Tier 2 — Clean Short-Period Binary Candidate
- **Coordinates & Distance:** `RA = 163.98112°`, `Dec = +32.70959°` (`b = +64.4°`), **`d = 289.8 pc`**, `G = 13.19`, `BP − RP = 1.00`, CMD band `fgk_ms`.
- **Signal:** 6.42σ; P=25.9d (2D-LS=25.9d), a0=0.031AU, AL -42.9%.
- **Physical Interpretation:** M1≈0.87 M☉; M2_dark=0.186 M☉ (195 M_Jup, K1 sin i=13.1 km/s) or MS 0.19–0.66 M☉.
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 0.92σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`2` sectors, `CDPP = 1104.0 ppm`, `contratio = 0.00728327455`); NEOWISE-R: `283` epochs over `9.95 yr` (`W1 χ² = 0.97`, `W2 χ² = 1.14`, `PM_NW = (-54.59, -100.27)` vs. `PM_Gaia = (-55.5, -103.1) mas/yr`).
- **Assessment:** 70.6 full orbits (exact 2D-LS P=25.93 d, AL -42.9%, RUWE=1.09, 0 neighbors <15", quiet TESS contratio=0.007).
- **Settling Observation:** 4–5 optical RV epochs over 1–2 months (K1 ≈ 13 km/s settles orbit in ~3 weeks).
- **Diagnostic Plot:** `plots/orbit_737237080593304704.png`

### Rank 10: `863113745882193280` — AllWISE J114539.76+625356.2 (`dyson_ir_excess`)
- **Tier:** Tier 2 — Clean Moderate-SNR IR-Excess Candidate
- **Coordinates & Distance:** `RA = 176.41576°`, `Dec = +62.89889°` (`b = +52.6°`), **`d = 282.9 pc`**, `G = 13.64`, `BP − RP = 1.03`, CMD band `fgk_ms`.
- **Signal:** 5.61σ; W3 exc=0.41mJy (3.6σ), ph=AAAC, T=168K, L_IR/L*=0.0039.
- **Physical Interpretation:** T_dust≈168 K, L_IR/L*≈0.0039, R_dust≈1.30 AU (debris disk vs faint background dusty galaxy).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': '2MASX J11453744+6253284', 'otype': 'LIN', 'sp_type': '', 'nbref': 1, 'rvz_radvel': 64511.83, 'sep_arcsec': 32.06}, {'main_id': 'SDSS J114535.66+625322.0', 'otype': 'QSO', 'sp_type': '', 'nbref': 5, 'rvz_radvel': 260438.07, 'sep_arcsec': 44.17}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 0.92σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`4` sectors, `CDPP = 1982.0 ppm`, `contratio = None`); NEOWISE-R: `425` epochs over `9.96 yr` (`W1 χ² = 1.15`, `W2 χ² = 1.5`, `PM_NW = (33.96, -25.49)` vs. `PM_Gaia = (29.8, -28.1) mas/yr`).
- **Assessment:** Isolated high-latitude (b=+52.6°) IR excess (W3 3.59σ + W4 2.60σ, AAAC, 0 neighbors <15" in Gaia/PS1/AllWISE/SIMBAD, NEOWISE-R flat & co-moving, dPM=0.92σ).
- **Settling Observation:** High-resolution 10–12 μm imaging + unWISE W3/W4 centroid check.
- **Diagnostic Plot:** `plots/dyson_863113745882193280.png`

### Rank 11: `568956864618940800` — AllWISE J020150.45+811734.4 (`dyson_ir_excess`)
- **Tier:** Tier 2 — Clean IR-Excess Candidate (Mild W2 Scatter)
- **Coordinates & Distance:** `RA = 30.46050°`, `Dec = +81.29296°` (`b = +18.8°`), **`d = 293.1 pc`**, `G = 13.40`, `BP − RP = 1.17`, CMD band `fgk_ms`.
- **Signal:** 5.05σ; W3 exc=0.48mJy (3.7σ), ph=AAAC, T=184K, L_IR/L*=0.0024.
- **Physical Interpretation:** T_dust≈184 K, L_IR/L*≈0.0024, R_dust≈1.46 AU (warm debris disk vs variable background AGN).
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 0.17σ`, `Gaia nb <6" = 0`, `<15" = 0`); TESS: `ok` (`4` sectors, `CDPP = 1396.0 ppm`, `contratio = 0.101484679`); NEOWISE-R: `509` epochs over `9.97 yr` (`W1 χ² = 1.2`, `W2 χ² = 4.5`, `PM_NW = (3.12, 22.68)` vs. `PM_Gaia = (4.6, 23.3) mas/yr`).
- **Assessment:** Isolated IR excess (W3 3.71σ + W4 2.01σ, AAAC, 0 neighbors <6", NEOWISE-R co-moving, dPM=0.17σ), mild NEOWISE W2 scatter (χ²=4.5).
- **Settling Observation:** High-resolution 10–12 μm imaging + epoch-level NEOWISE W2 variability inspection.
- **Diagnostic Plot:** `plots/dyson_568956864618940800.png`

### Rank 12: `843677472680850432` — TYC 3824-603-1 (`astrometric_orbit`)
- **Tier:** Tier 3 — Real Binary with Aliased Pipeline Period
- **Coordinates & Distance:** `RA = 165.51097°`, `Dec = +54.38337°` (`b = +56.2°`), **`d = 303.0 pc`**, `G = 11.21`, `BP − RP = 0.84`, CMD band `binary_ridge_075`.
- **Signal:** 5.09σ; P=28.6d (2D-LS=325.2d), a0=0.490AU, AL -26.8%.
- **Physical Interpretation:** M1≈1.05 M☉; at 2D-LS P=325 d: M2_dark=0.264 M☉ (277 M_Jup, K1=6.8 km/s) or MS 0.28–0.75 M☉.
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'TYC 3824-603-1', 'otype': '*', 'sp_type': '', 'nbref': 0, 'rvz_radvel': -3.83, 'sep_arcsec': 0.02}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = -0.47`, `DR4–DR3 dPM = 7.94σ`, `Gaia nb <6" = 1`, `<15" = 1`); TESS: `ok` (`3` sectors, `CDPP = 328.0 ppm`, `contratio = 0.0522571653`); NEOWISE-R: `334` epochs over `9.96 yr` (`W1 χ² = 1.2`, `W2 χ² = 1.22`, `PM_NW = (-15.47, -10.71)` vs. `PM_Gaia = (-16.6, -11.8) mas/yr`).
- **Assessment:** Real binary (dPM=7.94σ, binary ridge), but pipeline P=28.55 d is an alias (implies unphysical 21 M☉ & K1=263 km/s vs RV_rgof=-0.47); 2D-LS peak at P=325 d gives physical binary + <6" neighbor.
- **Settling Observation:** AO/speckle imaging (check <6" neighbor) + 4–5 RV epochs over 6–12 months to lock true period.
- **Diagnostic Plot:** `plots/orbit_843677472680850432.png`

### Rank 13: `844901091682648320` — AllWISE J114010.61+563128.4 (`dyson_ir_excess`)
- **Tier:** Tier 3 — Compromised (8.64" SDSS Galaxy Blend)
- **Coordinates & Distance:** `RA = 175.04406°`, `Dec = +56.52456°` (`b = +58.0°`), **`d = 287.1 pc`**, `G = 14.53`, `BP − RP = 1.63`, CMD band `binary_ridge_075`.
- **Signal:** 11.54σ; W3 exc=1.22mJy (9.0σ), ph=AAAU, T=210K, L_IR/L*=0.0092.
- **Physical Interpretation:** Apparent W3=1.22 mJy (8.96σ, T≈210 K), but 8.64" galaxy sits directly in 6.5" W3 beam wings.
- **Archive Checks:** Harvard CfA SIMBAD (`2026-10-14` cutoff): `[{'main_id': 'SDSS J114011.57+563132.7', 'otype': 'G', 'sp_type': '', 'nbref': 3, 'rvz_radvel': 33769.59, 'sep_arcsec': 8.64}]`; Gaia DR4/DR3 NSS: `0` matches (`RV_rgof = None`, `DR4–DR3 dPM = 0.29σ`, `Gaia nb <6" = 0`, `<15" = 1`); TESS: `no_tess_lc` (`0` sectors, `CDPP = None ppm`, `contratio = None`); NEOWISE-R: `370` epochs over `9.95 yr` (`W1 χ² = 1.08`, `W2 χ² = 1.37`, `PM_NW = (-48.72, 13.39)` vs. `PM_Gaia = (-48.0, 9.8) mas/yr`).
- **Assessment:** Likely W3 PSF-wing contamination from catalogued z=0.113 galaxy SDSS J114011.57+563132.7 (cz=33,770 km/s) at 8.64" (found by 60" Harvard CfA SIMBAD cone); W4 upper limit (AAAU).
- **Settling Observation:** 10–12 μm imaging or unWISE W3 cutout to verify W3 centroid shift toward SDSS J114011.57+563132.7.
- **Diagnostic Plot:** `plots/dyson_844901091682648320.png`

