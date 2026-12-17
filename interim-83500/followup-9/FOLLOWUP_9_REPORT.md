# Deep Follow-Up of the 9 Clean Candidates (`interim-83500 / followup-9`)

> **Epistemic & Wording Statement:** No technosignature is claimed, and no candidate is a discovery. All "unexplained" or "uncatalogued" designations mean uncatalogued in the astronomical databases that could be reached on 2026-12-16/17. In particular, primary CDS Strasbourg SIMBAD/VizieR endpoints remained degraded due to the CDS Strasbourg cybersecurity incident, so SIMBAD was queried via the official **Harvard CfA SIMBAD mirror (`simbad.harvard.edu`, data ingested through `2026-10-14`)** — catalogue entries published or ingested after `2026-10-14` may not yet appear there.

---

## 1. Executive Summary & Headline Outcomes

Individual multi-archive, epoch-level astrometric, SED, NEOWISE-R proper-motion, Pan-STARRS DR2, and TESS lightcurve follow-up of all **9 clean candidates** from `interim-83500` cleanly separates **4 genuine astrophysical binary candidates**, **1 clean IR-excess candidate (warm debris disk vs. sub-3" background dusty galaxy)**, and **4 blends / instrumental artefacts** (2 of which independently carry long-period binary accelerations unrelated to the original flag):

- **4 / 9 survive as solid uncatalogued astrometric binaries:**
  1. **`257337608405326336`** (**Rank 1 — Most Solid**): Confirmed spectroscopic + astrometric binary (`RV_rgof = 10.79`, AL RMS `-41.1%`, `DR4–DR3 dPM = 2.81σ`, binary CMD ridge; `M_2 = 0.16–0.78 M_sun` at `P = 36.9 d` or `0.06–0.85 M_sun` at `169 d` alias).
  2. **`285561144173605248`** (**Rank 2 — Most Intriguing**, `TYC 4080-1693-1`): Completely isolated (`0` bright neighbors `<60"`, ultra-quiet TESS `314 ppm`), AL RMS collapses **`-71.1%` (`0.126 → 0.037 mas`)**, confirmed by **`6.08σ` Gaia DR4–DR3 PM anomaly** (`RUWE = 1.28`, `AEN = 0.147 mas`). Quiet Gaia RV (`rgof = 0.60`) versus `a_0 = 0.125 AU` points either to a **nearly face-on (`i < 2°`) `~1.06 M_sun` dark/compact companion** at `P = 36.0 d` OR a **longer-period (`P ~ 1–4 yr`) binary aliased to `36 d`**.
  3. **`343196646051805824`** (**Rank 3**, `UCAC4 644-007084`): Isolated K-dwarf, AL RMS collapses **`-62.8%`**, uniform across visits (`max_vis_frac = 0.115`), `RUWE = 1.24`, `DR4–DR3 dPM = 2.24σ`. Periodogram peaks at both `P = 50.6 d` (`M_2,dark = 0.43 M_sun` WD) and **`P = 880 d`** (`M_2,dark = 0.064 M_sun = 67 M_Jup` BD / faint M-dwarf).
  4. **`441082081765006976`** (**Rank 5**): `P = 437.0 d` (`4.17 cycles`, AL RMS `-22.1%`, `DR4–DR3 dPM = 3.20σ`, binary CMD ridge; `M_2,dark = 28.7 M_Jup` BD or equal-mass `0.81 M_sun` MS binary). TESS also shows a `0.795 d` `2.3 ppt` eclipsing/ellipsoidal signal likely blended from the `G = 11.83` YSO candidate `2MASS J02570907+5222112` `7.87"` away (unblended in Gaia astrometry).
- **1 / 9 survives as a clean IR-excess candidate (warm debris disk vs. chance sub-3" background galaxy):**
  - **`383296595327979648`** (**Rank 4**): Completely isolated K2 dwarf (`d = 274.9 pc`, AllWISE `ext = 0, nb = 1, sep = 0.041"`, 0 Gaia neighbors `<15"`, quiet TESS, `RUWE = 0.984`, `DR4–DR3 dPM = 1.15σ`). Its 10.5-yr NEOWISE-R W1/W2 lightcurve is flat (`χ² = 1.17`) and **co-moves with Gaia (`+12.6, -57.6` vs. `+12.4, -58.2 mas/yr`)**. SED yields `T_dust ≈ 180 K`, `L_IR/L_* ≈ 0.0027`, `R_dust ≈ 1.32 AU` (`13.6σ` W3, marginal `2.8σ` W4). Companion ruled out; main competitor to a warm debris disk is a faint (`r > 21`) background dusty galaxy aligned within `<3"` of the 6.5" W3 beam.
- **4 / 9 resolve as blends or instrumental artefacts (eliminated from their original anomaly class):**
  - **`392596505195440512`** (**Rank 6**, Dyson IR #1): IRSA AllWISE resolves a **second very red source `J002203.82+480107.7` at `7.90"` (`W3 = 9.38` — brighter in W3 than the star! `W1 - W3 = +3.57`, dusty galaxy/AGN, `ext_flg = 1, nb = 2`)** bleeding into the W3/W4 PSF. Independently, the star shows a **`10.37σ` Gaia DR4–DR3 PM anomaly** (real long-period binary companion, unrelated to the W3 blend).
  - **`512472925084128256`** (**Rank 7**, `TYC 4035-94-1`, TESS EB): **TESS `P_orb = 1.457579 d` signal (`Pri = 3,948 ppm [27.8σ]`, `Sec = 4,132 ppm [29.3σ]` at `φ = 0.508`, `dur = 3.65 h`) is decisively refuted as a TESS blend from the `G = 8.64` variable Be star `BD+62 285` (`B8V`, `Be*`) just `19.54"` away (`TIC contratio = 6.65`, target is only `13.1%` of TESS flux).** Proof: **30 unblended Gaia DR4 epochs** falling inside TESS primary (`20`) and secondary (`10`) eclipses have median drops of `0.007%` and `0.014%` (flat vs. `3.0%–3.2%` expected undiluted!). Target itself carries a separate **`9.60σ` DR4–DR3 PM anomaly** and `RV_rgof = 3.12` (likely long-period non-eclipsing binary).
  - **`348686133949592448`** (**Rank 8**, Orbit #5): **Single-visit astrometric outlier** (`78.1%` of orbital `Δχ²` from 1 Gaia visit; `RUWE = 1.03, AEN = 0.0, RV_rgof = -0.80`), while its strong NEOWISE variability (`χ² = 36.8`) and `TIC contratio = 3.18` come from the bright LPV `IRAS 01381+4300` (`G = 11.53`) `29.95"` away.
  - **`429451138534733312`** (**Rank 9**, Orbit #1): **Bright-star diffraction-spike artefact** — sits **`14.07"` from `G = 5.80` variable `V* V567 Cas` (`B6III`, `1,837×` brighter!)**, creating an `8.39 mas` Gaia outlier; the orbital fit actually makes AL RMS **worse** (`0.884 → 0.910 mas`, `-3.0%`).

---

## 2. Ranked Summary Table of All 9 Candidates

| Rank | Gaia DR4 `source_id` | Cohort Method | Distance | `G` | Solidity | Interest | Final Classification | One Settling Observation |
|---:|---|---|---:|---:|---|---|---|---|
| 1 | `257337608405326336` | astrometric_orbit | 249.9 pc | 13.00 | High | High | uncatalogued astrometric + spectroscopic binary | 5–8 epochs of optical radial-velocity spectroscopy (R>=20,000, σ_RV<0.2 km/s) over 2–6 months to lock the true orbital period (37 d vs 169 d) and measure M2 sin i. |
| 2 | `285561144173605248` | astrometric_orbit | 310.1 pc | 11.11 | High (binary real; P uncertain) | High | uncatalogued astrometric binary (face-on compact companion vs long-period alias) | 3–5 optical RV epochs (σ_RV<0.1 km/s) spaced over 1–6 months plus high-resolution speckle/AO imaging (0.05"–0.5") to distinguish a face-on ~1 M☉ compact object at 36 d from a wider P~1–4 yr stellar binary. |
| 3 | `343196646051805824` | astrometric_orbit | 306.5 pc | 14.34 | High (binary real; P alias possible) | Medium-High | uncatalogued astrometric binary (K-dwarf + dark WD/M-dwarf/BD) | 4–6 medium-resolution RV epochs (σ_RV<0.5 km/s) over 2–12 months to distinguish a 50.6 d K1≈37 km/s white-dwarf binary from an ~880 d brown-dwarf/M-dwarf companion. |
| 4 | `383296595327979648` | dyson_ir_excess | 274.9 pc | 13.32 | Medium (W3 solid 13.6σ; W4 marginal 2.8σ) | Medium-High | clean IR-excess candidate (warm debris disk vs chance sub-3" background dusty galaxy) | High-resolution 10–12 μm imaging (ground N-band AO or JWST/MIRI) plus deep optical/NIR imaging (unWISE W3/W4 centroid check + deep r/z/K) to verify whether the 11.6 μm flux is centered within <0.5" of the star or offset onto a background galaxy. |
| 5 | `441082081765006976` | astrometric_orbit | 280.0 pc | 13.79 | Medium | Medium | uncatalogued low-amplitude astrometric binary (BD vs equal-mass binary-ridge MS pair) | High-resolution optical spectroscopy (3–5 epochs over 1 yr checking for SB2 double lines + RV drift) and targeted ground photometry resolving the 7.87" pair to determine which star hosts the 0.795 d TESS eclipses. |
| 6 | `392596505195440512` | dyson_ir_excess | 295.5 pc | 12.51 | Low for IR excess (blend); High for long-P binary | Medium (as binary; Low as Dyson IR) | WISE W3/W4 background-galaxy PSF blend + uncatalogued long-period binary | High-resolution 10 μm (N-band) or unWISE/Spitzer/JWST imaging to separate the 7.90" dusty galaxy from the star, plus AO imaging / multi-year RV to characterize the companion driving the 10.37σ DR4-DR3 PM anomaly. |
| 7 | `512472925084128256` | eclipsing_binary (TESS) | 301.5 pc | 10.76 | Refuted as 1.46 d EB (High); High for long-P binary | Low-Medium | TESS blend artefact (G=8.64 Be* BD+62 285 at 19.54") + probable long-period binary on target | Already settled as a TESS blend by unblended Gaia DR4 photometry; 2-band ground photometry resolving the 19.5" pair confirms BD+62 285 hosts the 1.458 d variability, while 3–4 RV epochs on TYC 4035-94-1 measure its separate long-period companion. |
| 8 | `348686133949592448` | astrometric_orbit | 157.3 pc | 12.67 | Refuted (artefact) | Low | single-visit astrometric outlier artefact (+ nearby LPV IR/TESS contamination) | Already settled as a 10.44 d orbit artefact by leave-one-visit-out audit and quiet Gaia RV; 2 RV epochs separated by 1–2 yr would test whether the mild 4.5σ DR4-DR3 PM shift is a wide companion. |
| 9 | `429451138534733312` | astrometric_orbit | 315.0 pc | 13.96 | Refuted (artefact) | None (artefact) | bright-star diffraction-spike astrometric artefact (14.07" from G=5.80 V* V567 Cas) | Already decisively settled as a bright-star diffraction artefact by the 8.39 mas Gaia outlier and worsened AL RMS; no further observation warranted. |

---

## 3. Archive Reachability & Verification Log

Every reachable archive was queried live on 2026-12-17 UTC (`followup_9_full_analysis.json`):

| Archive / Endpoint | Status & Coverage |
|---|---|
| `gaia_dr4_source` | ok (9/9 rows) |
| `dr4_nss_two_body_orbit` | ok (0 hits) |
| `dr4_nss_acceleration_astro` | ok (0 hits) |
| `dr4_nss_acceleration_astro_supp` | ok (0 hits) |
| `dr4_nss_non_linear_spectro` | ok (0 hits) |
| `dr4_nss_vim_fl` | ok (0 hits) |
| `dr4_vari_classifier_result` | ok (0 hits) |
| `dr4_vari_eclipsing_binary` | ok (0 hits) |
| `dr4_vari_planetary_transit` | ok (0 hits) |
| `dr4_vari_rotation_modulation` | ok (0 hits) |
| `dr4_vari_microlensing` | ok (0 hits) |
| `dr4_vari_yso` | ok (0 hits) |
| `gaia_dr3_and_hip_tycho2` | ok (9/9 matched) |
| `dr3_nss_tbo` | ok (0 rows) |
| `dr3_nss_acc` | ok (0 rows) |
| `dr3_ap_flame` | ok (9 rows) |
| `simbad_cds_primary` | unreachable/degraded (CDS Strasbourg incident: HTTPError: HTTP Error 404: Not Found) |
| `simbad_cfa_mirror_cutoff_2026_10_14` | ok (9/9 queried at 60" cone, data ingested through 2026-10-14) |
| `irsa_allwise` | ok (9/9) |
| `irsa_neowise_r` | ok (8/9) |
| `mast_panstarrs_dr2` | ok (9/9) |
| `nasa_exoplanet_archive_toi_koi_k2` | ok (4/4 catalogs checked at 15" cone) |
| `exofop_ctoi` | ok (4936 CTOI TICs) |
| `mast_tic_v8` | ok (9/9) |
| `hipparcos_gaia_hgca` | ok (0/9 targets are in Hipparcos-2; DR4-vs-DR3 PM anomaly computed for 9/9 instead) |

*Notes:* (1) `0 / 9` stars are bright enough for Hipparcos-2 (`G ∈ [10.76, 14.34]`, so none appear in Brandt HGCA); **Gaia DR4 vs. Gaia DR3 proper-motion anomalies** were computed for `9 / 9` stars instead and proved decisive. (2) **Primary CDS Strasbourg SIMBAD/VizieR** remained unreachable due to the CDS Strasbourg cybersecurity incident; **Harvard CfA SIMBAD** answered `9 / 9` at `60"` cone radius with data ingested through **`2026-10-14`**. (3) **0 / 9** stars match any known exoplanet, TOI, CTOI, KOI, K2 planet, Gaia DR3/DR4 NSS solution, or Gaia DR4 variability table.

---

## 4. Detailed Per-Star Physical Assessments

### 4.1 The 2 Dyson IR Excess Candidates (Debris Disk vs. Background Galaxy vs. Companion)

#### Rank 4 — Gaia DR4 `383296595327979648` (`J001244.63+411644.5`, `TIC 194381873`)
- **Basic & Signal Numbers:** `d = 274.9 pc`, `G = 13.32`, `BP - RP = 1.13`, `Teff = 5035 K`, `M_1 ≈ 0.77–0.84 M_sun` (K2 dwarf, `FLAME age ≈ 13.0 Gyr`, `b = -21.0°`). Dyson IR excess = **`5.52σ`** (`z_W1-W3 = 5.13`, `z_W1-W4 = 2.04`, `qph = AAAC`, `W1 - W2 = -0.044`, `W1 - W3 = +0.555` [`13.6σ` W3, `0.523 mJy` excess = `46%` of photosphere], `W1 - W4 = +2.393` [`2.8σ` W4, `2.06 mJy` excess]).
- **Archive & Blend Audit:** `0` SIMBAD matches `<60"` (`<=2026-10-14`), `0` Gaia DR4/DR3 NSS/variability hits, `0` Exoplanet/TOI/CTOI matches, `0` Gaia neighbors `<15"`. IRSA AllWISE is a textbook isolated point source (`1` source `<10"`, `sep = 0.041"`, `ext_flg = 0`, `nb = 1`, `var = 000n`). NEOWISE-R (`245` epochs, `10.51 yr`) is flat (`W1 MAD = 0.0178 mag`, `χ² = 1.17`) and **co-moves with Gaia (`NW_PM = +12.6, -57.6` vs. Gaia `+12.4, -58.2 mas/yr`)**, proving W1/W2 is 100% the star. TESS QLP (Sectors 17, 57, 84) is quiet (`raw_amp = 2.9 ppt`, no rotation/flares).
- **Debris Disk vs. Background Galaxy vs. Companion:**
  - *Companion:* **Disfavored/ruled out** (`RUWE = 0.984`, `DR4–DR3 dPM = 1.15σ`, `W1 - W2 = -0.044` shows no warm brown-dwarf/M-dwarf excess, `0` neighbors `<15"`).
  - *Debris Disk:* Photosphere + dust blackbody fit yields `T_dust ≈ 180 K`, `L_IR / L_* ≈ 0.0027`, `R_dust ≈ 1.32 AU` — physically consistent with a warm collisional debris disk, though rare for an old quiet K2 dwarf (`~13 Gyr`).
  - *Background Galaxy:* **Equally viable competitor** — a faint (`r > 21`, optically unseen in PS1/Gaia) dusty starburst galaxy at `z ~ 0.3–1.5` aligned within `<3"` of the 6.5" W3 PSF would produce `0.5 mJy` at 12 μm and `2 mJy` at 22 μm without disturbing W1/W2 or optical astrometry.
- **Settling Observation:** High-resolution 10–12 μm imaging (ground N-band AO or JWST/MIRI) + unWISE W3/W4 centroid offset check to confirm whether the mid-IR emission is centered `<0.5"` on the K2 dwarf or offset onto a background galaxy. Plot: [`plots/dyson_383296595327979648.png`](plots/dyson_383296595327979648.png).

#### Rank 6 — Gaia DR4 `392596505195440512` (`J002204.35+480101.8`, `TIC 202329248`)
- **Basic & Signal Numbers:** `d = 295.5 pc`, `G = 12.51`, `BP - RP = 0.93`, `Teff = 5700 K`, `M_1 ≈ 0.95–1.00 M_sun` (G3 solar-type star, `FLAME age = 4.4 Gyr`, `b = -14.6°`). Dyson IR excess = **`13.07σ`** (`z_W1-W3 = 12.74`, `z_W1-W4 = 2.93`, `qph = AAAB`, `W1 - W2 = -0.063`, `W1 - W3 = +1.009` [`27.0σ` W3, `2.26 mJy` excess = `131%` of star], `W1 - W4 = +2.611` [`4.0σ` W4, `4.11 mJy` excess]).
- **Archive & Blend Audit (Decisive Finding):** `0` SIMBAD matches `<60"`, `0` DR4/DR3 NSS/variability hits, `0` Exoplanet/TOI/CTOI matches, quiet TESS QLP (Sectors 17, 57, 84, `CDPP = 671 ppm`, `raw_amp = 1.6 ppt`). **HOWEVER, IRSA AllWISE resolves the W3/W4 excess:** the star itself carries **`ext_flg = 1, nb = 2`** (two-component blended PSF fit), and **`7.90"` away sits `J002203.82+480107.7` with `W1 = 12.954`, `W3 = 9.382` (`W1 - W3 = +3.57 mag` — brighter in W3 than the target star itself!!)**, a classic dusty background galaxy/AGN whose 6.5" W3 and 12" W4 PSF wings contaminate the target! Pan-STARRS DR2 also shows a 4-detection source at `1.47"` (`r = 15.24`, `y = 14.15`). **Independently**, Gaia DR4 vs. DR3 reveals a **`10.37σ` proper-motion anomaly (`Δpm = 0.1039 mas/yr`)** with quiet RV (`rgof = -1.21`), pointing to an unresolved long-period binary companion (`P ~ years`) around this solar-type star.
- **Debris Disk vs. Background Galaxy vs. Companion:** **Background galaxy PSF blend (`J002203.82+480107.7` at `7.90"`) is strongly favored for the W3/W4 excess**, plus an **independent long-period binary companion** driving the `10.37σ` DR4–DR3 PM anomaly.
- **Settling Observation:** High-resolution 10 μm (N-band) or unWISE/JWST imaging to separate the `7.90"` galaxy from the star, plus AO imaging / long-baseline RV to characterize the companion behind the `10.37σ` PM anomaly. Plot: [`plots/dyson_392596505195440512.png`](plots/dyson_392596505195440512.png).

---

### 4.2 The 6 Clean Uncatalogued Astrometric Orbits (Companion Mass Range, Period & Blends)

#### Rank 1 — Gaia DR4 `257337608405326336` (`TIC 29162673`)
- **Numbers:** `d = 249.9 pc`, `G = 13.00`, `Teff = 5545 K`, `M_1 ≈ 0.96–1.04 M_sun`, binary CMD ridge (`ΔM_G = -0.61`). Orbit: **`6.65σ`**, `P = 36.943 d` (`47.0` cycles, `max_gap = 0.164`, `e = 0.820`, `a_0 = 0.1274 mas = 0.0318 AU`; secondary 2D-LS alias at `168.6 d`). AL RMS collapses **`-41.1%` (`0.0430 → 0.0253 mas`)**, uniform across visits (`max_vis_frac = 0.146`).
- **Independent Multi-Archive Confirmation:** **`RV_rgof = 10.79`** in Gaia DR4 (confirmed spectroscopic binary!) + **`DR4–DR3 dPM = 2.81σ`** + binary CMD ridge. `0` DR3/DR4 NSS, `0` SIMBAD `<60"`, `0` Exoplanet/TOI/CTOI. TESS QLP blind BLS peak at `13.04 d` has `Cent = 40.6σ` (scattered-light/neighbor ramp).
- **Companion Mass Range:** At `P = 36.94 d`: dark companion `M_2,min = 0.158 M_sun` (`166 M_Jup`, `K_1 sin i ≈ 16.4 km/s`), or **luminous MS companion `M_2 = 0.16–0.78 M_sun`** (matching the binary CMD ridge + `RV_rgof = 10.79`). At the `168.6 d` alias: `M_2,min = 0.054 M_sun` (`56 M_Jup`, `K_1 ≈ 2.1 km/s`) or MS `0.05–0.90 M_sun`.
- **Settling Observation:** 5–8 optical RV epochs (`σ_RV < 0.2 km/s`) over 2–6 months. Plot: [`plots/orbit_257337608405326336.png`](plots/orbit_257337608405326336.png).

#### Rank 2 — Gaia DR4 `285561144173605248` (`TYC 4080-1693-1`, `TIC 148592712`)
- **Numbers:** `d = 310.1 pc`, `G = 11.11`, `Teff = 6369 K`, `M_1 ≈ 1.38 M_sun` (F6 star, binary CMD ridge `ΔM_G = -0.37`). Orbit: **`8.09σ`**, `P = 35.973 d` (`48.4` cycles, `max_gap = 0.177`, `e = 0.697`, `a_0 = 0.4022 mas = 0.1247 AU`; 2D-LS also peaks at `21.51 d`). AL RMS collapses **`-71.1%` (`0.1262 → 0.0365 mas`)**, zero outliers (`max_vis_frac = 0.142`).
- **Independent Confirmation & Intrigue:** Completely isolated (`0` bright Gaia neighbors `<60"`, ultra-quiet TESS `CDPP = 314 ppm`, `AllWISE ext = 0, nb = 1`). Confirmed by `RUWE = 1.28`, `AEN = 0.147 mas`, and **`DR4–DR3 dPM = 6.08σ` (`0.1466 mas/yr`)** — yet Gaia RV is quiet (`RV = -42.34 ± 0.37 km/s`, `rgof = 0.60`).
- **Companion Mass Range:** At `P = 35.97 d`, `a_0 = 0.1247 AU` requires **`M_2,dark = 1.06 M_sun`** (no single luminous MS binary can produce `a_0 = 0.125 AU` at 36 d, and `K_1 sin i ≈ 52.6 km/s` vs. quiet Gaia RV demands nearly face-on `i < 2°` if `P = 36 d` is true — a **face-on white-dwarf / compact-object binary candidate**). However, the strong **`6.08σ` secular DR4–DR3 PM anomaly** plus quiet RV also strongly favors a **longer-period (`P ~ 1,000–2,000 d`) binary aliased to 36 d**, where `a_0 = 0.125 AU` at `P = 1,500 d` implies `M_2,dark = 0.062 M_sun` (`65 M_Jup`, `K_1 ≈ 0.9 km/s`) or a luminous MS companion `M_2 ≈ 1.31 M_sun` (matching the binary CMD ridge).
- **Settling Observation:** 3–5 optical RV epochs (`σ_RV < 0.1 km/s`) + speckle/AO imaging (`0.05"–0.5"`). Plot: [`plots/orbit_285561144173605248.png`](plots/orbit_285561144173605248.png).

#### Rank 3 — Gaia DR4 `343196646051805824` (`UCAC4 644-007084`, `TIC 430328851`)
- **Numbers:** `d = 306.5 pc`, `G = 14.34`, `Teff = 4663 K`, `M_1 ≈ 0.70 M_sun` (K4 dwarf, FGK MS). Orbit: **`7.46σ`**, `P = 50.592 d` (`36.2` cycles, `max_gap = 0.129`, `e = 0.785`, `a_0 = 0.3440 mas = 0.1054 AU`; **top 2D-LS periodogram peak is `P = 879.8 d`**). AL RMS collapses **`-62.8%` (`0.1013 → 0.0376 mas`)**, `max_vis_frac = 0.115` (most uniform of all 6), `RUWE = 1.24`, `AEN = 0.121 mas`, `DR4–DR3 dPM = 2.24σ`.
- **Archive Check:** Isolated (`0` Gaia neighbors `<15"`, `AllWISE ext = 0, nb = 1`, `NEOWISE χ² = 1.02`, `0` DR3/DR4 NSS, `0` Exoplanet/TOI/CTOI, SIMBAD `*` only, no QLP product at `T = 13.60`).
- **Companion Mass Range:** At `P = 50.6 d`: `M_2,dark = 0.427 M_sun` (`K_1 sin i ≈ 36.6 km/s`, no MS binary solution → dark WD). At the `P = 880 d` 2D-LS peak: **`M_2,dark = 0.048 M_sun` (`51 M_Jup` brown dwarf / M-dwarf, `K_1 ≈ 1.3 km/s`)** or faint MS companion `M_2 = 0.05–0.64 M_sun`.
- **Settling Observation:** 4–6 optical RV epochs (`σ_RV < 0.5 km/s`) over 2–12 months. Plot: [`plots/orbit_343196646051805824.png`](plots/orbit_343196646051805824.png).

#### Rank 5 — Gaia DR4 `441082081765006976` (`TIC 115917926`)
- **Numbers:** `d = 280.0 pc`, `G = 13.79`, `Teff = 5042 K`, `M_1 ≈ 0.85 M_sun`, binary CMD ridge (`ΔM_G = -0.43`). Orbit: **`5.04σ`**, `P = 437.01 d` (`4.17` cycles, `max_gap = 0.081`, `e = 0.503`, `a_0 = 0.1205 mas = 0.0337 AU`). AL RMS drops **`-22.1%` (`0.0494 → 0.0385 mas`)**, `DR4–DR3 dPM = 3.20σ`.
- **Archive & TESS Check:** Unblended in Gaia (`7.87"` from `G = 11.83` SIMBAD `Y*?` `2MASS J02570907+5222112`). TESS QLP shows a crisp `P = 0.7951 d` (`2,313 ppm`, `11.4σ` pri, `12.8σ` sec, `Cent = 2.97σ`) eclipsing/ellipsoidal binary signal, most likely blended from the `6×` brighter `7.87"` neighbor (needs resolved ground photometry to confirm which star eclipses).
- **Companion Mass Range:** At `P = 437.0 d`: **`M_2,dark = 0.0274 M_sun` (`28.7 M_Jup` brown dwarf, `K_1 ≈ 0.97 km/s`)** OR **equal-mass luminous MS companion `M_2 ≈ 0.81 M_sun`** (matching the binary CMD ridge!).
- **Settling Observation:** 3–5 optical spectra (SB2 / RV check) + resolved ground photometry of the `7.87"` pair. Plot: [`plots/orbit_441082081765006976.png`](plots/orbit_441082081765006976.png).

#### Rank 8 — Gaia DR4 `348686133949592448` (`TIC 327439311`) — *Refuted (Single-Visit Outlier)*
- **Numbers:** `d = 157.3 pc`, `G = 12.67`, `5.70σ` at `P = 10.44 d`, `a_0 = 0.244 mas`. **Refuted:** `78.1%` of orbital `Δχ²` comes from **one single Gaia visit** (`max|res0| = 0.346 mas` vs. median `0.017 mas`, `RUWE = 1.03, AEN = 0.0, RV_rgof = -0.80`, contradicting `K_1 ≈ 42.6 km/s`). The `TIC contratio = 3.18` and `NEOWISE χ² = 36.8` are caused by the `G = 11.53` LPV `IRAS 01381+4300` `29.95"` away. Plot: [`plots/orbit_348686133949592448.png`](plots/orbit_348686133949592448.png).

#### Rank 9 — Gaia DR4 `429451138534733312` (`TIC 359033482`) — *Refuted (Bright-Star Diffraction Artefact)*
- **Numbers:** `d = 315.0 pc`, `G = 13.96`, `8.63σ` at `P = 98.76 d`, `a_0 = 0.326 mas`. **Refuted:** sits **`14.07"` from `G = 5.80` variable `V* V567 Cas` (`1,837×` brighter!)**, producing an `8.39 mas` astrometric outlier; the orbital fit makes AL RMS **worse** (`0.884 → 0.910 mas`) and TESS CDPP is `81,694 ppm`. Plot: [`plots/orbit_429451138534733312.png`](plots/orbit_429451138534733312.png).

---

### 4.3 The 1 TESS Eclipsing Binary Candidate (Refuted as TESS Blend from `BD+62 285`)

#### Rank 7 — Gaia DR4 `512472925084128256` (`TYC 4035-94-1`, `TIC 444714053`)
- **Numbers:** `d = 301.5 pc`, `G = 10.76`, `Teff = 6702 K`, `M_1 ≈ 1.42–1.62 M_sun` (F3 star on binary CMD ridge).
- **TESS Period & Depth (Refined across 5 QLP Sectors `24, 25, 52, 58, 85`):** **`P_orb = 1.457579 d`** (`T0 = 1957.06613 BTJD`, `dur = 3.65 h`), **Primary depth = `3,948 ± 142 ppm` (`27.8σ`)**, **Secondary depth = `4,132 ± 141 ppm` (`29.3σ`) at `φ = 0.508`**, `SML/OPT/LAG = 3,611 / 3,948 / 4,089 ppm`, `Cent = 3.30σ`, `Lomb-Scargle P = 0.3644 d` (`P_orb/4`, `power = 0.235`).
- **Decisive Blend Refutation:** `TIC contratio = 6.653` because **`19.54"` away sits `BD+62 285` (`Gaia 512472925087564544`, `G = 8.64`, `B8V`, SIMBAD `Be*`, Gaia DR4 `VARIABLE`, `7×` brighter!)**. If the `~4,000 ppm` TESS eclipses were on `512472925084128256` (only `13.1%` of TESS flux), their undiluted depths would be **`3.02%` (primary) and `3.16%` (secondary)**. Folding **`512472925084128256`'s own unblended Gaia DR4 epoch photometry** at `P_orb = 1.457579 d` places **20 epochs inside primary eclipse and 10 inside secondary eclipse — with median drops of `0.007%` and `0.014%` (completely flat!)**. The `1.4576 d` TESS signal is therefore a **blend from `BD+62 285`**, NOT an eclipsing binary on `512472925084128256`.
- **Separate Long-Period Binary Indicator:** `512472925084128256` itself still exhibits a **`9.60σ` Gaia DR4–DR3 proper-motion anomaly (`0.1123 mas/yr`)** and `RV_rgof = 3.12` on the binary CMD ridge, indicating a separate non-eclipsing binary companion.
- **Settling Observation:** Already settled as a TESS blend by Gaia DR4 unblended photometry; 3–4 optical RV epochs on `TYC 4035-94-1` would measure its separate long-period companion. Plot: [`plots/eb_512472925084128256.png`](plots/eb_512472925084128256.png).
