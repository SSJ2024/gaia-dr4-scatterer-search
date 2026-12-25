# Gaia DR4 Interim 305,371 (~305,786 Nominal) Analysis Report

**Date:** 25 December 2026  
**Scope:** New batches `batch-0523` through `batch-0612` inclusive (`90` batches: `65` in `chunk-004` [`0523–0587`] + `25` in `chunk-005` [`0588–0612`]; `544` Drive Parquet files deduplicated to `540` unique files, `31.30 GB` raw; `batch-0613` excluded; **`44,726`** unique stars unpacked across `EPOCH_ASTROMETRY` + `EPOCH_PHOTOMETRY` + `EPOCH_PHOTOMETRY_CCD`, `4,736,605` joined transits, `4,083,460` hygiene-ok, `1,065.02 MB` Parquet) merged with `interim-260000` (`batch-0001`–`batch-0522`, `260,645` unique stars; `0` overlap with prior candidate tables) for **`305,371` cumulative unique unpacked stars** (`~305,786` nominal uploaded count before unpack joins).

> **Scope & Wording Notice:** Candidate language only. No technosignature, artificial-acceleration, or planet claim is made in this report. "Unexplained" means unexplained by the models, artefact checks, and catalogues reachable at runtime — **unexplained does NOT imply technology**.

---

## 1. Standard Preregistered Scatterer Pipeline (`v0.2.1-gate12-veto`, Unchanged)

No modifications were made to the preregistered scatterer pipeline (`pipeline/config.py`, `pipeline/models.py`, `scripts/run_scatterer_interim.py`, `scripts/scatterer_pre_vs_post_gate12.py`).

| Metric | New (`batch-0523`–`0612`) | Prev (`batch-0001`–`0522`) | Cumulative (`batch-0001`–`0612`) |
|---|---:|---:|---:|
| Unique stars unpacked | **44,726** (90 batches) | 260,645 (522 batches) | **305,371** (612 batches) |
| Scatterer `v0.2.1` ok / dropped (`<15` hygiene-ok) | 42,534 / 2,192 | 248,585 / 12,060 | **291,119 / 14,252** |
| Intermediate `p < 0.01 + mirror` pre-Gate-12 | 441 | — | — |
| Killed by Gate 12 veto (`v0.2.1`) at `p < 0.01` | **312** (`70.7%`) | — | — |
| Intermediate `p < 0.01 + mirror` post-Gate-12 | 129 (`36` TA, `94` TB) | — | — |
| Strict flags **before** Gate 12 (`v0.2.0`, `K=50k→2M`) | **45** (`0` TA, `45` TB) | — | — |
| Killed by Gate 12 from strict (`v0.2.1`) | **37** (`15` at `0/2M` exc.) | — | — |
| Non-Gate-12 dropped above BH `q = 0.01` | **2** | — | — |
| **Strict flags AFTER Gate 12 (`v0.2.1`, `K=50k→2M`)** | **6** (`0` TA, `6` TB) | **12** | **18** |
| Explained by Gaia DR4 `VARIABLE` / `NSS` | **5** | 11 | **16** |
| Automated Gate 12/0 edge-case leakage | **1** (`1915481029480714496`) | 1 (`1048566482354147072`) | **2** |
| **Clean physical unexplained scatterers** | **0** | **0** | **0** |

**Calibration medians (`batch-0523`–`0612`, `42,534` ok stars):** `al_rms_m1 = 0.0417 mas`, `g_mmag_rms = 3.093 mmag`, `rho_wf_star = +0.0020`.  
*(Note: `11,686` ok stars sit in `gate12_boundary_regime`; `10,606` carry `gate12_artefact_flag`.)*

### All 6 Strict Post-Gate-12 Scatterer Flags (`batch-0523`–`0612`)

| `source_id` | G | d (pc) | Track B (σ) | `emp_p` (`K=2M`) | DR4 / DR3 RUWE | DR4 `NSS` / `VARIABLE` | Gate 12 Boundary | Audit Verdict |
|---:|---:|---:|---:|---:|---|---|---:|---|
| `1915481029480714496` | 11.33 | 123.86 | 54.80 | `5.0e-7` | **1.824 / 3.490** | `0` / `POSSIBLE` | **Yes** (`75%` mixed) | **Gate 12/0 edge-case leakage + high RUWE** (`gate=0`: `+4.19%` max, `12.8 mmag` std, `rho_wf=+0.578` vs `gate=11`: `0.9 mmag`; `gate=12`: `+2.04%`, `rho_wf=+0.518`; `AEN=0.458 mas`, `RV_rgof=0.24`, `0` DR3 NSS / VizieR hits) |
| `1852578312851602816` | 13.99 | 250.96 | 20.99 | `5.0e-7` | 1.269 / 1.593 | `0` / `VARIABLE (SOLARLIKE)` | No | Explained (DR4 `VARIABLE`) |
| `1904469519310322432` | 13.73 | 224.54 | 15.29 | `5.0e-7` | 1.158 / 1.128 | `9` (`nss_acc`) / `VARIABLE (SOLARLIKE)` | No | Explained (DR4 `NSS` + `VARIABLE`) |
| `1837153298603041664` | 14.04 | 306.31 | 14.84 | `5.0e-7` | 1.338 / 1.106 | `0` / `VARIABLE (SOLARLIKE)` | No | Explained (DR4 `VARIABLE`) |
| `1853582544924456064` | 14.30 | 236.71 | 14.74 | `5.0e-7` | 1.187 / 1.175 | `0` / `VARIABLE (SOLARLIKE)` | No | Explained (DR4 `VARIABLE`) |
| `1990081175445605120` | 14.55 | 309.20 | 12.02 | `5.0e-7` | 1.054 / 0.987 | `8` / `VARIABLE (SOLARLIKE)` | No | Explained (DR4 `NSS` + `VARIABLE`) |

*(Companion quick-pass check: `dyson_ir_excess` ran on `26,689 / 44,726` WISE-ok stars out of `40,444` AllWISE matches → `131` FDR flags; not independently audited in this run because scope prioritized the scatterer + new acceleration anomaly tests.)*

---

## 2. NEW Artificial-Acceleration / Non-Keplerian Anomaly Test (`acceleration_anomaly_v1.0`)

**Method (`scripts/run_acceleration_anomaly.py` + `scripts/vet_acceleration_candidates.py`):**
1. **Baseline & Nuisance Whitening:** Fit pure 5-parameter straight-line + parallax (`M_5p`) and nuisance-whitened model (`M_0`: 5p + `2ψ–6ψ` scan-angle harmonics + TDI gate/`g_class` zero-point offsets) with empirical magnitude-dependent noise floor `quiet_star_noise_floor(G)` on all hygiene-ok stars with `n_epochs ≥ 24`.
2. **Smooth vs. Sharp Non-Keplerian Models:** Fit constant 2D acceleration (`M_acc7`), acceleration + jerk (`M_jerk9`), piecewise-linear velocity kink (`M_kink`: `Δv max(0, t - t_b)`), and instantaneous 2D position step jump (`M_jump`: `Δr H(t - t_b)`) across interior inter-visit breakpoints.
3. **Keplerian Orbit & Post-Keplerian Residual Test:** On all `12,614` stars with nonlinear departure (`Δχ² ≥ 20` vs `M_0`), fit a 12-parameter Keplerian orbit (circular periodogram up to `2.5 × baseline` + eccentric Halley refinement up to `e = 0.92`), then test kink/jump **both against** the Keplerian BIC (`ΔBIC ≥ 10`) **and on top of** the post-Keplerian residual (`SNR ≥ 5.5σ`).
4. **Controls, Artefacts & External Vetting:** Gate 12 boundary flag, breakpoint-aligned gate/`g_class` fraction jump (`≥ 0.75`), photometric jump (`≥ 5σ`), leave-one-visit-out robustness (`max_visit_chi2_frac < 0.55`, `loov_snr ≥ 4.0`), pre/post scan-angle diversity (`ψ₁₈₀ span ≥ 15°`), residual permutation null (`K = 100` → `K = 1,000` deep check on survivors), Gaia DR4/DR3 `NSS`/`RUWE`/`RV_rgof`/`ΔPM`, bright-star diffraction neighbors (`< 30"`), NASA Exoplanet Archive (`pscomppars`, TOI, KOI, K2), and Harvard CfA VizieR mirror (VSX, SB9, WDS, ASAS-SN, ZTF).

### 2a. Population Funnel (`batch-0523`–`0612`: `44,726` total → `42,281` `ok`)

| Classification | Count | Notes |
|---|---:|---|
| `dropped_insufficient_epochs` (`<24`) | 2,445 | Excluded |
| `quiet` | 29,667 | Consistent with `M_0` |
| `keplerian_orbit` | 10,815 | Explains departure (`Δχ²_kep ≥ 40` & preferred over `acc7`) |
| `quiet_mild_excess` | 1,584 | Below non-Keplerian / orbit bars |
| `smooth_accel` | 139 | Consistent with smooth quadratic acceleration |
| **Raw non-Keplerian flags** | **76** | Breakdown below |
| ↳ `artefact_single_visit` | 27 | Failed LOOV / single-visit dominance |
| ↳ `known_binary_var_or_blend` | 20 | DR4 `NSS`, `VARIABLE`, SB2, blended, or `ipd_frac_multi_peak > 2` |
| ↳ `artefact_gate12` | 18 | Gate 12 / Gate 0 saturation boundary |
| ↳ `artefact_phot_coupled` | 6 | Simultaneous G-band jump `≥ 5σ` |
| ↳ `high_ruwe_unresolved_binary` | 3 | DR4 `RUWE > 1.4` |
| ↳ **`candidate_jump_nonkep` (surviving ext. vet)** | **2** | **`0` kinks, `0` post-Keplerian residuals, `2` step-jump candidates** |

### 2b. Real Gaia DR4 Control Cohorts

| Control Cohort | `N` (ok) | Detected (`acc/kep`) | Raw Non-Kep | Clean Non-Kep Candidates | Clean FP Rate |
|---|---:|---:|---:|---:|---:|
| Quiet FGK MS (`RUWE < 1.15`, `NSS=0`, non-var) | **10,421** | — | **0** | **0** | **0.000%** |
| Known DR4 `nss_two_body_orbit` binaries | **4,928** | **4,576** (`92.9%`) | 40 | **0** | **0.000%** (`4,533` `keplerian_orbit`) |
| Known DR4 `nss_acceleration_astro` accelerators | **867** | **835** (`96.3%`) | 7 | **0** | **0.000%** (`785` `keplerian_orbit`, `43` `smooth_accel`) |
| Gate 12 boundary regime (`gate12_boundary_regime`) | **11,631** | — | 19 | **0** | **0.000%** (`18` vetoed Gate 12, `1` phot-coupled) |

### 2c. Synthetic Injection-Recovery Suite (`80` Real Quiet Gaia DR4 Hosts per Scenario)

| Scenario | Departed `acc/kep` | Raw Non-Kep | Survived Art+LOOV | Clean Rate |
|---|---:|---:|---:|---:|
| `null_quiet` (no injection) | `1 / 80` | `0 / 80` | **`0 / 80`** | **0.0%** (0 FP) |
| `kepler_binary_P400_a0p5` | `80 / 80` | `0 / 80` | **`0 / 80`** | **0.0%** (100% rejected) |
| `kepler_binary_P900_e0p5_a0p8` | `80 / 80` | `0 / 80` | **`0 / 80`** | **0.0%** (100% rejected) |
| `smooth_accel_0p15` (mas/yr²) | `79 / 80` | `0 / 80` | **`0 / 80`** | **0.0%** (100% rejected) |
| `single_visit_glitch_10sig` | `74 / 80` | `1 / 80` | **`0 / 80`** | **0.0%** (100% vetoed) |
| `gate_step_0p4mas` | `46 / 80` | `0 / 80` | **`0 / 80`** | **0.0%** (100% vetoed) |
| `kink_0p3masyr` | `78 / 80` | `28 / 80` (`35.0%`) | `14 / 80` | **17.5%** |
| `kink_0p8masyr` | `80 / 80` | `72 / 80` (`90.0%`) | `47 / 80` | **58.8%** |
| `jump_0p4mas` | `79 / 80` | `49 / 80` (`61.3%`) | `30 / 80` | **37.5%** |
| `jump_0p8mas` | `79 / 80` | `55 / 80` (`68.8%`) | `36 / 80` | **45.0%** |

### 2d. Surviving Candidates (`2` Step-Jump Candidates — Extended High-Eccentricity Caveats!)

Both surviving candidates passed all initial pipeline gates, `K = 1,000` empirical permutation null (`0/1,000` exceedances, `p = 0.0010`), Gate 12/gate-shift/photometric/LOOV checks, DR3 NSS, NASA Exoplanet Archive/TOI/KOI/K2, and Harvard CfA VizieR (VSX/SB9/WDS/ASAS-SN/ZTF). Neither shows mid-IR excess (`W1-W3 ≈ -0.06 to -0.09`). **However, both hit the optimizer's `e = 0.92` ceiling in the automated Keplerian pass — an extended check up to `e = 0.95`, `P ≤ 4,000 d` shows highly eccentric long-period Keplerian orbits match or beat both step-jump fits:**

| `source_id` | AllWISE / Coords (b) | G / `T_eff` | d (pc) | `SNR_jump` (`p`) | `t_b` (d) | `Δr` (mas / AU) | `χ²_0/dof` → post-jump | `Δχ²_jump` vs `Δχ²_kep(e≤0.95)` | `LOOV` | DR4/DR3 RUWE | `ΔPM` (σ) | Honest Assessment |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| **`1961338872041630720`** | `J220721.12+421256.5` (`-11.0°`) | 12.35 / 5789 K | 317.2 | **5.85σ** (`2.5e-9`) | 2221.3 | 0.163 / 0.052 | **1.790 → 1.166** | 63.33 vs **59.94** (`P=1604d, e=0.95`) | 4.78σ | 1.193 / 1.096 | **5.92σ** | **Priority uncatalogued astrometric anomaly candidate** (`dPM=5.92σ` supports real motion departure; `RV_rgof=1.15`; **not** uniquely non-Keplerian — high-eccentricity binary/periastron passage remains viable; **not** technology). |
| **`1866662369619375744`** | `J210044.03+350424.5` (`-7.3°`) | 14.21 / 4581 K | 284.9 | **5.14σ** (`1.4e-7`) | 2415.9 | 0.183 / 0.052 | 1.118 → 0.817 | 33.71 vs **35.18** (`P=1604d, e=0.95`) | 4.67σ | 1.014 / 1.081 | 2.03σ | **Marginal/weak candidate** (baseline `χ²_red` only `1.12`, extended `e=0.95` Keplerian **beats** jump, Gaia neighbor at `3.23"`; **not** uniquely non-Keplerian; **not** technology). |

*(Mission-wide `t_b` distribution across `4,455` non-Gate-12 stars with `SNR_jump ≥ 4.0` shows smooth edge-density weighting with no spike at `2221 d` or `2416 d`.)*  
Diagnostic plots: [`plots/accel_cand_1961338872041630720.png`](plots/accel_cand_1961338872041630720.png) and [`plots/accel_cand_1866662369619375744.png`](plots/accel_cand_1866662369619375744.png).

---

## 3. Databases Reached vs. Unavailable

- **Reached (live HTTP 200):** ESA Gaia DR4 TAP (`gaia_source`, `all_source_flags`, `spurious_signal`, `nss_*`, `dr3_neighbourhood`), ESA Gaia DR3 TAP (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_vim_fl`), IRSA/Gaia AllWISE (`40,444 / 44,726` matched), NASA Exoplanet Archive (`pscomppars`, TOI, KOI, K2), Harvard CfA VizieR mirror (VSX, SB9, WDS, ASAS-SN, ZTF).
- **Unavailable / degraded:** Harvard CfA SIMBAD mirror (`simbad.harvard.edu` read timeout), CDS Strasbourg primary SIMBAD/VizieR (ongoing incident), NASA ADS (`ADS_API_TOKEN` not set).

## 4. Recommended Next Steps (Pending Review)

1. For `1961338872041630720`: run full Bayesian eccentric Keplerian fit (`e ∈ [0, 0.99]`, `P` up to `10,000 d`) + Hipparcos/Gaia/DR3/DR4 proper-motion anomaly check + follow-up RV check when available.
2. When desired, extend `acceleration_anomaly_v1.0` with `e_max = 0.99` in the automated Keplerian baseline to suppress edge-clamped high-eccentricity binary leakage before scanning future chunks (`batch-0613+`).
3. No publication, post, email, or external claim has been made.
