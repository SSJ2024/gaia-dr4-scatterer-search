# Adversarial Verification Report: Gaia DR4 Step-Jump Candidates `1961338872041630720` and `1866662369619375744`

**Date:** 25 December 2026  
**Scope:** Independent adversarial verification (with explicit goal of killing each candidate) of the two surviving non-Keplerian step-jump candidates from `interim-305786` (`batch-0523`–`0612`, `42,281` stars searched in `acceleration_anomaly_v1.0`).  
**Compliance:** Candidate language only — no technosignature, artificial-acceleration, or planet claim is made. Nothing has been published, posted, or emailed.

---

## Executive Verdicts

| Candidate `source_id` | Batch / Mag / Dist | Verdict | Decisive Kill Mechanism |
|---:|---|---|---|
| **`1961338872041630720`** | `batch-0590`, `G=12.35`, `317.2 pc` | **KILL** | **Partially resolved close binary / unmodeled high-order IPD scan-angle systematic ($7\psi$–$12\psi$):** Pure static `2..12ψ` scan-angle harmonics collapse baseline $\chi^2_0$ from `489.65` ($\chi^2_{\rm red}=4.619$) to `85.68` ($\chi^2_{\rm red}=1.020$, white noise) and obliterate the jump from $\Delta\chi^2 = 229.77$ (`7.48σ`) → `63.33` (`5.85σ` at `2..6ψ`) → **`4.39` (`0.73σ` — gone)**. Corroborated by `ipd_gof_harmonic_amplitude = 0.2666` (`11.3×` jump from DR3 `0.0235`), `astro_scanangle_sig35 = 11.93`, `phot_g_scanangle_sig24 = 7.87`, `phot_g_corr_ipd = -0.527`, `has_residual_image = True`, `15/51` deblended RVS transits, and `DR4–DR3 ΔPM = 5.92σ`. |
| **`1866662369619375744`** | `batch-0554`, `G=14.21`, `284.9 pc` | **KILL** | **Ordinary eccentric Keplerian binary degeneracy + failure of `42,281`-star population look-elsewhere significance:** Clean of instrumental artefacts (survives `2..12ψ`, both Gaia FoVs, all 9 AF CCDs, chromaticity, Gate 12, and its unrelated `3.23"` background neighbor), **but** (1) ordinary eccentric Keplerian orbits (`P ≈ 1263–1298 d`, `e = 0.80–0.99`, `a_0 ≈ 0.12–0.25 mas`, `m_2 ≈ 20–40 M_Jup` or faint M dwarf, `K_1 ≈ 0.5–1.5 km/s` invisible in Gaia DR4's `8.15 km/s` per-transit RVS noise) **beat** the inter-visit step jump in maximum likelihood ($\chi^2 = 78.32\text{–}80.20$ vs `82.54`, `0.73σ` post-Keplerian jump residual), while `3/3` synthetic injections of that exact `e=0.95` binary reproduce `lnB(Jump vs Kepler) = +1.31 to +7.82` purely from 7-param vs 3-param Occam prior volume; and (2) the jump fails population-wide multiple-testing significance across `42,281` stars (`p_global = 0.0255` under pure white noise with `M_eff = 12.74`; `p_global = 0.705–1.000` under `K=300,000` visit-wild-bootstrap; Gaia DR4 `astrometric_gof_al = 0.655`, `RUWE = 1.014`, `AEN = 0.000 mas`). |

**Net surviving non-Keplerian acceleration candidates from `interim-305786` (`batch-0523`–`0612`): `0 / 42,281`.**

---

## Candidate 1: `Gaia DR4 1961338872041630720` (`TIC 468735983`) — **VERDICT: KILL**

Diagnostic figure: [`plots/adversarial_verify_1961338872041630720.png`](plots/adversarial_verify_1961338872041630720.png)

### 1.1 Bayesian Keplerian (`e ∈ [0, 0.99]`) & Model-Comparison Evidence

Nested sampling (`dynesty`, `nlive = 300–600`, `dlogz = 0.03–0.08`) with exact conjugate marginalization of linear terms (`σ_nuis = 100 mas`, fiducial `σ_lin = 0.5 mas`, `P ∈ [5, 10000] d`, `e ∈ [0, 0.99]`), cross-checked with matched log-uniform amplitude priors (`ln a_0, ln Δr ∈ [ln 0.005, ln 5.0] mas`) and 4-chain `emcee` MCMC (`4 × 24 × 1200` steps, `burn = 400`, Gelman–Rubin $\hat{R} = [1.019, 1.001, 1.024, 1.003, 1.001]$ across `ln P, e, ln a_0, |cos i|, σ_jit`, median $\tau_{\rm int} = 98.7$):

| Model (shared `2..6ψ` nuisance `X_0`) | Fixed-Floor `ln Z` | Fixed `ln B` vs Null | Fixed `χ²_MAP` / `BIC` | Free-Jitter `ln Z` | Free-Jit `ln B` vs Null | Free-Jit `χ²_MAP` / `BIC` |
|---|---:|---:|---:|---:|---:|---:|
| (a) `null` (`5p + 2..6ψ + gate/gc`) | `54.45 ± 0.00` | `0.00` | `171.81 / 242.45` | `61.38 ± 0.00` | `0.00` | `95.74 / 244.16` |
| (b) `jump` (`t_b, Δα*, Δδ`) | `75.98 ± 0.11` | `+21.52` | `108.48 / 193.25` | `74.05 ± 0.13` | `+12.68` | `93.49 / 182.97` |
| (c) `kink` (`t_b, Δμ_α*, Δμ_δ`) | `61.23 ± 0.09` | `+6.78` | `138.70 / 223.48` | `62.67 ± 0.12` | `+1.30` | `92.58 / 182.06` |
| (d) `acc7` (smooth 2D accel) | `53.65 ± 0.00` | `-0.81` | `155.25 / 235.32` | `57.47 ± 0.00` | `-3.91` | `93.37 / 243.14` |
| (d') `jerk9` (accel + jerk) | `47.90 ± 0.00` | `-6.55` | `151.68 / 241.16` | `51.55 ± 0.00` | `-9.82` | `91.16 / 250.36` |
| (e) `kepler` (`P∈[5,10k] d, e∈[0,0.99]`) | `63.56 ± 0.14` | `+9.11` | `111.26 / 214.87` | `61.69 ± 0.15` | `+0.31` | `91.87 / 200.19` |
| (f) `kep_jump` (Kepler + jump) | `70.89 ± 0.13` | `+16.44` | `107.59 / 225.33` | `69.06 ± 0.15` | `+7.68` | `94.39 / 216.84` |
| (f') `kep_kink` (Kepler + kink) | `65.53 ± 0.13` | `+11.08` | `99.88 / 217.62` | `62.41 ± 0.15` | `+1.04` | `89.11 / 211.55` |

- **Keplerian Posterior (`2..6ψ`, free jitter):** `P = 5048 (+3273/-3049) d`, `e = 0.968 (+0.017/-0.123)` with **severe boundary pileup (`79.8%` at `e > 0.90`, `66.3%` at `e > 0.95`, `30.5%` at `e > 0.98`)**, `t_peri = 2177 (+41/-28) d`, `a_0 = 0.428 (+0.236/-0.178) mas`, `i = 92.0 ± 4.1°`, `σ_jit = 0.0172 ± 0.0064 mas`.
- **Crucial Prior & Nuisance Sensitivity:**
  - Under matched log-uniform amplitude priors (`Jump 4D` vs `Campbell Kepler 8D nlive=600`), `Δln Z(J − K) = +12.26` decomposes into **`Δln L_max = +1.82` and `ΔOccam = +10.44`** — and a targeted high-$e$ fit hits $\chi^2 = 109.51$ vs `jump` `108.48` (`Δχ² = 1.03`).
  - **Without** the truncated `2..6ψ` harmonic subtraction (`pure 5p + free jitter`), **Keplerian (`ln Z = 130.92 ± 0.23`, `P_med = 90.7 d, e_med = 0.970`) beats Jump (`ln Z = 129.42 ± 0.14`) by `ln B = +1.50`**, confirming the jump preference was an artefact of truncating the close-binary scan-angle harmonic spectrum at `6ψ`!
  - Prior variants on `2..6ψ` (`thermal e`: `ln Z = 62.31, f(e>0.95)=0.733`; `Beta e`: `ln Z = 59.82, f(e>0.95)=0.0`; `σ_lin=2.0`: `58.53`; `σ_lin=0.2`: `64.29`; `P∈[10,5000]`: `60.97`) all show the same pattern.

### 1.2 Decisive Artefact & Close-Binary IPD Forensics (`1961338872041630720`)

| Test / Diagnostic | Quantitative Result | Interpretation |
|---|---|---|
| **Static scan-angle harmonic collapse (`2..0ψ` → `2..12ψ`)** | `k=0`: $\chi^2_0=489.65$ (`red=4.619`), $\Delta\chi^2_{\rm jump}=229.77$ (`7.48σ`)<br>`k=4`: $\chi^2_0=242.30$ (`red=2.423`), $\Delta\chi^2_{\rm jump}=115.77$ (`7.33σ`)<br>`k=6`: $\chi^2_0=171.81$ (`red=1.790`), $\Delta\chi^2_{\rm jump}=63.33$ (`5.85σ`)<br>`k=8`: $\chi^2_0=133.51$ (`red=1.451`), $\Delta\chi^2_{\rm jump}=30.78$ (`3.99σ`)<br>`k=10`: $\chi^2_0=96.91$ (`red=1.101`), $\Delta\chi^2_{\rm jump}=13.25$ (`2.53σ`)<br>**`k=12`: $\chi^2_0=85.68$ (`red=1.020`), $\Delta\chi^2_{\rm jump}=4.39$ (`0.73σ`)** | **DECISIVE KILL:** Pure static scan-angle harmonics (`2..12ψ`, zero time dependence) absorb `403.97` $\chi^2$ (`p < 10⁻⁷⁰`), reduce $\chi^2_{\rm red}$ to `1.020` (white noise), and annihilate the jump (`0.73σ`). A real `0.163 mas` jump injected on the same cadence keeps median $\Delta\chi^2 = 17.77$ (`q10 = 7.87`) under `2..12ψ`. |
| **Rotating close-binary IPD (`2..6ψ + dt·2..6ψ`) & pre/post `3ψ,5ψ`** | `dt·2..6ψ` halves jump (`63.33 → 28.35`, `3.95σ`); `ampl5` drops `6.1×` (`0.1044 → 0.0170 mas`) and `phase3` shifts `+16.6°` (`29.8° → 46.4°`) across `t_b` | Classic non-sinusoidal IPD S-curve of a partially resolved ~`50–250 mas` binary projected onto Gaia's 1D AL LSF (`FWHM ≈ 110 mas`) |
| **Gaia DR4 IPD / Spurious-Signal Telemetry** | **`ipd_gof_harmonic_amplitude = 0.2666`** (DR3: `0.0235`, **11.3× jump**; `phase = 44.0°`), **`astro_scanangle_sig35 = 11.93`** (`sig3 = 10.65, sig5 = 6.49`), **`phot_g_scanangle_sig24 = 7.87`**, **`phot_g_corr_ipd = -0.527`**, **`phot_g_corr_exf = +0.505`**, **`has_residual_image = True`** | Unambiguous Gaia DPAC signature of a partially resolved close companion |
| **Gate 12 / TDI gate / `g_class` / Photometry / Chromaticity** | `110/111` `gate=0`, `1/111` `gate=12` (pure `gate=0` refit: $\Delta\chi^2 = 63.39$); `g/BP/RP` Welch `p > 0.13`; `af_al_scatter_mas` correlates with AL residual (`r = -0.266, p = 0.0048`); chromaticity + `ac_rate` + `sub_pixel` refit $\Delta\chi^2 = 62.71$ | Not Gate 12; significant `af_al_scatter` correlation matches blended LSF distortion |
| **Leverage, Outliers & Deep Null (`K = 50,000`)** | `LOOV min = 4.45σ` (`visit 17`), `leave-2-visits-out = 3.55σ` ($\Delta\chi^2=25.35$), `clip 2.5σ MAD` (`4` pts) = `3.88σ`; `visit_wild_bootstrap` (`K=50,000`): **`2/50,000` exceed `F` (`p_star = 6.0e-5`, `42k` global `p = 1.000`)** | Correlated visit-level scan-angle residuals break global significance |
| **Independent Astrometry & Archives** | `DR4–DR3 ΔPM = 5.92σ` (`0.064 mas/yr`), `DR4–DR2 ΔPM = 4.25σ` (`0.169 mas/yr`), `GOF = 8.36`, `AEN = 0.051 mas`, `RUWE = 1.193` (DR3 `1.096`). Gaia DR4 RVS: `51` transits, `RV = -17.59 ± 0.45 km/s`, `rv_uwe = 1.16`, `rv_chisq_p = 0.073`, **`15/51` (`29.4%`) deblended RVS transits**, `vbroad = 10.2 ± 3.2 km/s` (`std = 9.7 km/s`). Pan-STARRS DR2 notes a `7`-det entry at `0.85"` (`r=13.56`, likely saturated halo/ghost). `0` hits in WDS/INT4/ORB6/SB9/APOGEE/LAMOST/GALAH/RAVE/MAST HST-JWST/ExoFOP (`TIC 468735983`: 0 img, 0 spec). | Fully consistent with an uncatalogued partially resolved wide-ish close binary (`ρ ~ 50–250 mas`, `a ~ 15–80 AU`, `K_1 ≲ 2 km/s` well within DR4 RVS `2.88 km/s` single-transit error) |

---

## Candidate 2: `Gaia DR4 1866662369619375744` (`TIC 428404807`) — **VERDICT: KILL**

Diagnostic figure: [`plots/adversarial_verify_1866662369619375744.png`](plots/adversarial_verify_1866662369619375744.png)

### 2.1 Bayesian Keplerian (`e ∈ [0, 0.99]`) & Model-Comparison Evidence

Nested sampling (`dynesty`, `nlive = 300–600`) + 4-chain `emcee` MCMC ($\hat{R} = [1.017, 1.015, 1.011, 1.019, 1.009]$, median $\tau_{\rm int} = 107.0$):

| Model (shared `2..6ψ` nuisance `X_0`) | Fixed-Floor `ln Z` | Fixed `ln B` vs Null | Fixed `χ²_MAP` / `BIC` | Free-Jitter `ln Z` | Free-Jit `ln B` vs Null | Free-Jit `χ²_MAP` / `BIC` |
|---|---:|---:|---:|---:|---:|---:|
| (a) `null` (`5p + 2..6ψ + gate/gc`) | `36.90 ± 0.00` | `0.00` | `116.25 / 187.93` | `35.07 ± 0.00` | `0.00` | `102.71 / 195.68` |
| (b) `jump` (`t_b, Δα*, Δδ`) | `45.12 ± 0.11` | `+8.21` | `78.64 / 164.67`* | `42.49 ± 0.13` | `+7.43` | `79.85 / 170.66` |
| (c) `kink` (`t_b, Δμ_α*, Δμ_δ`) | `37.97 ± 0.06` | `+1.07` | `98.99 / 185.01` | `35.48 ± 0.10` | `+0.41` | `100.24 / 191.04` |
| (d) `acc7` (smooth 2D accel) | `34.00 ± 0.00` | `-2.90` | `106.19 / 187.44` | `31.87 ± 0.00` | `-3.20` | `101.56 / 194.49` |
| (d') `jerk9` (accel + jerk) | `30.21 ± 0.00` | `-6.69` | `101.71 / 192.51` | `27.96 ± 0.00` | `-7.11` | `99.30 / 199.43` |
| (e) `kepler` (`P∈[5,10k] d, e∈[0,0.99]`) | `37.55 ± 0.09` | `+0.65` | `82.06 / 187.20` | `35.19 ± 0.11` | `+0.12` | `83.24 / 193.16` |
| (f) `kep_jump` (Kepler + jump) | `40.79 ± 0.12` | `+3.89` | `78.71 / 198.19` | `37.97 ± 0.14` | `+2.91` | `79.92 / 204.18` |
| (f') `kep_kink` (Kepler + kink) | `37.35 ± 0.09` | `+0.45` | `78.63 / 198.11` | `34.69 ± 0.12` | `-0.37` | `81.33 / 205.59` |

*\*Note: Continuous `t_b` hits `χ² = 78.64` ONLY by slicing through the middle of 6-hour `visit 17` (`t = 2411.12` [`+0.047 mas`] → `2411.30` [`-0.009 mas`] → `2411.37` [`-0.064 mas`]); the inter-visit step jump at `t_b = 2415.87 d` has **`χ² = 82.54` (`Δχ² = 33.71`)**.*

- **Keplerian Posterior (`2..6ψ`, free jitter):** Under Thiele–Innes (`σ = 0.5 mas`): `P = 6259 (+2615/-4062) d`, `e = 0.817 (+0.155/-0.451)` (`38.8%` with `e > 0.90`, `26.0%` with `e > 0.95`, `9.9%` with `e > 0.98`), `t_peri = 2384 d`, `a_0 = 0.498 mas`, `σ_jit = 0.0101 mas`. Under explicit Campbell log-uniform `a_0`: `P = 1454 d`, `e = 0.676` (`16.1%` > 0.90, `8.1%` > 0.95), `a_0 = 0.069 mas`, `ln Z = 38.19 ± 0.13` (`emcee`: `P = 1470 d`, `e = 0.658 [+0.210/-0.410]`, `a_0 = 0.066 mas`).
- **DECISIVE KILL #1 — Ordinary Eccentric Keplerian Orbits Beat the Step Jump in Maximum Likelihood & Fully Explain the Signal (and the `+4.4/+7.3` Bayes Factor for Jump is Proven to be an Occam Volume Artefact!):**
  - Exact profile-likelihood optimization across `e_max` (`P ∈ [5, 20000] d`):
    - `e_max = 0.50`: `Δχ² = 32.51` (`χ² = 83.74`, `P = 1333.4 d`, `t_p = 2375.1 d`) — within `1.2` of step!
    - **`e_max = 0.80`: `Δχ² = 36.05` (`χ² = 80.20`, `P = 1297.9 d`, `t_p = 2379.0 d`) — BEATS inter-visit jump (`82.54`) by `+2.34`!**
    - **`e_max = 0.90`: `Δχ² = 36.67` (`χ² = 79.58`, `P = 1275.0 d`, `t_p = 2409.5 d`) — BEATS jump by `+2.96`!**
    - **`e_max = 0.95`: `Δχ² = 37.33` (`χ² = 78.92`, `P = 1268.8 d`, `t_p = 2413.2 d`) — BEATS jump by `+3.62`!**
    - **`e_max = 0.99`: `Δχ² = 37.92` (`χ² = 78.32`, `P = 1263.1 d`, `t_p = 2412.7 d`) — BEATS even the intra-visit-sliced jump (`78.64`)!**
  - Post-Keplerian jump residual is **`0.725σ`** (zero!).
  - **Direct Synthetic Proof of Occam Confusion:** Injecting the exact `e = 0.95, P = 1268.8 d, a_0 = 0.248 mas` ordinary Keplerian binary onto `1866662369619375744`'s cadence with white noise (`3` independent trials) yields **`ln B(Jump − Kepler) = +7.82, +5.37, +1.31` (3/3 positive!)** under matched log-uniform amplitude priors, even though the TRUE data-generating model is Keplerian (`Δln L_max(J−K) = -1.17 to -2.27`). Even an `e = 0.80` binary injection produces `+1.02` in 1/3 trials. Thus `ln B(Jump − Kepler) = +4.44` (matched Campbell) / `+7.31` (Thiele–Innes) provides **zero evidence against an ordinary eccentric binary**.

### 2.2 Artefact, Deep-Null, Archive, & `3.23"` Neighbor Audit (`1866662369619375744`)

| Test / Diagnostic | Quantitative Result | Interpretation |
|---|---|---|
| **Instrumental / CCD / FoV / Scan-Angle Checks** | `119/119` `gate=0, g_class=2`; pure `5p` (`36.93, 5.30σ`) through `2..12ψ` (`27.83, 4.55σ`) and `dt·2,3,5ψ` (`35.23, 5.23σ`) all retain the signal; **both Gaia FoVs (`bit 15`) match identically**: `FoV 0` (`n=61`): `(-0.1755, +0.0607) mas`, `dc=17.04`; `FoV 1` (`n=58`): `(-0.1731, +0.0504) mas`, `dc=16.32`; all 9 AF CCDs agree in sign; chromaticity + `ac_rate` + `sub_pixel` refit $\Delta\chi^2 = 34.94$ (`5.27σ`); `g/BP/RP` clean; `361` batch peers show median `(+0.0008, +0.0026) mas`. | Clean of known Gaia instrumental / Gate 12 / scan-angle / FoV artefacts |
| **`3.23"` Neighbor (`1866662369610472576`)** | `sep = 3.232"` (`3.12"–3.38"` over 2014.5–2020.0), `G = 20.57` ($\Delta G = 6.36$, flux ratio `0.285%`), `plx = 1.27 ± 0.48` vs `3.51 ± 0.01 mas` (`4.6σ` mismatch), `PM` `159.3σ` mismatch, `31.0%` Poisson chance alignment at `b = -7.3°`; outside `0.35"` AL / `1.06"` AC window (`0` blended/contaminated transits). | **Ruled out** — unrelated faint background star; NOT the cause of the signal |
| **DECISIVE KILL #2 — Deep Nulls (`K=50k` & `300k`) & `42,281`-Star Trial Factor** | Under **pure white Gaussian noise** (`K=50,000`, `M_eff = 12.74` effective breakpoints), `obs_dc = 33.71` gives single-star `p_star = 6.10 × 10⁻⁷` → **`42,281`-star global `p_global = 0.0255` (`1.95σ` globally — fails even a 3σ bar!)**; initial `5.14σ` was inflated by ignoring `12.74×` LEE and dividing $F$ by `chi2_after_red = 0.817 < 1`. Under **`K=300,000` visit-wild-bootstrap**: **`4/300k` exceed `dc` (`p_global_42k = 0.705`)** and **`17/300k` exceed `F` (`p_global_42k = 1.000`)**. Removing just `2` visits (`visit 13 + 26`, 8/119 transits) drops `χ²_0_red` to **`0.982`** and `Δχ²` to **`18.63` (`3.41σ`)**. | **DECISIVE KILL:** Statistically insignificant globally across `42,281` stars once breakpoint look-elsewhere, error-floor variance, and visit correlation are accounted for |
| **Independent Astrometry & Archival Limits** | Gaia DR4 full 1,078-CCD AGIS: **`astrometric_gof_al = 0.655`**, `χ²/dof = 1117.85/1073 = 1.04`, **`AEN = 0.000 mas`**, **`RUWE = 1.014`** (DR3 `1.081`); `DR4–DR3 ΔPM = 2.03σ` (`0.027 mas/yr`), `DR4–DR2 ΔPM = 1.61σ` (`0.048 mas/yr`). Gaia DR4 RVS: `48` transits (`41` robust), `RV = -83.78 ± 1.16 km/s` (DR3 `-82.63`), `rv_mean_err_robust = 8.15 km/s`, `rv_uwe_robust = 2.18` (vs `batch-0554` `G≈14.2` peer median `2.87` — normal low-SNR scatter!), placing only a weak `K_1 ≲ 9–10 km/s` limit. `0` high-res imaging/RV observations in archives (`TIC 428404807`). | Independent astrometry shows zero excess noise (`GOF = 0.655`), and archival RVs/imaging easily allow a normal `P ≈ 3.5 yr, e ≈ 0.80–0.95` brown-dwarf / M-dwarf companion (`m_2 ≈ 20–40 M_Jup`, `ρ ≈ 8 mas`, `K_1 ≈ 0.5–1.5 km/s`) |

---

## 3. Archive Query Ledger (Explicit Reached vs. Failed Services)

| Service / Catalogue | Status | Result (Both Stars) |
|---|---|---|
| **ESA Gaia DR4 TAP** (`gaia_source`, `all_source_flags`, `spurious_signal`, `all_source_astrometry`, `all_source_photometry`, `all_source_rvs`, `ap_*`, `nss_*` + `supp` + `resolved_pair` + `optical_pair`, `astrometric_satellite_*`, `gaia_exoplanet_candidates`, `vari_*`) | **Reached (HTTP 200)** (transient 503 on `vari_summary` / 2 DR3 NSS tables; DR3 NSS verified via VizieR `I/357`) | `0` NSS/planet/variability hits; **crucial DR4 IPD/spurious-signal close-binary telemetry on `1961338872041630720`**; RVS stats on both |
| **ESA Gaia DR2 & DR3 TAP** (`gaia_source`, `dr2/dr3_neighbourhood`, `hipparcos2`/`tycho2` best neighbour) | **Reached (HTTP 200)** | Neither star in Hipparcos or Tycho-2 (`G = 12.35, 14.21`); DR2/DR3/DR4 ΔPM computed |
| **Harvard CfA VizieR (`28/31`–`30/31` catalogs)** — WDS, INT4, ORB6, SB9, Tokovinin MSC, El-Badry+2021, Kervella+2022 PMa, Brandt+2021 HGCA, SOAR speckle (Tokovinin+2021/2022, Ziegler+2021), APOGEE DR17, LAMOST DR7/DR9, RAVE DR6, GALAH DR3, SDSS DR16, TIC v8.2, Tycho-2, UCAC4, 2MASS, VSX, ASAS-SN, ZTF, Gaia DR3 `I/357` & `I/358`, ROSAT 2RXS, eROSITA eRASS1, GALEX (`1866` ok; `1961` timed out) | **Reached (HTTP 200)** | Photometric/astrometric IDs only (TIC, 2MASS, UCAC4, SDSS); **`0` known binaries, `0` external RV surveys, `0` speckle/AO imaging entries** |
| **MAST Observations (`15"` cone), Pan-STARRS DR2, IRSA AllWISE, ExoFOP-TESS (`TIC 468735983`, `TIC 428404807`), NASA Exoplanet Archive (`pscomppars`, `toi`, `cumulative`, `k2pandc`), IPAC NED** | **Reached (HTTP 200)** | `0` HST/JWST/Keck/VLT high-res imaging; `0` ExoFOP imaging/spectroscopy; `0` TOI/KOI/K2/confirmed planets; no WISE IR excess |
| **CDS Strasbourg primary SIMBAD/VizieR, Harvard CfA SIMBAD, ESA DataLink (`EPOCH_RV`/`RESIDUAL_IMAGE`), Gaia@AIP (`data-delivery`)** | **Unavailable / Timed out** (CDS 404 cybersecurity outage; SIMBAD-CfA, ESA DataLink, AIP read timeouts) | Explicitly logged; Gaia DR4 `all_source_rvs` summary stats (`51` / `48` transits) and `gaia_source`/`spurious_signal` still obtained live via ESA TAP |

---

## 4. Pipeline Lessons Learned (for Future `batch-0613+` Scans)

1. **Extend scan-angle whitening to at least `8ψ–12ψ` (and veto `ipd_gof_harmonic_amplitude > 0.10` or `astro_scanangle_sig35 > 5.0`)** inside `acceleration_anomaly` to prevent partially resolved close binaries like `1961338872041630720` from leaking into non-Keplerian jump flags.
2. **Enforce look-elsewhere-corrected global significance (`M_eff × N_stars`, without dividing $F$ by $\chi^2_{\rm after,red} < 1$)** and raise the automated Keplerian eccentricity cap from `0.92` to `0.99` (plus maximum-likelihood / BIC comparison rather than Occam-only `ln B` at modest S/N) to prevent low-S/N eccentric binary / trial-factor leakage like `1866662369619375744`.
