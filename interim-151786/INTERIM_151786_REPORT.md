# Gaia DR4 Interim Analysis — 151,703 Unique Stars (`interim-151786`)

**Date:** 18 December 2026  
**New Scope:** `batch-0168`–`batch-0304` inclusive (`137` batches across `1m/chunk-002` [168–215] and `1m/chunk-003` [216–304]; `68,453` unique stars unpacked; `batch-0305` excluded).  
**Cumulative Scope:** Merged with `interim-83500` (`batch-0001`–`batch-0167`, `83,250` unique stars, `0` overlap) → **`151,703` cumulative unique stars** across `304` batches.  
**Scatterer Pipeline Version:** `v0.2.1-gate12-veto` (automatic TDI Gate 12 / Gate 0 saturation-boundary veto enabled).  
**Wording & Epistemic Policy:** *No technosignature claim is made. A scatterer hit means an unexplained off-axis scatterer, not technology. "Unexplained" means unexplained by the databases that could be reached. Candidates are not discoveries.*

---

## 1. Headline Numbers (New 68.5k vs. Cumulative 151,703)

| Metric | New 68.5k (`batch-0168`–`0304`) | `interim-83500` (`batch-0001`–`0167`) | **Cumulative (`batch-0001`–`0304`)** |
|---|---:|---:|---:|
| **Unique stars in sample** | **68,453** | 83,250 | **151,703** (`0` overlap) |
| **Scatterer (`v0.2.1-gate12-veto`) ok / dropped** | `65,293` / `3,160` | `79,404` / `3,846` | **`144,697` / `7,006`** |
| **Scatterer strict flags (explained / unexplained)** | **`0` (`0` / `0`)** | `4` (`4` / `0` under `v0.2.1`)* | **`4` (`4` / `0` unexplained)** |
| **Transit dimming ok / dropped / flags** | `65,483` / `2,970` / **`1,245`** | `79,615` / `3,635` / `1,623` | **`145,098` / `6,605` / `2,868`** |
| **Planet candidates surviving TESS** | **`0`** (`13` refuted, `9` no LC) | `0` (`22` refuted/rejected) | **`0`** (`35` refuted/rejected, `9` no LC) |
| **Astrometric orbit ok / dropped / flags** | `64,998` / `3,455` / **`5,747`** | `79,032` / `4,218` / `7,066` | **`144,030` / `7,673` / `12,813`** |
| **Dyson IR excess ok / dropped / flags** | `57,073` / `11,380` / **`89`** | `60,592` / `22,658` / `193` | **`117,665` / `34,038` / `282`** |
| **Unique stars flagged (≥1 method)** | **6,979** (`101` in ≥2, `1` in 3) | 8,745 (`161` in ≥2, `0` in 3) | **15,724** (`262` in ≥2, `1` in 3) |
| **Vetting — Automated explained / unexplained** | `6,489` / `490` | `8,179` / `566` | **`14,668` / `1,056`** |
| **Vetting — Post-SIMBAD-CfA & `v0.2.1` explained / unexplained** | **`6,519` / `460`** | `8,180` / `545` | **`14,699` / `1,005`** |
| **Clean follow-up shortlist (new)** | **`13`** (`8` orbits + `5` IR excess) | `5` clean surviving `followup-9` (`4` orbits + `1` IR excess) | **`18`** (`12` orbits + `6` IR excess) |

*Note on `interim-83500` scatterer row: In the earlier `v0.2.0` run, `interim-83500` had `24` strict flags (`12` explained + `12` unexplained Gate 12 artefacts). Re-evaluating with `v0.2.1-gate12-veto` (commit `2c217f3`) eliminates `12/12` unexplained Gate 12 flags and `8/12` Gate 12 explained flags, leaving `4` explained DR4 `VARI`/`NSS` flags and `0` unexplained.*

---

## 2. Scatterer VIM (`v0.2.1-gate12-veto`) Performance on 68,453 New Stars

- **Analysed `ok`:** `65,293` / `68,453` (`3,160` dropped for `< 15` hygiene-OK transits).
- **Calibration medians (`ok`):** AL RMS `0.0384 mas`, G RMS `2.586 mmag`, `rho_wf_star = +0.0034`.
- **Gate 12 veto impact:** Out of `277` stars passing the intermediate `>=5σ, emp_p < 0.01, mirror < 5σ, r_AL > 10 R_sun` tier, **`v0.2.1-gate12-veto` automatically rejected `171` (`61.7%`)** Gate 12/0 boundary artefacts, leaving `106` (`30` Track A, `76` Track B) for deep time slides.
- **Deep time slides (`K = 50,000 → 2,000,000`):** Four stars reached `0/200,000` exceedances and were escalated to **`K = 2,000,000`** permutations: three are known Gaia DR4 `NSS`/`VARI` stars (`572468258081400576`, `833475825840528000`, `846072209004642176`, `p = 5×10⁻⁷–1×10⁻⁶`), and one (`831510620608635904`, `G = 11.64`, `TB = 6.85σ`, `p = 5×10⁻⁷`) is an extreme single-transit `+5.87%` Gate-0 outlier (`gate12_boundary_regime = True`, `gate0_flux_rms_ratio = 13.9×`, `rho_wf_gate0 = +0.615`, `frac_illum_gate0 = 100%`, `max_frel_gated = 0.37%`). None passed global Benjamini-Hochberg FDR `q < 0.01` across `65,293` stars (`min BH q = 0.0163`).
- **Final strict scatterer flags (new-68.5k):** **`0` total, `0` unexplained.**

---

## 3. Dropped Stars Per Method (New 68.5k)

- **`scatterer`:** `3,160` dropped (`< 15` hygiene-OK transits).
- **`transit_dimming`:** `2,970` dropped (`2,257` zero hygiene-OK transits + `713` insufficient epochs).
- **`astrometric_orbit`:** `3,455` dropped (`2,257` zero hygiene-OK transits + `1,198` insufficient epochs).
- **`dyson_ir_excess`:** `11,380` dropped (`4,205` no AllWISE match + `7,175` failed WISE `ph_qual`/`cc_flags` quality gates).

---

## 4. Database Vetting & Unreachable Sources

- **Reachable & queried live:** Gaia DR4 sample metadata (`6,979` rows), ESA Gaia DR4 TAP (`6/6` `vari_*`/`nss_*` tables, `2,183` matched), NASA Exoplanet Archive (`6,488` rows), TESS TOI (`8,183` rows), Kepler KOI (`9,564` rows), K2 (`4,086` rows), **Harvard CfA SIMBAD mirror** (`simbad.harvard.edu/simbad/sim-tap/sync`, `490/490` HTTP 200, **data cutoff `2026-10-14`**), IRSA AllWISE (`16/16`), MAST Pan-STARRS DR2 (`16/16`), MAST TIC v8 + TESS QLP/SPOC (`22/22` checked), and Gaia DR3 `nss_*` (shortlist check).
- **Unreachable / degraded (must be noted when interpreting "unexplained"):**
  - **CDS Strasbourg primary SIMBAD TAP:** HTTP 404 (ongoing CDS Strasbourg cybersecurity incident).
  - **CDS Strasbourg VizieR (`VSX`, `ZTF`, `ASAS-SN`, `Pan-STARRS` VizieR, `OGLE`):** timed out.
  - **NASA ADS:** skipped (`ADS_API_TOKEN` not set).
- **Vetting outcomes (`new-68.5k`):** `6,979` unique flagged stars → `6,489` automated explained (`14` known exoplanets/TOIs/K2, including blind recoveries of hot Jupiter **XO-4 b** [`990291507088739072`, `7.26σ`] and **TIC 437041147 b** [`584627722811800192`, `8.34σ`]) + **`29` newly explained by Harvard CfA SIMBAD** (`24` orbits + `5` transits) + **`1` newly explained by Gaia DR3 NSS** (`884022368234665856`) = **`6,519` explained (`93.4%`)** and **`460` unexplained (`6.6%`)**.
- **Forensic breakdown of the `460` remaining unexplained stars:** `220` uncatalogued high-RUWE binaries (`RUWE > 1.4`), `106` scan-angle/IPD blend artefacts, `4` Galactic-plane WISE cirrus (`|b| < 10°`), `102` clean `transit_dimming` (audited below), `12` clean `astrometric_orbit` (`4` single-visit outliers + `8` clean orbits), and `16` clean `dyson_ir_excess` (`11` AllWISE/PS1/Gaia blends + `5` clean unblended IR-excess stars).

---

## 5. Archival TESS Check on Planet-Bar Dimming Candidates (`22` Stars)

Applying the `33,500`/`83,500` lesson (`4+` dip visits OR `3+` dips with `SNR >= 8.5` & `depth >= 1.5%`, `R_ax < 0.90`, `psi180_span >= 15°`, `LOV SNR >= 2.5`, clean gates/window-class), **`22` unexplained periodic dimming candidates** passed the Gaia bar and were checked against MAST TESS QLP/SPOC:

- **Refuted by TESS (`13 / 13` with archival TESS light curves):**
  - `10` flat-out refuted at the Gaia ephemeris (`8.7σ–98.0σ` expected TESS SNR; observed `−2.2σ` to `+2.0σ`).
  - `3` (`961747635476849920`, `539603924248266240`, `546160758759949952`) plus local-scan `559939769760425344` had their Gaia ephemerides refuted AND their unrelated blind TESS signals refuted as **off-target background blends / Sector 58 spacecraft-orbit artefacts** (`LAG/SML = 1.70–6.76`, anti-phase secondary / 2-epoch spikes).
- **No archival TESS QLP/SPOC light curve (`9 / 22`):** All 9 are faint (`T = 13.50–14.09`, beyond QLP's `T = 13.5` primary cutoff) with borderline `5.1σ–6.7σ`, `0.38%–0.65%` Gaia dips; classified honestly as `unverified_no_tess_lc` (not claimed as planet candidates).
- **Surviving TESS-verified planet candidates:** **`0` in `new-68.5k` (`0 / 44` cumulative across `151,703` stars).**

---

## 6. Clean Shortlist (`13` New Candidates — `8` Uncatalogued Orbits + `5` Unblended Dyson IR Excess)

*(Candidates are not discoveries; no technosignature claim is made. "Uncatalogued" is relative to reachable archives and Harvard CfA SIMBAD up to `2026-10-14`.)*

### A. Clean Uncatalogued Astrometric Orbits (`8` Stars)

| `source_id` | `G` | `d` (pc) | Sig | `P` (d) | `a0` (AU) | AL RMS Drop | `max_vis_χ²` | `RUWE` | DR4 `RV_rgof` | DR4–DR3 `dPM` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `880706378604221056` | 11.54 | 93.7 | 11.24σ | 1599.4 | 0.461 | −79.2% | 0.22 | — | 23.42 | 24.99σ |
| `858331488776414592` | 10.87 | 218.3 | 9.18σ | 147.7 | 0.035 | −39.5% | 0.27 | 1.20 | 12.30 | 6.31σ |
| `846077294245906688` | 12.88 | 193.1 | 9.11σ | 457.2 | 0.361 | −61.0% | 0.15 | — | 1.02 | 10.89σ |
| `559607751609306112` | 13.13 | 295.4 | 8.39σ | 1853.4 | 0.046 | −50.9% | 0.34 | 1.17 | — | 15.66σ |
| `604378383324816256` | 11.92 | 288.7 | 7.88σ | 1912.0 | 0.304 | −82.9% | 0.50 | — | 1.90 | 34.34σ |
| `737237080593304704` | 13.19 | 289.8 | 6.42σ | 25.9 | 0.031 | −42.9% | 0.22 | 1.09 | — | 0.92σ |
| `670041359471343616` | 14.76 | 316.2 | 6.11σ | 68.4 | 0.108 | −43.1% | 0.21 | 1.17 | — | 2.35σ |
| `843677472680850432` | 11.21 | 303.0 | 5.09σ | 28.6 | 0.490 | −26.8% | 0.33 | — | -0.47 | 7.94σ |

### B. Clean Unblended Dyson IR-Excess Candidates (`5` Stars)

All 5 pass live IRSA AllWISE (`ext_flg = 0`, `nb = 1`, no bright W3 neighbor `< 15"`), MAST Pan-STARRS DR2 (`0` optical neighbors `< 6"`), Gaia DR4 (`0` neighbors `< 6"`), and quiet single-star astrometry (`RUWE = 0.97–1.03`, `DR4–DR3 dPM = 0.17–1.21σ`). Warm debris disk vs. faint (`r > 21`) background dusty galaxy aligned inside the `6.5"` W3 beam must be distinguished by high-resolution `10 μm` imaging.

| `source_id` | AllWISE | `G` | `d` (pc) | `b` (°) | Sig | `ph_qual` | `z_W1W3` | `z_W1W4` | `T` (K) | `γ_IR` | `dPM` |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `844901091682648320` | `J114010.61+563128.4` | 14.53 | 287.1 | 58.0 | 11.54σ | `AAAU` | 11.54 | — | 100 | 0.2750 | 0.29σ |
| `634754045605308800` | `J093043.81+203147.8` | 13.97 | 264.3 | 43.9 | 8.71σ | `AAAC` | 8.35 | 2.49 | 340 | 0.0055 | 1.05σ |
| `863113745882193280` | `J114539.76+625356.2` | 13.64 | 282.9 | 52.6 | 5.61σ | `AAAC` | 4.92 | 2.71 | 230 | 0.0026 | 0.92σ |
| `813301986493904128` | `J093112.71+404125.2` | 13.72 | 315.5 | 46.9 | 5.09σ | `AABB` | 3.60 | 3.59 | 180 | 0.0040 | 1.21σ |
| `568956864618940800` | `J020150.45+811734.4` | 13.40 | 293.1 | 18.8 | 5.05σ | `AAAC` | 4.72 | 1.81 | 290 | 0.0018 | 0.17σ |
