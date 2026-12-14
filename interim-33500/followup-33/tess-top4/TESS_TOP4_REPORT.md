# Archival TESS Verification of the Top 4 Gaia DR4 Planet Candidates (`followup-33`)

> **Scope & Epistemic Note:** This report tests the top four periodic transit/planet candidates from the 33-star follow-up (`interim-33500/followup-33/`) against all available archival **TESS QLP** lightcurves from MAST, plus **ExoFOP-TESS TOI/CTOI** catalog status and **Gaia DR4 42" crowding** checks. **No planet discovery or technosignature claim is made.**

---

## 1. Executive Summary

**All four (4 / 4) Gaia DR4 transit claims are decisively `refuted (no transit at Gaia ephemeris)` by archival TESS photometry**, and **none shows a confirmed repeating astrophysical transit at any refined period in `0.5–30 d`**:

- **ExoFOP TOI & CTOI Status (live HTTP 200 query):** **0 / 4** appear in the ExoFOP TOI catalog (8,183 entries) or CTOI catalog (5,139 entries).
- **TESS Photometric Sensitivity:** All four fields are clean and minimally crowded (`F_nb/F_* ≤ 0.011` within 21"; dilution factors `0.844–0.996`), with 4–8 QLP sectors (`15,618–38,174` cleaned cadences per star) covering **9–34 predicted Gaia transit windows each**. At Gaia's claimed depths (`0.53%–0.82%` = `5,330–8,190 ppm`), TESS had **`10.8σ–68.0σ` expected sensitivity** on every single star.
- **Exact Gaia Ephemeris Test:** Every star is **statistically flat (zero dimming)** at the Gaia ephemeris (`SNR = -3.46` to `-0.27`), placing **`3σ` depth upper limits of `218–1,528 ppm` (`0.022%–0.153%`)** — **3.6× to 22.8× shallower** than the claimed Gaia dips.
- **Local Period-Window (`P_Gaia ± 0.06 d`), Gaia Integer-Divisor (`Δt_Gaia / k`), and Blind BLS (`0.5–30 d`) Checks:** After applying standard TESS orbit-edge trimming (`0.40 d`) and `SAP_BKG` scattered-light masking, every remaining local or blind BLS peak (`SDE = 8.1–8.9`) fails **all three TESS vetting diagnostics**:
  1. **Multi-aperture background scaling (`LAG / SML = 1.74×–2.44×`):** Dip depth roughly doubles from the small QLP aperture (`SML`) to the large aperture (`LAG`), the textbook signature of residual Ecliptic-plane scattered light (Earthshine/Moonshine) rather than an on-target point-source transit.
  2. **Severe centroid shifts (`Cent = 6.2σ–50.7σ`)** and/or **odd–even mismatches (`O/E = 4.5σ–7.8σ`)**.
  3. **Shared instrumental timestamps across independent stars:** Both `TIC 25911027` and `TIC 436933277` have their deepest residual dip at the **exact same Sector 70/71 timestamp (`BTJD 3232.55`)**, while other sectors covering the same blind-BLS phases are flat.

---

## 2. Per-Star TESS Verification Table

Full machine-readable columns are stored in [`tess_top4_table.csv`](tess_top4_table.csv) and [`tess_top4_results.json`](tess_top4_results.json); 6-panel diagnostic figures are in [`plots/`](plots/).

| Rank | Gaia DR4 `source_id` | TIC ID | TOI / CTOI | QLP Sectors (Cadences) | 1-hr CDPP (ppm) | Gaia Claim (`P`, `dur`, `dep`) | Exp. TESS Depth (Exp. SNR) | Exact Gaia TESS Depth (`SNR`, `N_tr`) | `3σ` UL (ppm) | Secondary (`φ=0.5`) | Blind BLS Peak (`P`, `SDE`, `LAG/SML`, `Cent`) | Period Needs Refining? | Final Classification |
|---:|---|---|---|---:|---:|---|---|---|---|---|---|---|---|
| 1 | `57827306532537472` | `25911027` | None / None | `42,43,70,71` (21,061) | 1,698 | `8.4049 d`, `1.9 h`, `8,190 ppm` | `8,160 ppm` (`19.6σ`) | **`-446 ± 416 ppm`** (`-1.07σ`, `10` tr) | **1,248** (`6.5×` below) | `23 ± 415 ppm` (`0.06σ`) | `12.516 d`, `SDE=8.1`, `2.44×`, `34.2σ` (S71 ramp) | No | **`refuted (no transit at Gaia ephemeris)`** |
| 2 | `206354108918011776` | `21040224` | None / None | `19,59,73,86` (20,150) | 734 | `1.9974 d`, `3.6 h`, `5,330 ppm` | `4,964 ppm` (`68.0σ`) | **`-20 ± 73 ppm`** (`-0.27σ`, `34` tr) | **218** (`22.8×` below) | `17 ± 73 ppm` (`0.23σ`) | `12.585 d`, `SDE=8.6`, `1.74×`, `50.7σ` (S59/73 ramp) | No | **`refuted (no transit at Gaia ephemeris)`** |
| 3 | `116035452104873472` | `436933277` | None / None | `18,42,43,44,58,70,71,85` (38,174) | 1,912 | `11.4782 d`, `3.6 h`, `6,810 ppm` | `5,751 ppm` (`18.3σ`) | **`-158 ± 314 ppm`** (`-0.50σ`, `11` tr) | **942** (`6.1×` below) | `216 ± 288 ppm` (`0.75σ`) | `18.647 d`, `SDE=8.9`, `2.30×`, `6.2σ`, `O/E=4.5σ` | No | **`refuted (no transit at Gaia ephemeris)`** |
| 4 | `70416302354371712` | `427736762` | None / None | `18,42,43,44,71` (15,618) | 2,061 | `11.2812 d`, `1.9 h`, `6,200 ppm` | `5,517 ppm` (`10.8σ`) | **`-1,760 ± 509 ppm`** (`-3.46σ`, `9` tr) | **1,528** (`3.6×` below) | `161 ± 592 ppm` (`0.27σ`) | `29.286 d`, `SDE=8.5`, `1.84×`, `19.3σ` (S71 gap) | No | **`refuted (no transit at Gaia ephemeris)`** |

*Note on Sector 44 for `TIC 25911027`:* MAST TESScut lists Sector 44 footprint overlap, but neither MIT QLP nor TESS-SPOC extracted a Sector 44 lightcurve product (likely near CCD edge); Sectors `42, 43, 70, 71` still cover 10 predicted Gaia transit windows with `19.6σ` expected sensitivity. For `TIC 21040224`, MAST also provides a Sector 19 `TESS-SPOC` target pixel file alongside QLP Sectors `19, 59, 73, 86`.

---

## 3. Individual Star Assessments

### 3.1 Gaia DR4 `57827306532537472` (`TIC 25911027`, `T = 13.01`)
- **Data:** 4 QLP sectors (`42, 43` at 600 s; `70, 71` at 200 s; `21,061` clean cadences; `1-hr CDPP = 1,698 ppm`; `0` Gaia neighbors within `21"`, dilution `0.996`).
- **Exact Gaia Ephemeris (`P = 8.40493 d`, `t0 = 29.05416 BTJD`, `dur = 1.92 h`):** 10 transit windows covered. Expected depth `8,160 ppm` (`19.6σ`); measured **`-446 ± 416 ppm`** (`SNR = -1.07`), `3σ` upper limit **`1,248 ppm`** (`6.5×` below Gaia). Odd/even `-575 / -349 ppm` (`-0.27σ`); secondary `23 ± 415 ppm` (`0.06σ`).
- **Local Window (`8.405 ± 0.06 d`), Divisors (`Δt/k`), & Blind BLS (`0.5–30 d`):**
  - Best local peak (`P = 8.38530 d`, `2,886 ppm`, `6.33σ`) is driven by a single Sector 71 spike (`BTJD 3236.28`, `10,881 ppm`, while 6 other epochs are `0.2–1.7σ`) and grows `2.09×` from `SML` (`1,506 ppm`) to `LAG` (`3,143 ppm`).
  - Best blind BLS peak (`P = 12.51636 d`, `SDE = 8.11`) is a classic Sector 71 scattered-light ramp (`BTJD 3236.35` & `3248.86`, 1 TESS orbit apart; Sector 70 is flat `+777 / -885 ppm`), with `LAG / SML = 2.44×` (`4,978 / 2,036 ppm`) and **`Cent = 34.24σ`**.
- **Verdict:** **`refuted (no transit at Gaia ephemeris)`**. Plot: [`plots/tess_57827306532537472_TIC25911027.png`](plots/tess_57827306532537472_TIC25911027.png).

### 3.2 Gaia DR4 `206354108918011776` (`TIC 21040224`, `T = 11.91`)
- **Data:** 4 QLP sectors (`19` at 1800 s; `59, 73, 86` at 200 s; `20,150` clean cadences; ultra-quiet `1-hr CDPP = 734 ppm`; `contratio = 0.074`, dilution `0.931`).
- **Exact Gaia Ephemeris (`P = 1.99744 d`, `t0 = 80.60460 BTJD`, `dur = 3.65 h`):** **34 transit windows covered.** Expected depth `4,964 ppm` (**`68.0σ`**); measured **`-20 ± 73 ppm`** (`SNR = -0.27`), `3σ` upper limit **`218 ppm`** (**`22.8×` below Gaia**). Odd/even `20 / -60 ppm` (`0.56σ`); secondary `17 ± 73 ppm` (`0.23σ`).
- **Local Window (`1.997 ± 0.06 d`), Divisors (`Δt/k`), & Blind BLS (`0.5–30 d`):**
  - Best local peak (`P = 2.01935 d`, `462 ± 72 ppm`, `6.38σ`) is `11×` shallower than Gaia, scales `2.07×` with aperture (`SML/OPT/LAG = 261/462/539 ppm`), shows `Cent = 5.14σ`, and is flat across Sector 19.
  - Best blind BLS peak (`P = 12.58475 d`, `SDE = 8.61`, `n_tr = 2`) aligns two orbit-edge ramps (`BTJD 2912.49` S59 & `3290.00` S73) with `LAG / SML = 1.74×` and **`Cent = 50.71σ`**.
- **Verdict:** **`refuted (no transit at Gaia ephemeris)`**. Plot: [`plots/tess_206354108918011776_TIC21040224.png`](plots/tess_206354108918011776_TIC21040224.png).

### 3.3 Gaia DR4 `116035452104873472` (`TIC 436933277`, `T = 13.24`)
- **Data:** 8 QLP sectors (`18` at 1800 s; `42, 43, 44` at 600 s; `58, 70, 71, 85` at 200 s; `38,174` clean cadences; `1-hr CDPP = 1,912 ppm`; `0` Gaia neighbors within `21"`, dilution `0.844`).
- **Exact Gaia Ephemeris (`P = 11.47816 d`, `t0 = 36.45252 BTJD`, `dur = 3.65 h`):** 11 transit windows covered. Expected depth `5,751 ppm` (`18.3σ`); measured **`-158 ± 314 ppm`** (`SNR = -0.50`), `3σ` upper limit **`942 ppm`** (`6.1×` below Gaia). Odd/even `-155 / -160 ppm` (`0.01σ`); secondary `216 ± 288 ppm` (`0.75σ`).
- **Local Window (`11.478 ± 0.06 d`), Divisors (`Δt/k`), & Blind BLS (`0.5–30 d`):**
  - Best local peak (`P = 11.51667 d`, `2,074 ppm`) fails odd/even (`O/E = 7.78σ`), has `Cent = 4.68σ`, and is driven by the single `BTJD 3232.52` (`15,312 ppm`) Sector 70/71 scattered-light event shared with `TIC 25911027`.
  - Best blind BLS peak (`P = 18.64701 d`, `SDE = 8.94`) exhibits a bipolar down-then-up ringing profile (`-4.5 ppt` to `+4.0 ppt` in Panel 4), `LAG / SML = 2.30×` (`4,748 / 2,067 ppm`), `O/E = 4.51σ`, `Cent = 6.23σ`, with Sectors 18, 42, 44, and early 70 completely flat (`-152` to `+723 ppm`).
- **Verdict:** **`refuted (no transit at Gaia ephemeris)`**. Plot: [`plots/tess_116035452104873472_TIC436933277.png`](plots/tess_116035452104873472_TIC436933277.png).

### 3.4 Gaia DR4 `70416302354371712` (`TIC 427736762`, `T = 13.36`)
- **Data:** 5 QLP sectors (`18` at 1800 s; `42, 43, 44` at 600 s; `71` at 200 s; `15,618` clean cadences; `1-hr CDPP = 2,061 ppm`; dilution `0.890`).
- **Exact Gaia Ephemeris (`P = 11.28115 d`, `t0 = 35.32161 BTJD`, `dur = 1.92 h`):** 9 transit windows covered. Expected depth `5,517 ppm` (`10.8σ`); measured **`-1,760 ± 509 ppm`** (`SNR = -3.46`, slightly bright — zero dip), `3σ` upper limit **`1,528 ppm`** (`3.6×` below Gaia). Odd/even `-1,236 / -2,196 ppm` (`0.94σ`); secondary `161 ± 592 ppm` (`0.27σ`).
- **Local Window (`11.281 ± 0.06 d`), Divisors (`Δt/k`), & Blind BLS (`0.5–30 d`):**
  - Best local peak (`P = 11.29762 d`, `3,994 ppm`) fails odd/even (`-3.56σ`), scales `1.85×` with aperture (`SML/OPT/LAG = 2,557/3,994/4,722 ppm`), and is driven by a single Sector 71 event (`BTJD 3246.05`).
  - Best blind BLS peak (`P = 29.28635 d`, `SDE = 8.54`, `n_tr = 2`) sits immediately before a downlink gap (`BTJD 2455.22` & `3245.99`), with `LAG / SML = 1.84×` and **`Cent = 19.26σ`**.
- **Verdict:** **`refuted (no transit at Gaia ephemeris)`**. Plot: [`plots/tess_70416302354371712_TIC427736762.png`](plots/tess_70416302354371712_TIC427736762.png).

---

## 4. Pipeline Lesson for the 50,000-Star & 1M-Star Runs

The clean `4 / 4` refutation of our top Gaia periodic BLS candidates (`5.6–7.4σ`, `0.53–0.82%` depth, 2–4 Gaia dip visits) demonstrates an important statistical reality of sparse Gaia epoch photometry (`~50–80` epochs over 5 years):

1. **Look-Elsewhere Penalty in Sparse BLS:** Searching `33,500` stars × `~50,000` independent `(P, dur, t0)` BLS trials (`~1.7 × 10^9` effective trials) produces `5.5–7.5σ` chance alignments of 2–3 slightly low `0.4–0.9%` epochs (from starspots, faint-star red noise, or residual Gaia photometric scatter) — especially when **`n_visits_in_dip = 2`**, where *any* two low visits separated by `Δt` fold cleanly at hundreds of integer divisors `Δt / k`.
2. **Concrete Calibration Update:** Before scaling to 50k–1M stars, raise the `periodic_bls` reporting bar for sparse Gaia lightcurves to require **`n_visits_in_dip >= 4`** (or **`>= 3` with `BLS SNR >= 8.5σ` and `depth >= 1.5%`**), add the **mod-180° axial scan-angle veto (`R_ax_dip < 0.90`)**, and run an **automated MAST TESS QLP cross-check** on every surviving periodic candidate.
