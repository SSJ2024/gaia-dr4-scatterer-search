# Verification Report — Established Technosignature Pipelines (`technosig_pipelines`)

- **Test Dataset:** All 10 batches of the 5,000-star Gaia DR4 + AllWISE dataset (`/home/antigravity/pilot-5k-work`, 5,000 sample stars, 4,794 with `transits_clean.parquet`, 4,580 with AllWISE cross-match).
- **Thresholds:** `significance >= 5.0` ($\sigma$) and global Benjamini–Hochberg FDR `bh_q < 0.01`.
- **Integrity:** Zero modifications to `dyson_ir_excess` or the existing scatterer pipeline (`pipeline/`).

## Before vs. After Scan-Angle Fix (`transit_dimming` & `astrometric_orbit`)

### Fixes Applied
1. **`transit_dimming` ([detector.py](../../technosig_pipelines/transit_dimming/detector.py)):**
   - Pre-whitens $2\psi$ and $4\psi$ scan-angle harmonics on `G`-band flux via 3-iteration sigma-clipped WLS before BLS and aperiodic dip scoring (`r2_scan_24 <= 0.25` gate).
   - Vetoes BLS periods within $\pm 5\%$ of Gaia scan-law/annual harmonics (`0.25, 31.485, 62.97, 121.75, 182.625, 365.25` d).
   - Applies $K = 25$ time-slide empirical `emp_p < 0.05` veto on `>= 5σ` BLS candidates, and requires $\ge 2$ `5σ` visits + $\ge 3\%$ dip depth + `dim_asymmetry >= 0.5` for aperiodic Boyajian-style dips.
2. **`astrometric_orbit` ([fitter.py](../../technosig_pipelines/astrometric_orbit/fitter.py)):**
   - Pre-whitens $2\psi, 4\psi$ (plus $3\psi, 5\psi$ for $N \ge 24$, and $6\psi$ for $N \ge 28$) jointly with the 5-parameter single-star astrometric model via QR projection before Keplerian fitting.
   - Caps Stage 1 and Stage 2 orbital periods to `<= 1.05 * baseline` (full-orbit coverage) and vetoes Gaia scan-law/annual harmonic periods (`31.485, 62.97, 121.75, 182.625, 365.25` d).
   - Applies $K = 50$ time-slide empirical `emp_p < 0.05` veto on `>= 5σ` candidates.

### Before vs. After Control & Recovery Comparison

| Pipeline | Metric | Before Fix (`a76c0c3`) | After Fix |
|---|---|---:|---:|
| **`transit_dimming`** | Total candidates (`ok = 4,743`) | 913 (524 BLS, 389 aperiodic) | **123** (100 BLS, 23 aperiodic) |
| **`transit_dimming`** | `inst_scanangle` FP (`N = 123`) | 40 / 123 (32.5%) | **4 / 123 (3.3%)** |
| **`transit_dimming`** | `neg_quiet_control` FP (`N = 267`) | 34 / 267 (12.7%) | **7 / 267 (2.6%)** |
| **`transit_dimming`** | Deep asymmetric dips recovered | Yes (up to 25.0% depth) | **Yes** (23 deep asymmetric dips, 12–44% depth) |
| **`astrometric_orbit`** | Total candidates (`ok = 4,719` $\rightarrow$ `4,703`) | 940 | **679** |
| **`astrometric_orbit`** | `inst_scanangle` (`N = 120`) | 41 / 120 (34.2%) | **25 / 120 (20.8% total; 15 are `non_single_star != 0`, only 10 / 120 = 8.3% with `nss == 0`)** |
| **`astrometric_orbit`** | `neg_quiet_control` FP (`N = 267`) | 0 / 267 (0.0%) | **0 / 267 (0.0%)** |
| **`astrometric_orbit`** | `pos_vim_VIMO` / `pos_vim_VIMA4` | 5/5 & 2/2 | **5/5 & 2/2 (100%)** |
| **`astrometric_orbit`** | `pilot_binary_ridge` vs `pilot_fgk_ms` | 38.3% vs 16.2% | **30.3% (258/852) vs 11.2% (385/3,433)** |

## Summary Across All Three Pipelines (Current)

| Pipeline | Literature Basis | Stars (`ok`) | Runtime (CPU) | Candidates ($\ge 5\sigma$, `q < 0.01`) | `neg_quiet_control` FP | `inst_scanangle` FP |
|---|---|---:|---:|---:|---:|---:|
| **`transit_dimming`** | Kovács et al. (2002) BLS; Boyajian et al. (2016) | 4,743 / 4,794 | 424.92 s | **123** | 7 / 267 (2.6%) | 4 / 123 (3.3%) |
| **`astrometric_orbit`** | Halbwachs et al. (2023); Holl et al. (2023) | 4,703 / 4,794 | 521.78 s | **679** | **0 / 267 (0.0%)** | 10 / 120 (8.3% `nss==0`; +15 `nss!=0`) |
| **`dyson_ir_excess`** | Wright et al. (2014); Griffith et al. (2015); Suazo et al. (2024) | 3,596 / 5,000 | 3.03 s | **26** | **2 / 210 (0.95%)** | 1 / 68 (1.5%) |
