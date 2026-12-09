# Verification Report — Established Technosignature Pipelines (`technosig_pipelines`)

- **Test Dataset:** All 10 batches of the 5,000-star Gaia DR4 + AllWISE dataset (`/home/antigravity/pilot-5k-work`, 5,000 sample stars, 4,794 with `transits_clean.parquet`, 4,580 with AllWISE cross-match).
- **Command Executed:**
  ```bash
  python -m technosig_pipelines.run_all \
    --data-root /home/antigravity/pilot-5k-work \
    --out-dir pilot-5k/technosig-benchmark
  ```
- **Thresholds:** `significance >= 5.0` ($\sigma$) and global Benjamini–Hochberg FDR `bh_q < 0.01`.
- **Integrity:** Zero modifications to the existing brightening-only scatterer pipeline (`pipeline/`) or frozen Phase II/III outputs.

## Summary Results Across Methods

| Pipeline | Literature Basis | Stars Analyzed (`ok`) | Runtime (CPU) | Candidates ($\ge 5\sigma$, `q < 0.01`) | `neg_quiet_control` FP | `inst_scanangle` FP | Notable Control / Science Check |
|---|---|---:|---:|---:|---:|---:|---|
| **`transit_dimming`** | Kovács et al. (2002) BLS; Boyajian et al. (2016) | 4,743 / 4,794 | 247.75 s | **913** (524 BLS, 389 aperiodic) | 34 / 267 (12.7%) | 40 / 123 (32.5%) | Detects deep asymmetric dips (up to 25.0%) and short-period transits; scan-angle $2\psi,4\psi$ harmonics are not pre-whitened in `G`, explaining `inst_scanangle` hits. |
| **`astrometric_orbit`** | Halbwachs et al. (2023); Holl et al. (2023) | 4,719 / 4,794 | 331.57 s | **940** | **0 / 267 (0.0%)** | 41 / 120 (34.2%) | Recovers **5/5 `pos_vim_VIMO`** & **2/2 `pos_vim_VIMA4`**; 38.3% hit rate on `pilot_binary_ridge` vs 16.2% on `pilot_fgk_ms`. |
| **`dyson_ir_excess`** | Wright et al. (2014); Griffith et al. (2015); Suazo et al. (2024) | 3,596 / 5,000 | 3.03 s | **26** | **2 / 210 (0.95%)** | 1 / 68 (1.5%) | Photospheric locus $\sigma_{W1-W3} = 0.038\text{ mag}$, $\sigma_{W1-W4} = 0.270\text{ mag}$; flags 7/19 dusty/unresolved `pos_vim_*` stars ($\gamma_{\text{IR}} \approx 0.013\text{--}0.027$, $T_D \approx 330\text{--}600\text{ K}$). |

## Direct 50,000-Star Chunk Scaling
- **`dyson_ir_excess`:** ~30 s per 50,000-star chunk (CPU).
- **`transit_dimming`:** ~42 min per 50,000-star chunk (single-core CPU; trivially parallelizable by batch/star).
- **`astrometric_orbit`:** ~58 min per 50,000-star chunk (single-core CPU; trivially parallelizable by batch/star).
