# Verification Report — Established Technosignature Pipelines (`technosig_pipelines`)

- **Test Dataset:** All 10 batches of the 5,000-star Gaia DR4 + AllWISE dataset (`/home/antigravity/pilot-5k-work`, 5,000 sample stars, 4,794 with `transits_clean.parquet`, 4,580 with AllWISE cross-match).
- **Thresholds:** `significance >= 5.0` ($\sigma$) and global Benjamini–Hochberg FDR `bh_q < 0.01`.
- **Integrity:** Zero modifications to `dyson_ir_excess` or the existing scatterer pipeline (`pipeline/`).

## 1. `astrometric_orbit` Scan-Angle Filter (`astro_scanangle_sig35`)
Added partial-arc catalog scan-angle veto (`scanangle_arc_veto = (P / baseline >= 0.98) and (astro_scanangle_sig35 >= 4.0)`) to [fitter.py](../../technosig_pipelines/astrometric_orbit/fitter.py):

| Metric | Before (`74ce611`) | After (`astro_scanangle_sig35` filter) |
|---|---:|---:|
| Total candidates (`ok = 4,703`) | 581 | **424** |
| `inst_scanangle` total (`N = 120`) | 19 / 120 (15.8%; 13 `nss!=0`) | **8 / 120 (6.7%; 7 `nss!=0`)** |
| **`inst_scanangle` (`nss == 0` only)** | **6 / 120 (5.0%)** | **1 / 120 (0.83%)** (`2181273534415281408`, clean `238.25 d` orbit) |
| `neg_quiet_control` FP (`N = 267`) | 0 / 267 (0.0%) | **0 / 267 (0.0%)** |
| `pos_vim_VIMO` / `pos_vim_VIMA4` | 5/5 & 2/2 | **5/5 & 2/2 (100%)** |
| `pilot_binary_ridge` vs `pilot_fgk_ms` | 26.9% vs 9.4% | **21.2% (181/852) vs 6.6% (227/3,433)** (3.2× enrichment) |

## 2. Parallel Execution Speedup (`--workers 2` on 2-Core VM)
Added `ProcessPoolExecutor` multiprocessing across stars in [detector.py](../../technosig_pipelines/transit_dimming/detector.py), [fitter.py](../../technosig_pipelines/astrometric_orbit/fitter.py), and [run_all.py](../../technosig_pipelines/run_all.py):

| Pipeline | Single-Core (`workers=1`) | Parallel (`workers=2`) | Speedup | Projected 50k Chunk (16 cores) |
|---|---:|---:|---:|---|
| **`transit_dimming`** | 424.92 s | **219.55 s** | **1.94×** | ~4.6 min |
| **`astrometric_orbit`** | 490.85 s | **239.55 s** | **2.05×** | ~5.4 min |
| **`dyson_ir_excess`** | 3.03 s | 3.03 s | — | ~30 s |

## 3. Cross-Method Candidate Matching (`cross_match.py`)
Cross-matched all 4 methods (`scatterer`, `transit_dimming`, `astrometric_orbit`, `dyson_ir_excess`) via [cross_match.py](../../technosig_pipelines/cross_match.py) into [cross_method_candidates.csv](cross_method_candidates.csv) and [cross_method_summary.json](cross_method_summary.json):

- **Total unique stars flagged:** **740** (`scatterer`: 274, `transit_dimming`: 123, `astrometric_orbit`: 424, `dyson_ir_excess`: 26).
- **Multi-method candidates ($\ge 2$ methods):** **98** (`40 pilot_fgk_ms`, `38 pilot_binary_ridge`, `15 pos_vim_*`, `5 inst_scanangle`, **`0 neg_quiet_control`**).
- **Flagged by $\ge 3$ methods:** **9** (`5 pilot_fgk_ms`, `2 pilot_binary_ridge`, `2 pos_vim_*`).
- **Pairwise overlaps:** `scatterer ∩ astrometric_orbit = 72`, `scatterer ∩ transit_dimming = 21`, `transit_dimming ∩ astrometric_orbit = 13`, `scatterer ∩ dyson_ir_excess = 8`, `transit_dimming ∩ dyson_ir_excess = 1`, `astrometric_orbit ∩ dyson_ir_excess = 1`.

## 4. Literature & Database Vetting (`vetting.py`)
Ran [vetting.py](../../technosig_pipelines/vetting.py) (`--cross-match-only --vetting`, `3.0"` proper-motion-propagated match radius, `16.1 s`) on all **740** unique candidates in [cross_method_candidates.csv](cross_method_candidates.csv), emitting [vetted_candidates.csv](vetted_candidates.csv), [unexplained_priority_candidates.csv](unexplained_priority_candidates.csv), and [vetting_summary.json](vetting_summary.json).

- **Overall:** **680 / 740 (91.9%) explained**, **60 / 740 (8.1%) unexplained** (priority shortlist).
- **Database Reachability:**
  - **Reachable & queried:** Gaia DR4 local variability/NSS (`740` rows), NASA Exoplanet Archive `pscomppars` (`6,476` rows, `1` match: `TOI-1823 b`), TESS `toi` (`8,175` rows, `3` matches), Kepler `cumulative` (`9,564` rows, `2` matches), K2 `k2pandc` (`4,086` rows, `0` matches).
  - **Gracefully skipped in sandbox:** Gaia DR4 TAP (`HTTP 400`), SIMBAD (`HTTP 404`), VizieR VSX/ZTF/ASAS-SN/Pan-STARRS/OGLE (`timeout`), NASA ADS (`ADS_API_TOKEN` not set).

### Vetting Breakdown by Method & Role

| Method | Total | Explained | Unexplained |
|---|---:|---:|---:|
| **`scatterer`** | 274 | 257 | **17** |
| **`transit_dimming`** | 123 | 105 | **18** |
| **`astrometric_orbit`** | 424 | 406 | **18** |
| **`dyson_ir_excess`** | 26 | 17 | **9** |

- **Controls:** `pos_vim_VIMF` **15/15 explained**, `pos_vim_VIML` **5/5 explained**, `pos_vim_VIMO` **5/5 explained**, `pos_vim_VIMA4` **2/2 explained**, `pos_microlens` **1/1 explained**, `pos_vim_VIMA2` `0/1 explained` (`non_single_star == 0` in sample table), `pilot_binary_ridge` **240/254 (94.5%) explained**, `pilot_fgk_ms` **380/421 (90.3%) explained**, `inst_scanangle` **23/26 explained**, `neg_quiet_control` **9/10 explained** (note: `8/10` carry `phot_variable_flag = VARIABLE` including `TOI-1823 b`, and `1/10` is `unexplained`).
