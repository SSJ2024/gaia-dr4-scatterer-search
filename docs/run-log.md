# Run Log — Gaia DR4 Scatterer Search Phase II Pilot

## 2026-12-08 13:35–13:48 UTC (2026-12-09 00:05–00:18 ACDT) — Kickoff, Audit & Repo Init

- **Step 1 (Manuscript):** Downloaded and read all 16 pages of `manuscript.pdf` from Google Drive (`1VYcLlmAnqPuBu8FVtO4_s7fdjlr6NMV2`).
- **Step 2 (Instruction Audit & Live DR4 Schema Verification):**
  - Audited `antigravity-instructions.md` against `manuscript.pdf` and flagged 7 conflicts/gaps (most critically **C1**: 50,000-star brief vs. manuscript's 1,000–5,000-star Phase II pilot; **C2**: drop hard RUWE cut to preserve NSS/VIMs; **C3–C6**: 3 control families, time-slide & dimming-mirror nulls, full `M0..M3a/3b/3c` hierarchy, row-4 AF8 / 127-d trim / `G=13` window class / `gamma(Delta theta_AL)`, AllWISE/NEOWISE & `_supp` NSS tables).
  - Verified live Gaia DR4 TAP schema (`gea.esac.esa.int`), ESA DR4 Known Issues (2 Dec 2026), and official DataLink serialisation (`DATAMODEL_GAIA`, FITS, 50-source anonymous limit vs. 5,000 registered limit).
  - Identified infrastructure blocker: **Colab MCP is not connected** in this remote Antigravity environment (only `gdrive` and `github` plugins are active).
- **Step 3 (GitHub Repo):** Created private repository `SSJ2024/gaia-dr4-scatterer-search` and initialized folder skeleton, `.gitignore`, `README.md`, refined `docs/antigravity-instructions.md`, `docs/manuscript-audit.md`, `docs/handover-state.json`, and `docs/run-log.md`.
- **Next:** Complete server-side TAP verification & VIM shortlist, verify 1-star DataLink FITS retrieval, and await operator/Siam confirmations on Colab execution path & pilot scale (1k–5k vs. 50k) while proceeding with smoke/scale prep.

## 2026-12-08 14:15–14:52 UTC (2026-12-09 00:45–01:22 ACDT) — Step 4 Sample & Smoke-100 Complete

- **Step 4 (`00-sample/`, commit `e3b7887`, synced to Drive):**
  - 5,000 stratified FGK dwarfs (`G = 9.00–14.99`, med `11.29`, `D < 200 pc`, `ϖ/σ_ϖ > 10`): 3,611 `pilot_fgk_ms`, 941 `pilot_binary_ridge` (+0.75 mag), 267 `neg_quiet_control`, 150 `inst_scanangle`, 30 DR4 NSS VIMs (`16 VIMF`, `5 VIML`, `5 VIMO`, `2 VIMA4`, `2 VIMA2` from `_supp`), 1 `pos_microlens`. 700 stars (14.0%) have `RUWE > 1.4` (retained).
  - AllWISE (W1–W4) matched: 4,580 / 5,000 (91.6%).
- **Smoke-100 (`batches/smoke-100/`, commit `92617a5`, synced to Drive in 23.4 s):**
  - **Size & throughput:** 9.24 MB compressed FITS (`90.2 KB/star`) across 60 chunks (`chunk_size = 5`, `max_workers = 8`); ~18 min live uncached download wall time → est. ~45 MB & ~85–90 min per 500-star batch (~0.45 GB & ~15 hr for full 5,000 stars).
  - **Compute:** Unpack 14.2 s (0.14 s/star), CPU fit (`M0..M3a/3b` + 200 time-slides + dimming mirror) 10.42 s (`104.2 ms/star` → ~8.7 min CPU for all 5,000 stars).
  - **Empirical calibration (95/100 `status == ok`, 6,904 hygiene-ok transits):**
    - Quiet median `σ_AL(M1) = 0.0346 mas/FoV` (down to `0.0252 mas` at `G ∈ (12, 13]` — 2.3× better than manuscript's 0.08 mas forecast!).
    - Quiet median `σ_G = 2.611 mmag`, `ρ_wF = -0.0277`, intra-pair (106.5 min) AL corr `-0.1076`.
    - Row-4 AF8 rate: 1,360 / 9,852 (13.8%); TDI gate-switch rate: 29.9%; `g_class` switch: 6.2%; 9-AF coherence: 99.4%; two-FoV pair fraction: 64.7%.
    - Controls & dimming mirror: 0 false alarms (`>4σ` or `>5σ`) in `neg_quiet_control`, `inst_scanangle`, and dimming-side mirror (`ΔF_G < 0`). 0 candidates flagged at `≥5σ` + FDR `q < 0.01`.
  - **Injection–recovery on 25 real quiet stars:**
    - Null (`f = 0%`): **0.0%** FPR (`≥4σ` and `≥5σ`).
    - `1 AU, f = 8%`: **64.0%** recovery at `≥5σ` (median S/N 5.54, `r_AL/a_true = 0.799`).
    - `2 AU, f = 5%`: **52.0%** recovery at `≥5σ` (median S/N 5.47, `r_AL/a_true = 0.512`).
    - `5 AU, f = 3%`: **64.0%** recovery at `≥5σ` (median S/N 6.00, `r_AL/a_true = 0.664`).
- **Next:** Launching **1,000-star Scale Test (`batch-001` & `batch-002`)** via `flash` subagent (`pilot_batch_runner`) using clean 6-minute resumable download slices (`--mode download-slice --max-dl-sec 360`) to conserve Neon.

## 2026-12-08 14:52–16:32 UTC — Pilot `batch-001` Complete (500 stars; 1/10 batches)

- **Download & Throughput:** `44.675 MB` compressed FITS across 300/300 files (`87.26 KB/star`), unpacked in `69.17 s` (`40,281` joined transits across `499` stars; `33,952` hygiene-ok), synced to Google Drive in `64.7 s`.
- **Compute:** `51.15 s` CPU fit (`102.51 ms/star`, `n_slides = 200`); `476 / 499` analyzed `ok`.
- **Calibration (`batch-001`):**
  - Quiet median `σ_AL(M1) = 0.0336 mas/FoV`, `σ_G = 2.586 mmag`, `ρ_wF = -0.0005`, intra-pair AL corr `-0.1589`.
  - Gate-switch rate: `29.15%` (`0.2915`), `g_class` switch: `5.59%`, row-4 AF8 transits: `6,575`.
  - Controls & dimming mirror: 0 false alarms (`>4σ` or `>5σ`) in `neg_quiet_control` (35), `inst_scanangle` (18), or dimming mirror (`ΔF_G < 0`); 0 candidates flagged (`≥5σ` + global BH FDR `q < 0.01`, `r_AL > 10 R_sun`).

## 2026-12-08 16:32–16:41 UTC — Pilot `batch-002` Two-Strike Stop (32/300 FITS cached)

- **Slice 1 (`--max-dl-sec 360`):** Downloaded `32/300` FITS archives (`4.115 MB`, `8.04 KB/star`, `483.84 s`, `268` remaining).
- **Slice 2 (`--max-dl-sec 360`):** Hit the **Two-Strike Stop Rule** on wave 5 (`c011`–`c014`). All 8 concurrent POST requests to `https://gea.esac.esa.int/data-server/data` failed twice identically after ~10.6 s (`6.0 s` backoff):
  - `RuntimeError: Two-strike stop on c012/EPOCH_ASTROMETRY: ConnectionError: ('Connection aborted.', RemoteDisconnected('Remote end closed connection without response'))`
- **Action:** Stopped `batch-002` immediately per two-strike rule (`32/300` cached in `pilot-5k-work/batches/batch-002/raw/`), updated `docs/handover-state.json`, and escalated to coordinator.



## 2026-12-08 16:43 UTC (2026-12-09 03:13 ACDT) — Coordinator Audit of `batch-001` & `batch-002` ESAC Outage

- **Confirmed ESAC DataLink outage:** `curl https://gea.esac.esa.int/data-server/datalink/availability` returned empty/timed out at 16:42 UTC, confirming `batch-002` slice 2's two-strike `RemoteDisconnected` errors were caused by ESAC's server dropping connections (not a pipeline bug). Per the two-strike hard rule, `batch-002` remains cleanly paused at `32/300` cached FITS files on disk (`/home/antigravity/pilot-5k-work/batches/batch-002/raw/`).
- **Important Phase II Pipeline Calibration Finding (from `batch-001` positive VIM control):**
  - Positive control `source_id = 3636046921120692992` (`pos_vim_VIMO`) exhibited massive real signal (`al_rms_m1 = 2.451 mas`, `g_mmag_rms = 125.78 mmag`), yet scored `0.0` in Track A/B because `models.py` currently self-inflates per-star `sig_f_eff` via the star's own global MAD and `sig_w_eff` via its own `chi2_w0`.
  - **Fix for Phase III/IV freeze:** Replace per-star self-inflation with the empirically calibrated quiet-star noise floor `sigma_AL(G, gate)` (~0.028–0.052 mas) and `sigma_G(G)` (~1.7–3.1 mmag) now measured from `smoke-100` + `batch-001`! This directly fulfills Phase II's core calibration purpose (Table 5).
- **Blinded `batch-001` sub-threshold notes (no 5-sigma FDR candidates yet):**
  - Top Track B score: `5596489416318812160` (`pilot_fgk_ms`, Track B S/N `4.82`, `mirror = 0.0`).
  - Top Track A score: `244267541887632896` (`pilot_fgk_ms`, Track A S/N `4.07`, `m2_fixed Δχ² = 24.9`, `mirror = 0.0`).
- **Handover state:** Cleanly paused for morning / ESAC recovery. Next step when ESAC DataLink recovers (and outside Wed 9 Dec 08:00–18:00 CET / 17:30–03:30 ACDT maintenance): resume `batch-002` from its 32 cached FITS files (`--mode download-slice --batch-id batch-002`), then continue `batch-003`..`batch-010`.

## 2026-12-08 19:32 UTC (2026-12-09 06:02 ACDT) — Noise-Floor Fix Verified & `batch-002` Resumed

- **Pipeline fix (`v0.1.1-pilot-noisefloor` in `pipeline/models.py` & `pipeline/gpu_batch_fit.py`):**
  - Replaced per-star `chi2_w0`/MAD self-inflation of `sig_w_eff` and `sig_f_eff` with the empirically calibrated quiet-star noise floor from `smoke-100` + `batch-001` (`sigma_AL(G)` ∈ `[0.0281, 0.0521]` mas/FoV, median `0.034` mas; `sigma_G(G)` ∈ `[1.68, 3.06]` mmag, median `2.6` mmag).
  - **Verification on known DR4 orbital VIM `3636046921120692992` (`pos_vim_VIMO`):**
    - Track A S/N: `0.0` → **`223.69σ`** (`emp_p = 0.00498`, `f_ev = 1.28%`).
    - Track B S/N: `0.0` → **`123.93σ`** (`22` illuminated visits, `Δχ²_moving_vs_static = 9,495.6`).
    - `M2,fixed Δχ²`: `0.74` → **`5,862.6`**.
  - **Control audit (`batch-001`):**
    - `neg_quiet_control` (N=35): **0** `≥5σ` in Track A, Track B, or Mirror (max Track A `1.75σ`, Track B `1.80σ`).
    - `inst_scanangle` (N=18): **0** passing Track A `≥5σ` + `emp_p < 0.01` (empirical time-slide null rejected 5/5 raw harmonic outliers while retaining VIMO). Note for Phase III/IV: adding an empirical time-slide `emp_p` for Track B as well will similarly filter scan-angle controls in Track B.
  - **Injection–recovery on 25 real quiet `smoke-100` stars:**
    - `null_f0`: **0.0%** FPR (`≥4σ` and `≥5σ`).
    - `1 AU, f=8%`: **64.0%** at `≥5σ` (median S/N `9.02`); `2 AU, f=5%`: **60.0%** (median S/N `10.84`); `5 AU, f=3%`: **76.0%** (median S/N `20.98`).
  - Per hard rules, finished `batch-001` is preserved unchanged (`v0.1.0-dev`); `batch-002`..`010` run with `v0.1.1-pilot-noisefloor`.
- **ESAC DataLink status:** Confirmed `<available>true</available>` at 19:30 UTC (06:00 ACDT), ~11.5 hr ahead of the Wed 9 Dec 17:30 ACDT maintenance window.
- **Resuming:** `batch-002` from its 32/300 cached FITS files on `flash` subagent (`pilot_batch_runner`).

## 2026-12-08 19:32–19:41 UTC — Pilot `batch-002` Stopped (ESAC DataLink Outage; 32/300 FITS cached)

- **Resume attempt (`--mode download-slice --batch-id batch-002 --max-dl-sec 360`):**
  - Started with `32/300` cached FITS (`268` remaining, wave 1 = `c011`–`c014`, 8 concurrent POSTs).
  - **Attempt 1 (~270.6 s):** All 8 requests failed with `ReadTimeout: HTTPSConnectionPool(host='gea.esac.esa.int', port=443): Read timed out. (read timeout=270)`.
  - **Attempt 2 (~10.7 s after 6 s backoff):** All 8 requests failed with `ConnectionError: ('Connection aborted.', RemoteDisconnected('Remote end closed connection without response'))`.
  - **Attempt 3 (~200+ s elapsed at cancellation):** Hung without progress; `curl -m 15 https://gea.esac.esa.int/data-server/datalink/availability` returned `curl: (56) Recv failure: Connection reset by peer` at 19:40:56 UTC, confirming ESAC DataLink is down/dropping connections again.
- **Note on `pipeline/datalink_fetch.py`:** Because attempt 1 (`ReadTimeout`) and attempt 2 (`ConnectionError: RemoteDisconnected`) had different error signatures, `consecutive_same` stayed `1` instead of triggering the automatic `RuntimeError("Two-strike stop...")`, causing a 3rd attempt. Stopped the task manually at 19:41:20 UTC (`32/300` cached FITS intact in `/home/antigravity/pilot-5k-work/batches/batch-002/raw/`, 0 `.part` files) and escalated to coordinator.

## 2026-12-08 21:48–21:56 UTC (2026-12-09 08:18–08:26 ACDT) — Approved Gaia@AIP Mirror Exception (`v0.1.2-aip-parquet`) & Extended Parity Audit

- **Mirror Exception Recorded (approved by Siam):**
  - Because ESAC DataLink is unstable/dropping connections and enters planned maintenance Wed 9 Dec 17:30–03:30 ACDT, the **FITS-only rule is waived for `batch-002` through `batch-010`** in favour of the **Gaia@AIP mirror (`https://gaia.aip.de`)** delivering native lossless **Apache Parquet** (`response_format=parquet`, with VO metadata) via Daiquiri REST Data Delivery (`/query/api/jobs/` → `/download/data-delivery/`).
  - Raw `.parquet` files are stored as-downloaded in Google Drive (preserving exact server bytes and SHA-256 checksums, no FITS conversion) and seamlessly combined with the `32` cached ESAC `.fits.zip` files already on the VM in `batch-002/raw/`.
  - Concurrency capped at `--workers 4`, `120 s` HTTP timeouts, strict two-strike stop rule (`MAX_CONSECUTIVE_FAILURES = 2` total attempts). Flatiron Institute is designated as fallback mirror only if AIP fails (do not switch automatically).
- **Extended Bit-Exact Parity Audit (5 `batch-002` `c001` stars + 1 test star `2206811753548094592`):**
  - Compared cached ESAC `.fits.zip` vs. Gaia@AIP `.parquet` row-by-row on `batch-002` `c001` (`[4903310759719552, 18708847477120128, 21732641892553728, 43846878746420864, 65222759179728640]`):
    - `EPOCH_ASTROMETRY`: `304/304` exact `(source_id, transit_id)` match; `max |Δcentroid_pos_al| = 0.000e+00 mas`, `max |Δcentroid_pos_error_al| = 0.000e+00 mas`, `max |Δobs_time_tcb| = 0 ns`, `max |Δscan_pos_angle| = 0.000e+00 deg`, `0` gate/flag/g_class mismatches.
    - `EPOCH_PHOTOMETRY`: `273/273` exact match; `max |Δg_flux| = 0.000e+00`, `max |Δg_flux_error| = 0.000e+00`, `max |Δg_mag| = 0.000e+00`.
    - `EPOCH_PHOTOMETRY_CCD`: `273/273` exact match; `max |Δaf_flux| = 0.000e+00`.
  - End-to-end `join_and_apply_hygiene()` (`247` transits × `58` columns) and `analyze_single_star()` (`v0.1.1-pilot-noisefloor`): **0 differences (bit-for-bit identical)** across all 5 stars.
  - Mixed ESAC FITS (`astro` + `phot`) + Gaia@AIP Parquet (`ccd`) join verified cleanly on `batch-002` `c011` (`5` stars, `447` joined transits, `372` hygiene-ok, `99.55%` AF coherence).
- **Implementation:** Added `pipeline/aip_fetch.py`, unified FITS+Parquet unpacking in `pipeline/unpack_hygiene.py`, `--mirror aip` defaults in `pipeline/config.py` / `pipeline/run_batch.py` / `pipeline/tap_selection.py` / `pipeline/colab_phase2_pilot.ipynb` (synced to Drive).
- **Small-Slice Mirror Test (`batch-002`, `aip_p00` + `aip_c001`):**
  - Downloaded `4` Parquet files (`19.01 MB`, closing `c011`'s 5-star CCD gap + 25 uncached stars × 3 products; `36/87` total files now cached, `51` remaining across 17 chunks; `sum_request_sec = 43.55 s`).
  - Noted 1 transient HTTP `504` on polling `epoch_photometry_ccd` (Gaia@AIP high-traffic banner); upgraded `aip_fetch.py` to retry transient `502`/`503`/`504` poll GETs on the same job ID at `3 s` intervals instead of resubmitting new jobs.
  - Verified `aip_c001` unpack: `25/25` stars joined, `2,659` transits, `2,031` hygiene-ok, `429` row-4 AF8, `99.51%` AF coherence.
  - **Next:** Launching `flash` subagent (`pilot_batch_runner`) to complete `batch-002` (`--mirror aip --workers 4 --chunk-size 25`) and report back at the 1,000-star scale-test milestone.

## 2026-12-08 21:57–22:05 UTC — Pilot `batch-002` Gaia@AIP Two-Strike Stop (`70/87` raw files cached)

- **Slice (`--mode download-slice --batch-id batch-002 --mirror aip --workers 4 --chunk-size 25 --max-dl-sec 360`):**
  - Started from `36/87` cached files (`32` ESAC `.fits.zip` + `4` AIP `.parquet`, `51` remaining across `17` chunks).
  - **Wave 1 (`c002`–`c005`, `wall = 100.5 s`):** Completed all `12/12` Parquet files (`48/87` total, `81.61 MB` AIP cumulative). Note: `c005` had 1 transient `AIP TAP submit HTTP 504` (`61.2 s`) before succeeding on attempt 2.
  - **Wave 2 (`c006`–`c009`, `wall = 241.0 s`):** Completed all `12/12` Parquet files (`60/87` total, `141.33 MB` AIP cumulative).
  - **Wave 3 (`c010`–`c013`):** Completed `c011` (`3/3`), `c013` (`3/3`), and `EPOCH_ASTROMETRY` + `EPOCH_PHOTOMETRY` for both `c010` and `c012` (`+10` files total in wave 3), bringing cache to **`70/87` raw files** (`32` ESAC `.fits.zip` = `4,114,560` bytes + `38` AIP `.parquet` = `180,145,717` bytes = `175.72 MiB`; `0` `.part` files; `17` Parquet files remaining across `c010` CCD, `c012` CCD, and `c014`–`c018`).
  - **Two-Strike Stop (`c010` & `c012`):**
    - `c010` strike 1 (`84.8 s`): `RuntimeError: AIP DD stream epoch_photometry HTTP 504`; strike 2 (`70.0 s`): `RuntimeError: AIP DD create epoch_photometry_ccd HTTP 504`.
    - `c012` strike 1 (`83.8 s`): `RuntimeError: AIP DD stream epoch_photometry HTTP 504`; strike 2 (`132.3 s`): `RuntimeError: AIP DD create epoch_photometry_ccd HTTP 504`.
    - Raised `RuntimeError: Two-strike stop on Gaia@AIP c010: RuntimeError: AIP DD create epoch_photometry_ccd HTTP 504: <!DOCTYPE html>...` (note: `aip_fetch.py` currently retries HTTP `502`/`503`/`504` only on poll GETs, not on `DD create` POST or `DD stream` GET).
- **Action:** Stopped `batch-002` immediately per strict two-strike rule (no unauthorized fallback to ESAC or Flatiron), updated `docs/handover-state.json`, and escalated to coordinator.

## 2026-12-08 22:32–22:40 UTC — Pilot `batch-002` Complete (`500` stars; `2/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 360`):**
  - Completed remaining `17/87` Parquet files across `7` chunks (`c010` CCD, `c012` CCD, `c014`–`c018`) in a single `248.97 s` wall slice (`sum_request_sec = 374.41 s`, `3.71 GB/hr` slice throughput) with **0 HTTP `502`/`503`/`504` errors** at `--workers 2`.
  - Final raw cache: **`87/87` files** (`32` ESAC `.fits.zip` + `55` AIP `.parquet`), **`256.631 MB`** (`501.23 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `34.53 s` (`41,204` joined transits across `499` joined stars; `34,437` hygiene-ok; `6,803` row-4 AF8 transits; `29.28%` gate-switch; `6.29%` `g_class` switch; `99.34%` AF coherence; `65.92%` two-FoV pair fraction).
  - CPU fit: `53.31 s` (`106.83 ms/star`, `n_slides = 200`); `479 / 499` analyzed `ok` (`20` `insufficient_transits`).
  - Google Drive sync: `26.8 s` (`wall_sec_total = 90.09 s` for cached batch run).
- **Calibration (`batch-002`):**
  - Quiet median `σ_AL(M1) = 0.0346 mas/FoV`, `σ_G = 2.073 mmag`, `ρ_wF = -0.0044`, intra-pair AL corr `-0.1215`.
- **Controls & Candidates (`batch-002`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 25` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 2.41`, `max TB = 2.77`, `max Mir = 2.83`).
  - `inst_scanangle` (`N = 13` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.0995`); **1** (`2201943219139769728`) flagged via `track_b_snr = 14.41` (Track B lacks empirical time-slide `emp_p` / mirror veto in `v0.1.1`).
  - Positive controls: `2054551245900212096` (`pos_microlens`, `TA = 9.37σ`, `phot = 42.28σ`, `TB = 16.18σ`, `Mir = 0.00σ`) and `5661733233706488832` (`pos_vim_VIMO`, `TA = 5.86σ`, `TB = 38.08σ`, `Mir = 102.20σ`).
  - Global BH FDR (`q < 0.01`) + `Track A ≥ 5σ`: **0** candidates (`min global_bh_q = 0.4319` at `n_slides = 200`). Flagged in `candidates.csv` via `track_b_snr ≥ 5` & `r_AL > 10 R_sun`: **26** total (`24` non-control: `17 pilot_fgk_ms`, `6 pilot_binary_ridge`, `1 inst_scanangle`, plus `2` positive controls; `8/26` also show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `2/10` batches done (`batch-001`, `batch-002`; `955` stars `ok`), `0.3105 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `26` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-003`.

## 2026-12-08 22:41–22:59 UTC — Pilot `batch-003` Complete (`500` stars; `3/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 360`):**
  - Completed `60/60` Parquet files across `20` chunks in 3 clean slices (`384.04 s` + `380.01 s` + `128.29 s` = `892.34 s` download wall) with **0 HTTP errors**.
  - Total raw cache: **`273.766 MB`** (`534.70 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `29.04 s` (`39,749` joined transits across `500` stars; `32,916` hygiene-ok; `6,857` row-4 AF8 transits; `28.83%` gate-switch; `6.23%` `g_class` switch; `99.35%` AF coherence; `64.61%` two-FoV pair fraction).
  - CPU fit: `48.43 s` (`96.86 ms/star`, `n_slides = 200`); `464 / 500` analyzed `ok` (`36` `insufficient_transits`).
  - Google Drive sync: `20.4 s` (`wall_sec_total = 79.40 s` for cached batch run).
- **Calibration (`batch-003`):**
  - Quiet median `σ_AL(M1) = 0.0331 mas/FoV`, `σ_G = 2.323 mmag`, `ρ_wF = -0.0182`, intra-pair AL corr `-0.1469`.
- **Controls & Candidates (`batch-003`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 20` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 1.91`, `max TB = 2.07`, `max Mir = 2.04`).
  - `inst_scanangle` (`N = 12` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.3035`); `2` flagged via Track B (`≥5σ`).
  - Positive controls: `3 pos_vim_VIMF` + `1 pos_vim_VIMO` (all `4/4` flagged via Track B `18.74σ–86.93σ`).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min global_bh_q = 0.5883`). Batch `candidates.csv`: `33` (`29` non-control: `15 pilot_fgk_ms`, `12 pilot_binary_ridge`, `2 inst_scanangle`, plus `4` VIM controls; `24/33` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `3/10` batches done (`1,419` stars `ok`), `0.5843 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `59` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-004`.

## 2026-12-08 22:59–23:20 UTC — Pilot `batch-004` Complete (`500` stars; `4/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 360`):**
  - Completed `60/60` Parquet files across `20` chunks in 3 slices (`368.53 s` + `391.42 s` + `277.82 s` = `1,037.77 s` download wall; 1 transient `c019` `HTTP 400` table-name collision resolved on retry 2/2).
  - Total raw cache: **`276.645 MB`** (`540.32 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `30.57 s` (`40,983` joined transits across `500` stars; `33,857` hygiene-ok; `6,667` row-4 AF8 transits; `29.68%` gate-switch; `5.82%` `g_class` switch; `99.30%` AF coherence; `65.59%` two-FoV pair fraction).
  - CPU fit: `52.00 s` (`104.00 ms/star`, `n_slides = 200`); `474 / 500` analyzed `ok` (`26` `insufficient_transits`).
  - Google Drive sync: `23.1 s` (`wall_sec_total = 84.32 s` for cached batch run).
- **Calibration (`batch-004`):**
  - Quiet median `σ_AL(M1) = 0.0335 mas/FoV`, `σ_G = 2.313 mmag`, `ρ_wF = -0.0134`, intra-pair AL corr `-0.1259`.
- **Controls & Candidates (`batch-004`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 29` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 2.17`, `max TB = 2.41`, `max Mir = 1.51`).
  - `inst_scanangle` (`N = 10` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.3433`); `2` flagged via Track B (`≥5σ`).
  - Positive controls: `6 pos_vim_VIMF` (`5/6` flagged via Track B `6.07σ–26.80σ`; 1 at `TB = 2.79σ`).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min global_bh_q = 0.5540`). Batch `candidates.csv`: `32` (`27` non-control: `15 pilot_fgk_ms`, `10 pilot_binary_ridge`, `2 inst_scanangle`, plus `5` `pos_vim_VIMF`; `18/32` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `4/10` batches done (`1,893` stars `ok`), `0.8610 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `91` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-005`.

## 2026-12-08 23:20–23:31 UTC — Pilot `batch-005` Complete (`500` stars; `5/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 360`):**
  - Completed `60/60` Parquet files across `20` chunks in 2 clean slices (`423.56 s` + `42.79 s` = `466.35 s` download wall) with **0 HTTP errors**.
  - Total raw cache: **`269.760 MB`** (`526.87 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `29.71 s` (`40,214` joined transits across `500` stars; `34,111` hygiene-ok; `6,458` row-4 AF8 transits; `28.28%` gate-switch; `6.57%` `g_class` switch; `99.41%` AF coherence; `65.11%` two-FoV pair fraction).
  - CPU fit: `52.07 s` (`104.14 ms/star`, `n_slides = 200`); `478 / 500` analyzed `ok` (`22` `insufficient_transits`).
  - Google Drive sync: `25.8 s` (`wall_sec_total = 83.52 s` for cached batch run).
- **Calibration (`batch-005`):**
  - Quiet median `σ_AL(M1) = 0.0339 mas/FoV`, `σ_G = 2.314 mmag`, `ρ_wF = -0.0003`, intra-pair AL corr `-0.1476`.
- **Controls & Candidates (`batch-005`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 24` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 2.43`, `max TB = 1.47`, `max Mir = 1.93`).
  - `inst_scanangle` (`N = 10` ok): `1` flagged via Track B (`134.89σ`; `min emp_p = 0.00498`, though batch & global BH `q ≥ 0.396`).
  - Positive controls: `2 pos_vim_VIMF`, `2 pos_vim_VIML`, `1 pos_vim_VIMA4` (all `5/5` flagged via Track B `13.33σ–81.22σ`).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min global_bh_q = 0.5129`). Batch `candidates.csv`: `32` (`27` non-control: `18 pilot_fgk_ms`, `8 pilot_binary_ridge`, `1 inst_scanangle`, plus `5` VIM controls; `18/32` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `5/10` batches done (`2,371` stars `ok`), `1.1307 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `123` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-006`.

## 2026-12-08 23:31–23:41 UTC — Pilot `batch-006` Stopped (`4/60` Parquet cached; Gaia@AIP CCD Queue Timeout)

- **Slice 1 (`--mode download-slice --batch-id batch-006 --mirror aip --workers 2 --chunk-size 25 --max-dl-sec 360`):**
  - `c001` and `c002` completed `EPOCH_ASTROMETRY` (`6.69 MB`, `7.71 MB`) and `EPOCH_PHOTOMETRY` (`1.02 MB`, `1.22 MB`) = **`4/60` Parquet files (`16.65 MB`)**, `0` `.part` files.
  - **Attempt 1/2 failures:** Both chunks failed on `EPOCH_PHOTOMETRY_CCD`:
    - `[AIP:c001] failure (1/2) after 347.2s: TimeoutError: AIP DD epoch_photometry_ccd stayed QUEUED > 240s`
    - `[AIP:c002] failure (1/2) after 405.6s: TimeoutError: AIP DD epoch_photometry_ccd stayed QUEUED > 240s`
  - **Attempt 2/2 stall:** Both chunks remained queued on `epoch_photometry_ccd` through ~593s wall time (command killed by runner timeout with `exit code -1` at `23:40:59 UTC`, ~240s into `c001` attempt 2).
- **Action:** Per Rule 4 (strict two-strike stop & no unauthorized fallback), stopped `batch-006` immediately without a 3rd retry or switching mirrors, updated `docs/handover-state.json` and `docs/run-log.md`, and escalated to coordinator.

## 2026-12-08 23:52–2026-12-09 00:06 UTC — Pilot `batch-006` Complete (`500` stars; `6/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 300`, `ca52b6b`):**
  - Resumed from `4/60` cached Parquet files (`16.65 MB`) and completed `60/60` Parquet files across `20` chunks in 2 slices (`320.14 s` + `311.86 s` = `632.00 s` resumed download wall; 1 transient `c004` `HTTP 504` on `/query/` resolved on attempt 2/2).
  - Total raw cache: **`275.792 MB`** (`538.66 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `31.61 s` (`40,377` joined transits across `500` stars; `33,242` hygiene-ok; `6,752` row-4 AF8 transits; `29.93%` gate-switch; `7.05%` `g_class` switch; `99.25%` AF coherence; `64.72%` two-FoV pair fraction).
  - CPU fit: `53.37 s` (`106.74 ms/star`, `n_slides = 200`); `465 / 500` analyzed `ok` (`35` `insufficient_transits`).
  - Google Drive sync: `30.2 s` (`wall_sec_total = 87.15 s` for cached batch run).
- **Calibration (`batch-006`):**
  - Quiet median `σ_AL(M1) = 0.0337 mas/FoV`, `σ_G = 2.303 mmag`, `ρ_wF = -0.0050`, intra-pair AL corr `-0.1410`.
- **Controls & Candidates (`batch-006`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 27` ok): **0** `>4σ` or `>5σ` in Track A or Dimming Mirror (`max TA = 3.16`, `max Mir = 1.63`); `1` star at `TB = 6.00σ` (`r_AL <= 10 R_sun`, not flagged in `candidates.csv`).
  - `inst_scanangle` (`N = 14` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`max TA = 3.06`); `2` flagged via Track B (`≤15.85σ`).
  - Positive controls: `1 pos_vim_VIMA2` (`TA = 9.46σ`, `TB = 11.38σ`) and `1 pos_vim_VIMF` (`TA = 5.61σ`, `TB = 14.73σ`), both `2/2` flagged.
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min BH q = 1.0000` at `n_slides = 200`). Batch `candidates.csv`: `32` (`30` non-control: `13 pilot_fgk_ms`, `15 pilot_binary_ridge`, `2 inst_scanangle`, plus `2` VIM controls; `18/32` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `6/10` batches done (`2,836` stars `ok`), `1.4065 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `155` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-007`.

## 2026-12-09 00:06–00:17 UTC — Pilot `batch-007` Complete (`500` stars; `7/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 300`):**
  - Completed `60/60` Parquet files across `20` chunks in 2 clean slices (`376.79 s` + `97.81 s` = `474.60 s` download wall) with **0 HTTP errors**.
  - Total raw cache: **`275.882 MB`** (`538.83 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `30.59 s` (`40,915` joined transits across `500` stars; `34,442` hygiene-ok; `6,851` row-4 AF8 transits; `30.41%` gate-switch; `6.57%` `g_class` switch; `99.39%` AF coherence; `65.75%` two-FoV pair fraction).
  - CPU fit: `52.68 s` (`105.36 ms/star`, `n_slides = 200`); `479 / 500` analyzed `ok` (`21` `insufficient_transits`).
  - Google Drive sync: `29.5 s` (`wall_sec_total = 85.11 s` for cached batch run).
- **Calibration (`batch-007`):**
  - Quiet median `σ_AL(M1) = 0.0334 mas/FoV`, `σ_G = 2.447 mmag`, `ρ_wF = -0.0120`, intra-pair AL corr `-0.1171`.
- **Controls & Candidates (`batch-007`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 34` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 3.11`, `max TB = 3.75`, `max Mir = 2.58`).
  - `inst_scanangle` (`N = 7` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.07463`); `3` flagged via Track B (`≤30.99σ`).
  - Positive controls: `3 pos_vim_VIMF` (all `3/3` flagged via Track B `≤47.88σ`).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min batch BH q = 0.5958` at `n_slides = 200`). Batch `candidates.csv`: `27` (`24` non-control: `10 pilot_fgk_ms`, `11 pilot_binary_ridge`, `3 inst_scanangle`, plus `3` `pos_vim_VIMF`; `14/27` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `7/10` batches done (`3,315` stars `ok`), `1.6824 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `182` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-008`.

## 2026-12-09 00:17–00:30 UTC — Pilot `batch-008` Complete (`500` stars; `8/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 300`):**
  - Completed `60/60` Parquet files across `20` chunks in 2 clean slices (`303.20 s` + `305.35 s` = `608.55 s` download wall; 1 transient `c012` `HTTP 504` on DD stream resolved cleanly on 15 s backoff).
  - Total raw cache: **`275.381 MB`** (`537.85 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `30.50 s` (`40,609` joined transits across `500` stars; `33,695` hygiene-ok; `6,893` row-4 AF8 transits; `31.15%` gate-switch; `7.08%` `g_class` switch; `99.25%` AF coherence; `65.21%` two-FoV pair fraction).
  - CPU fit: `50.96 s` (`101.92 ms/star`, `n_slides = 200`); `471 / 500` analyzed `ok` (`29` `insufficient_transits`).
  - Google Drive sync: `27.9 s` (`wall_sec_total = 83.32 s` for cached batch run).
- **Calibration (`batch-008`):**
  - Quiet median `σ_AL(M1) = 0.0337 mas/FoV`, `σ_G = 2.269 mmag`, `ρ_wF = +0.0068`, intra-pair AL corr `-0.1629`.
- **Controls & Candidates (`batch-008`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 24` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 1.97`, `max TB = 2.26`, `max Mir = 3.79`).
  - `inst_scanangle` (`N = 10` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.12935`); `3` flagged via Track B (`≤136.51σ`).
  - Positive controls: `1 pos_vim_VIMF` (`TA = 9.88σ`, `TB = 26.93σ`, flagged).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min batch BH q = 0.7811` at `n_slides = 200`). Batch `candidates.csv`: `28` (`27` non-control: `15 pilot_fgk_ms`, `9 pilot_binary_ridge`, `3 inst_scanangle`, plus `1` `pos_vim_VIMF`; `14/28` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `8/10` batches done (`3,786` stars `ok`), `1.9578 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `210` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-009`.

## 2026-12-09 00:30–00:48 UTC — Pilot `batch-009` Complete (`500` stars; `9/10` batches)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 300`):**
  - Completed `60/60` Parquet files across `20` chunks in 3 slices (`363.23 s` + `418.09 s` + `100.19 s` = `881.51 s` download wall; 2 transient `c017` `HTTP 504`s on DD create/stream resolved cleanly on 15 s backoff).
  - Total raw cache: **`277.229 MB`** (`541.46 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `30.76 s` (`41,088` joined transits across `500` stars; `34,087` hygiene-ok; `6,953` row-4 AF8 transits; `29.38%` gate-switch; `5.93%` `g_class` switch; `99.38%` AF coherence; `64.55%` two-FoV pair fraction).
  - CPU fit: `51.48 s` (`102.96 ms/star`, `n_slides = 200`); `472 / 500` analyzed `ok` (`28` `insufficient_transits`).
  - Google Drive sync: `27.9 s` (`wall_sec_total = 84.09 s` for cached batch run).
- **Calibration (`batch-009`):**
  - Quiet median `σ_AL(M1) = 0.0331 mas/FoV`, `σ_G = 2.403 mmag`, `ρ_wF = -0.0110`, intra-pair AL corr `-0.1349`.
- **Controls & Candidates (`batch-009`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 15` ok): **0** `>4σ` or `>5σ` in Track A, Track B, or Dimming Mirror (`max TA = 3.20`, `max TB = 3.15`, `max Mir = 1.63`).
  - `inst_scanangle` (`N = 13` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.01493`); **0** flagged via Track B (`max TB = 0.82`).
  - Positive controls: `2 pos_vim_VIML`, `1 pos_vim_VIMO` (all `3/3` flagged via Track B `≤110.44σ`), `1 pos_vim_VIMA2` (`TB = 32.95σ`, `r_AL ≤ 10 R_sun`).
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min batch BH q = 0.5871` at `n_slides = 200`). Batch `candidates.csv`: `34` (`31` non-control: `21 pilot_fgk_ms`, `10 pilot_binary_ridge`, plus `3` VIM controls; `22/34` show `mirror_dim_astrom_snr ≥ 5`).
- **Cumulative Pilot Totals (`pilot-manifest.json`):** `9/10` batches done (`4,258` stars `ok`), `2.2350 GB` in Drive (incl. `smoke-100`), `0.0` Colab compute units, `244` candidates in `candidates.csv` (`0` at `Track A ≥ 5σ` + BH `q < 0.01`). Next: `batch-010`.

## 2026-12-09 00:48–01:01 UTC — Pilot `batch-010` Complete (`500` stars; `10/10` batches — `pilot-5k` COMPLETE!)

- **Download (`--mirror aip --workers 2 --chunk-size 25 --max-dl-sec 300`):**
  - Completed `60/60` Parquet files across `20` chunks in 2 clean slices (`313.59 s` + `278.42 s` = `592.01 s` download wall) with **0 HTTP errors**.
  - Total raw cache: **`269.330 MB`** (`526.03 KB/star`).
- **Unpack, Fit & Drive Sync (`--mode batch`, `v0.1.1-pilot-noisefloor`):**
  - Unpack: `29.83 s` (`39,458` joined transits across `499` stars; `32,530` hygiene-ok; `6,655` row-4 AF8 transits; `29.65%` gate-switch; `6.10%` `g_class` switch; `99.32%` AF coherence; `64.69%` two-FoV pair fraction).
  - CPU fit: `50.95 s` (`102.10 ms/star`, `n_slides = 200`); `470 / 499` analyzed `ok` (`29` `insufficient_transits`).
  - Google Drive sync: `29.1 s` (`wall_sec_total = 82.49 s` for cached batch run).
- **Calibration (`batch-010`):**
  - Quiet median `σ_AL(M1) = 0.0334 mas/FoV`, `σ_G = 2.473 mmag`, `ρ_wF = -0.0166`, intra-pair AL corr `-0.1140`.
- **Controls & Candidates (`batch-010`, `v0.1.1-pilot-noisefloor`):**
  - `neg_quiet_control` (`N = 34` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.05970`, `min BH q = 1.0000`); `1` star (`2904632162618374400`) flagged via `track_b_snr = 8.93σ` (`TA = 5.39σ`, `emp_p = 0.89552`, `Mir = 6.63σ` — vetoed by both empirical time-slide and dimming mirror).
  - `inst_scanangle` (`N = 14` ok): **0** passing Track A `≥5σ` + `emp_p < 0.01` (`min emp_p = 0.20896`); `4` flagged via Track B (`≤185.75σ`).
  - Positive controls: `1 pos_vim_VIMA4` (`TA = 665.01σ`, `TB = 1339.90σ`), `1 pos_vim_VIML` (`TA = 76.27σ`, `TB = 164.38σ`), `1 pos_vim_VIMO` (`TA = 95.45σ`, `TB = 68.74σ`) — all `3/3` flagged.
  - Track A `≥5σ` + BH FDR (`q < 0.01`): **0** batch or global candidates (`min batch BH q = 0.7794`, `min global BH q = 0.6190` at `n_slides = 200`). Batch `candidates.csv`: `30` (`27` non-control: `12 pilot_fgk_ms`, `10 pilot_binary_ridge`, `4 inst_scanangle`, `1 neg_quiet_control`, plus `3` VIM controls; `24/30` show `mirror_dim_astrom_snr ≥ 5`).
- **Final Cumulative Pilot Totals (`pilot-manifest.json`, `10/10` batches = `5,000` stars requested):**
  - **Stars:** `4,728 / 4,997` joined stars analyzed `ok` (`109.22 ms/star` CPU mean across `ok` stars; `103.34 ms/star` across `4,997` joined stars).
  - **Storage & Compute:** `2.4951 GB` raw across batches (`2.5043 GB` in Drive incl. `smoke-100`), `0.0` Colab compute units used.
  - **Cumulative Calibration:** quiet median `σ_AL(M1) = 0.0336 mas/FoV`, `σ_G = 2.338 mmag`, `ρ_wF = -0.0056`, intra-pair AL corr `-0.1346`; `67,464` row-4 AF8 transits; mean `29.57%` gate-switch; mean `6.32%` `g_class` switch.
  - **Cumulative Candidates (`pilot-5k/candidates/candidates.csv`):** **0** passing Track A `≥5σ` + global BH FDR `q < 0.01`; `274` total Track B `≥5σ` & `r_AL > 10 R_sun` rows (`246` non-control: `136 pilot_fgk_ms`, `91 pilot_binary_ridge`, `18 inst_scanangle`, `1 neg_quiet_control`, plus `28` positive controls; `160` symmetric `mirror >= 5`, `52` low-mirror `0 < mirror < 5`, `62` zero-mirror `mirror == 0`).

## 2026-12-09 01:12–01:25 UTC — Phase III Colab L4 Notebook (`d35d683`) & Track B Veto Fix (`v0.2.0-trackb-veto`)

- **Phase III Colab L4 GPU Deep Time-Slide Notebook (`d35d683`, synced to Drive `1qFduW_7FbrOKvFh1HDFEoVdFmPnvb4I0`):**
  - Upgraded `pipeline/gpu_batch_fit.py` and `pipeline/colab_phase2_pilot.ipynb` for exact frozen `v0.1.1-pilot-noisefloor` deep time-slides across all `4,728` `ok` stars already in Drive (`max_t = 256 > 247`, `max_pairs = 96 > 95`, valid-only epoch permutations, `0.000e+00` parity verified against `v0.1.1` on `batch-002`).
  - Default depth: `K = 50,000` uniform slides across all `4,728` stars + automatic Stage-2 fresh-seed `K = 500,000` tail refinement for any `TA >= 5σ` star with `p <= 0.002` (resolves single-star `BH q < 0.01`). Includes dedicated audit of the `58` brightening-only zero-mirror science rows and writes exclusively to `pilot-5k/phase3-gpu-slides/`.
- **Track B Veto Fix (`v0.2.0-trackb-veto` in `pipeline/models.py`, `pipeline/run_batch.py`, `pipeline/aggregate_pilot.py`, `pipeline/config.py`):**
  - Added exact Track B time-slide permutation null (`track_b_emp_p` + `track_b_bh_q`/`track_b_fdr_pass`) and Track B dimming-mirror veto (`mirror_track_b_snr < 5.0 & mirror_dim_astrom_snr < 5.0`) symmetrically with Track A, plus 1-ULP IEEE-754 guard & constant-gate pair filter in Track A's null loop.
  - **Non-destructive full-pilot validation (`pipeline/validate_trackb_veto.py`, `4,728` stars `ok`, `K = 200`, `220.2 s` on 2 cores; frozen Phase II files untouched; saved to `pilot-5k/validation/`):**
    - `neg_quiet_control` (`N = 267`): `1` → **`0`** passing (at `p < 0.05` + mirror, `p < 0.01` + mirror, and BH `q < 0.01` + mirror).
    - `inst_scanangle` (`N = 121`): `18` (`23` unvetoed `v0.1.1`) → **`0`** passing (at all three thresholds).
    - `pos_microlens` (`N = 1`): **`1 / 1` PASSES** (`TB = 16.18σ`, `emp_p < 0.01`, `mirror = 0.00σ`).
    - `pos_vim_*` (`N = 30`): **`18 / 30`** pass Track B time-slide coupling (`p < 0.05`; `16 / 30` at `p < 0.01`), while **`0 / 30`** enter the brightening-only scatterer channel after dimming-mirror veto (physically exact since VIMs are symmetric two-sided variables).
    - Total Track B flags (`pilot_fgk_ms` + `pilot_binary_ridge` + controls): **`274`** frozen (`310` unvetoed `v0.1.1`) → **`30`** (`p < 0.05` + mirror: `23` FGK MS, `6` binary ridge, `1` `pos_microlens`) → **`17`** (`p < 0.01` + mirror: `14` FGK MS, `2` binary ridge, `1` `pos_microlens`) → **`0`** (strict `5σ` + BH `q < 0.01` + mirror at `K = 200`).





