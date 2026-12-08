# Gaia DR4 Scatterer Search: Phase II Pilot Instructions (Refined v2)

**Date:** 8 Dec 2026 (UTC) / 9 Dec 2026 (ACDT)  
**Reconciled against:** `manuscript.pdf` (8 Dec 2026, Source of Truth) and live ESA Gaia DR4 `TAP_SCHEMA` / DataLink documentation (verified 8 Dec 2026).  
**See also:** [manuscript-audit.md](manuscript-audit.md) for the complete item-by-item changelog and conflict log.

---

## 0. Precedence & Blinding

- `manuscript.pdf` is the source of truth. Any conflict between operational instructions and the manuscript must be flagged explicitly and never silently resolved.
- **CONFLICT C1 RESOLVED (9 Dec 2026 ACDT):** Pilot scope updated by Siam to **5,000 stratified FGK stars** (`pilot-5k/`, 10 batches of 500 stars, ~0.5–1.5 GB compressed FITS), matching `manuscript.pdf` Phase II (1,000–5,000 stars). Do **not** go past 5,000 stars tonight; 50,000-star scaling remains a later step after Phase III/IV.
- The pilot calibrates the empirical noise model, covariance matrix $\mathbf{C}$, LSF attenuation $\gamma(\Delta\theta_{\mathrm{AL}})$, gate-switch and row-4 rates, and DataLink/compute throughput. Do not tune detection thresholds on science stars to manufacture candidates.

---

## 1. Goal & Scope

- Target regime: unsaturated FGK main-sequence dwarfs, $G \in [9, 15]$, $\varpi > 5.0\;\text{mas}$ ($D < 200\;\text{pc}$), $\varpi/\sigma_\varpi > 10$.
- Explicitly **retain** the $+0.75\;\text{mag}$ binary CMD ridge (tagged separately to test twin-binary flagging) and **do NOT apply a hard RUWE exclusion** (record `ruwe` as a diagnostic column only; strong movers/reflectors may have elevated RUWE or reside in NSS tables).
- Include the **three dedicated control families** mandated by Section 8.1 and Table 5 of `manuscript.pdf`:
  1. **Negative controls:** photometrically quiet single stars (low `ruwe`, `non_single_star = 0`, low `spurious_signal`).
  2. **Astrophysical positive controls:** known DR4 `gaiadr4.nss_vim_fl` (`VIMF`/`VIML`), `nss_two_body_orbit` + `nss_two_body_orbit_supp` (`VIMO`/orbital), `nss_acceleration_astro` + `nss_acceleration_astro_supp` (`VIMA`), `vari_flaring_star`, and `vari_microlensing`.
  3. **Instrumental controls:** high scan-angle harmonic sources from `gaiadr4.spurious_signal` (`astro_scanangle_sig35`, `phot_g_scanangle_sig24`).

---

## 2. Architecture & Handover

- **Storage:** Google Drive (5 TB quota), inside `Gaia DR4 Scatterer Search/pilot-5k/` (parent folder ID `1U7tCG70cnBEoGq8UeW4fIMWKxNofylPi`). Bulk raw FITS, unpacked tables, and per-batch diagnostics stay in Drive only.
- **Code & Metadata:** GitHub repo `SSJ2024/gaia-dr4-scatterer-search` (private until Phase IV preregistration). After every milestone/batch, commit and push changed code, docs, calibration summaries, candidate scores (blinded), and batch manifests.
- **Compute:** Cloud VM runs TAP selection, DataLink FITS retrieval directly to Drive (anonymous 50 stars/call), unpacking/hygiene, and smoke/scale/pilot calibration; GPU-batched JAX Colab L4 notebook (`pipeline/colab_phase2_pilot.ipynb`) is pushed to GitHub and Drive for one-click L4 GPU runs by Dally/Siam. Nothing runs on Siam's PC.
- **Handover Protocol:** Maintain `docs/handover-state.json` and `docs/run-log.md` after every milestone so Antigravity and Dally/Colab can resume cleanly without data loss.

---

## 3. Folder Layout

**GitHub (`SSJ2024/gaia-dr4-scatterer-search`):**
```text
pipeline/          # Versioned .py modules and Colab L4 .ipynb notebook
docs/              # Instructions, manuscript-audit.md, run-log.md, handover-state.json
pilot-5k/
  calibration/     # noise-model.json, diagnostics-summary.md
  candidates/      # candidates.csv (scores only; blinded until Phase VI)
  manifests/       # Mirror of batch-NNN-manifest.json + sample-manifest.json + pilot-manifest.json
```

**Google Drive (`Gaia DR4 Scatterer Search/pilot-5k/`):**
```text
00-sample/
  sample-selection.adql
  sample-5k.csv              # source_id, G, bp_rp, parallax, D_pc, l, b, ruwe, stratum, role, cmd_band
  vim-shortlist.csv          # Server-side DR4 NSS VIM + supplementary shortlist
  controls.csv               # Dedicated negative, positive, and instrumental control IDs
  wise-crossmatch.csv        # AllWISE W1-W4
  sample-manifest.json
batches/
  smoke-100/                 # 100-star end-to-end smoke test
  batch-001/ .. batch-010/   # 10 x 500 stars = 5,000 stars total
    raw/                     # FITS (.fits.zip) only, DATAMODEL_GAIA
    processed/               # Unpacked hygiene-filtered transit tables (.parquet)
    analysis/                # Per-star model fit outputs (M0..M3a/3b) + candidates.csv
    diagnostics/             # Per-batch empirical noise-model.json + diagnostics-summary.md
    logs/                    # Execution logs
    manifest.json            # Authoritative batch manifest (status, timings, sizes, sha256)
```

Rules:
- Never overwrite a finished batch; create a new versioned record in `manifest.json` if re-run.
- A batch is `done` only when `manifest.json` records `status = "done"` with SHA-256 checksums for all raw FITS files.

---

## 4. Sample Selection (Server-Side TAP / ADQL First)

Verified live DR4 schema & ESA Known Issues (8 Dec 2026) encoded into queries:
- Deduplicate `gaiadr4.gaia_source` on `source_id` (ESA Known Issue: duplicate rows exist in `gaia_source`).
- **Missing NSS parallax fix (ESA Known Issue):** ~3M NSS binaries (`JerkColour`, `OrbitalPoorlyConstrained`, `AstroSpectroSB2`) have `parallax IS NULL` in `gaiadr4.gaia_source`. Use `COALESCE(g.parallax, asa.parallax)` via `LEFT JOIN gaiadr4.all_source_astrometry AS asa USING (source_id)` when querying nearby stars and NSS controls.
- Join `gaiadr4.all_source_flags` (`non_single_star`, `has_epoch_astrometry`, `has_epoch_photometry`) and `gaiadr4.spurious_signal` (`astro_scanangle_sig35`, `phot_g_scanangle_sig24`).
- Stratify by `G` magnitude, colour (`bp_rp`), Galactic latitude `|b|` (plus sky-region tile ID for spatial leak prevention per Sec. 8.2), and distance `D = 1000/parallax`.
- Run server-side **VIM shortlist** against `gaiadr4.nss_vim_fl` (column **`solution_type`** ∈ `{'VIMF', 'VIML'}`), `gaiadr4.nss_acceleration_astro` + `gaiadr4.nss_acceleration_astro_supp` (`VIMA*`), and `gaiadr4.nss_two_body_orbit` + `gaiadr4.nss_two_body_orbit_supp` (`VIMO*` / orbital controls).
- Cross-match AllWISE (W1–W4) via `gaiadr4.dr3_neighbourhood` → `gaiadr3.allwise_best_neighbour` / `gaiadr1.allwise_original_valid` (or IRSA TAP for AllWISE + NEOWISE W1/W2) and record `rv_assumed_sb2`, `radial_velocity`, `external_apparent_grvs` (< 14 for valid epoch RV per ESA Known Issue).

---

## 5. DataLink Epoch Retrieval (FITS Only, Verified DR4 API)

- **Products:** `EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`, `EPOCH_PHOTOMETRY_CCD`.
- **Deferred until Phase VI candidate vetting:** `EPOCH_IMAGE`, `RESIDUAL_IMAGE` (new DR4 2D PSF-subtracted image for $G < 13$), `EPOCH_SPECTRUM_XP`, `EPOCH_SPECTRUM_RVS` (note exact DR4 name, not `RVS_EPOCH_SPECTRUM`).
- **Format & Structure:**
  - **ESAC primary (`smoke-100`, `batch-001`, and `batch-002` first 32 cached chunks):** `format='fits'`, `data_structure='DATAMODEL_GAIA'` (`.fits.zip`, never CSV or VOTable).
  - **Approved Mirror Exception (`batch-002` remainder through `batch-010`, approved 9 Dec 2026 ACDT):** Because ESAC DataLink suffered sustained outages (`ReadTimeout` / `RemoteDisconnected`) and enters planned maintenance Wed 9 Dec 17:30–03:30 ACDT, Siam approved switching `batch-002`–`batch-010` to the **Gaia@AIP mirror (`https://gaia.aip.de`)** using native lossless **Apache Parquet** (`response_format=parquet`, with VO metadata) stored as-downloaded in Drive with SHA-256 checksums (`--workers 4`, `120 s` timeouts, strict two-strike stop rule). Bit-exact parity (`0.000e+00` max difference across all 58 unpacked columns and `analyze_single_star` outputs) was verified across 5 `batch-002` stars (`c001`, 304 astrometry / 273 photometry / 273 CCD-photometry transits) against ESAC `.fits.zip`. Flatiron Institute is designated as fallback mirror only if AIP fails (requires explicit approval before switching).
- **Quota & Chunking:** ESAC anonymous DataLink is capped at 50 `source_id`s/call (`chunk_size=5` due to 300 s proxy timeout); Gaia@AIP Data Delivery allows up to 1,000 `source_id`s/job (`chunk_size=25`, `max_workers=4` to stay safely under AIP's 10-active-job anonymous cap). Every chunk is verified for archive/Parquet integrity + SHA-256 checksum and logged in `manifest.json`.
- **Test on 1 star first**, then 100-star smoke test to measure real GB/star and GB/hr before scaling.

---

## 6. Per-Batch Pipeline (Manuscript Sections 3.2, 4, 6, 7, 8)

1. **Unpack & Mandatory DR4 Hygiene:**
   - Unpack 10-element per-transit arrays in `EPOCH_ASTROMETRY`; **drop index 0 (SkyMapper)**; keep `AF1–AF9`; **allow 8 valid AF CCDs on CCD row 4** (row 4 lacks AF9).
   - Filter `ccd_proc_flags` per ESA DR4 guidelines (e.g., `0` and `8192` for unsaturated regime; log empirical flag distribution on pilot).
   - **Early-mission trim:** flag and exclude transits before late Nov 2014 (~127 d; record pre-trim vs. post-trim RMS in diagnostics).
   - Join `EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`, and `EPOCH_PHOTOMETRY_CCD` strictly on `(source_id, transit_id)`.
   - Apply **9-AF intra-transit coherence** (`EPOCH_PHOTOMETRY_CCD`) to reject single-CCD cosmic rays, hot columns, and transient glitches.
   - Record **TDI gate**, **window class** ($G < 13$ 2D vs. $G \ge 13$ 1D), and **other-FoV / crowding conflict flags**; enforce constant gate + window class between event and baseline epochs (or fit gate-specific offsets).
   - Apply ESA DR4 epoch-photometry error renormalization (and verify empirically against quiet controls).
2. **Calibration Diagnostics:**
   - Measure empirical $\sigma_{\mathrm{AL}}(G, C, \text{gate})$, $\sigma_G(G)$, flux–centroid cross-correlation $\rho_{wF}(G, C, \text{gate})$, **intra-pair ($\Delta t = 106.5\;\text{min}$) correlation**, row-4 AF8 fraction, TDI gate-switch rate, and other-FoV flag rate.
   - Calibrate LSF core-weighting attenuation curve $\gamma(\Delta\theta_{\mathrm{AL}})$ (Table 5 Phase II deliverable).
3. **Detection Tracks & Joint Covariance Modeling:**
   - **Track A:** $\ge 1$ illuminated 106.5-min two-FoV pair ($N_{\mathrm{FoV}} \ge 2$, matching TDI gate/window class, $\Delta F_G > 0$, coherent AF CCDs, simultaneous AL shift).
   - **Track B:** $\ge 3$ independent revisit clusters ($N_{\mathrm{FoV}} \ge 6$) across diverse scan angles $\psi_i$ (enabling 2D $\mathbf{r}(t)$ and conjunction polarity-reversal test).
   - Model $\mathbf{y}_i = (w_i, F_{G,i}, C_i)^T$ jointly with empirical covariance $\mathbf{\Sigma}_i$ and profile-GLS nuisance projection (eq. 26). **Never** regress $w_i$ on noisy $(1 - F_0/F_{G,i})$ directly.
4. **Staged Non-Nested Model Hierarchy (Section 7.1):**
   - `M0`: 5-parameter quiet single star + constant $F_{G,0}$.
   - `M1`: `M0` + opposite-parity scan-angle harmonics ($3\psi, 5\psi$ AL; $2\psi, 4\psi$ G; flag $P \approx 1\;\text{yr}$ aliases).
   - `M1,var`: `M1` + unconstrained $f_i \ge 0$ with strictly zero astrometric shift ($\mathbf{d}_i = \mathbf{0}$).
   - `M2,fixed`: `M1` + stationary VIM $\mathbf{r} = \text{const}$ (+ proper-motion drift for background blends).
   - `M2,lens`: `M1` + Paczyński astrometric microlensing ($A(u), \delta_c$).
   - `M3`: Staged strictly by illuminated visit count — **Stage 3a** (Track A, 1 pair: 2 params $r_{\mathrm{AL}}, f_{\mathrm{ev}}$); **Stage 3b** (Track B, 3–5 visits: circular/linear $\mathbf{r}(t)$ with merged $\rho_G A_{\mathrm{eff}}$); **Stage 3c** ($\ge 8$ visits only: full 11-param reflector).
5. **Empirical Null Calibration (Section 8.1):**
   - Run **time-slide / epoch-permutation surrogates** (permuting $\Delta F_{G,i}$ against $\Delta w_i$) and **dimming-side mirror test** ($\Delta F_G < 0$) on every batch.
   - Control candidate lists with empirical-null Benjamini–Hochberg FDR ($q < 0.01$) and FWER ($p_{\mathrm{FWER}} < 0.01$); do not use uncalibrated Wilks $\chi^2$ ratios across non-nested models.
6. **GPU Batching Requirement:**
   - All large-scale model fitting in Colab must be vectorized/batched on GPU (JAX or CuPy); verify actual GPU utilization on the smoke test.
7. **Checkpoint & Push:**
   - Write `analysis/`, `diagnostics/`, `logs/`, update Drive `manifest.json`, mirror small manifests/calibration/scores to GitHub, update `docs/handover-state.json`, commit, and push.

---

## 7. Order of Work & Milestone Reporting

1. Review & refine instructions against `manuscript.pdf` and live DR4 schema. (**Done**)
2. Create `SSJ2024/gaia-dr4-scatterer-search`, push refined instructions + skeleton. (**Done**)
3. Server-side TAP sample selection + VIM shortlist + 3 control families + AllWISE cross-match + 1-star DataLink FITS verification.
4. **100-star smoke test** end-to-end: report exact MB/star, download rate, unpacking/fitting runtime, GPU check, empirical $\sigma_{\mathrm{AL}}, \sigma_G, \rho_{wF}$, gate-switch rate, and control recovery.
5. **1,000-star scale test**: re-estimate full runtime/storage and calibrate $\gamma(\Delta\theta_{\mathrm{AL}})$ + empirical null tails.
6. **Phase II pilot completion (5,000 stars, 10 batches of 500):** Report at smoke (100), scale (1,000 = batches 001–002), and batches 003–010: batches done, GB in Drive, compute units used, candidates flagged (blinded scores), per-star time, repo commit, blockers. Do not exceed 5,000 stars until Phase III/IV freeze.

---

## 8. Hard Rules

- **Free tiers only** — never spend money or start any paid service.
- **Nothing runs on Siam's PC.**
- **No credentials, API keys, or passwords** in any file, notebook, or log.
- **Bulk data stays in Google Drive** — never commit FITS/raw data to GitHub.
- **FITS only** for ESAC epoch downloads (`DATAMODEL_GAIA`); **waived by Siam (9 Dec 2026 ACDT) for `batch-002`–`batch-010` on Gaia@AIP mirror** (native lossless Apache Parquet with VO metadata, verified bit-identical to ESAC FITS, stored as-downloaded in Drive with SHA-256 checksums).
- **Two-strike stop rule:** if any step fails twice the same way, stop that step, record diagnostics, and flag for morning review.
- **Manuscript precedence:** any manuscript vs. instruction conflict is flagged, never silently overridden.
