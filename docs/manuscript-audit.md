# Manuscript vs. Instructions Audit & Live Gaia DR4 Schema Verification

**Audit Timestamp:** 2026-12-08T13:45Z (2026-12-09 00:15 ACDT)  
**Source of Truth:** `manuscript.pdf` (Siam Siraji, 8 Dec 2026, 16 pp., read in full from Google Drive ID `1VYcLlmAnqPuBu8FVtO4_s7fdjlr6NMV2`)  
**Reviewed Brief:** `antigravity-instructions-original.md` (8 Dec 2026, 159 lines)

## 1. Conflicts Flagged (Manuscript Wins)

1. **C1 — Phase II Pilot Size (50,000 vs. 1,000–5,000 stars):**
   - `manuscript.pdf` (Abstract, Sec. 10, Table 5 Phase II, Appendix B): **1,000–5,000 stratified FGK stars** (`G = 9–15`, `D < 200 pc`), calibrating empirical noise/covariance before Phase III synthetic injection–recovery and Phase IV preregistration freeze. Full ~250,000-star unblinding is Phase V (Sec. 8.2).
   - Original brief: **50,000 stars** (100 batches of 500 = 20% of the entire Phase V science sample).
   - **Resolution status:** Flagged for Siam's decision. Smoke test (100 stars) and scale test (1,000 stars, up to 5,000 stars) satisfy both documents; pause before exceeding 5,000 stars unless explicitly approved.
2. **C2 — RUWE Cut vs. Non-Single Star Retention:**
   - `manuscript.pdf` (Sec. 3.2, Table 1, Appendix B): explicitly warns **not** to exclude catalogued non-single stars / VIMs up front and explicitly retains the `+0.75 mag` binary CMD ridge separately. Requires `parallax_over_error > 10` (`varpi / sigma_varpi > 10`), no hard `ruwe` exclusion.
   - Original brief (Sec. 4): called for quality cuts on RUWE.
   - **Refinement:** Drop hard `ruwe` cut from sample selection; store `ruwe` as a diagnostic column and use low `ruwe` only to select negative quiet controls.
3. **C3 — Mandatory Control Families & Empirical Null Calibration:**
   - `manuscript.pdf` (Sec. 8.1, Table 5): requires 3 dedicated control families (quiet single negative controls; `nss_vim_fl`/VIMO/flaring/microlensing positive controls; `spurious_signal` Holl et al. scan-angle instrumental controls), plus **time-slide epoch permutations**, **dimming-side mirror test (`Delta F_G < 0`)**, and empirical-null BH FDR (`q < 0.01`) / FWER (`p < 0.01`).
   - Original brief omitted all three control families, time-slide surrogates, and dimming-side mirror tests.
   - **Refinement:** Added to Phase II sample selection and per-batch diagnostics.
4. **C4 — Complete Staged Model Hierarchy & Joint Covariance:**
   - `manuscript.pdf` (Sec. 4.1–4.2, 6.1, 7.1): specifies 6 models (`M0`, `M1` with `3psi,5psi` AL + `2psi,4psi` G harmonics flagging `P ~ 1 yr` aliases, `M1,var` with free `f_i >= 0` and `d_i = 0`, `M2,fixed` with PM drift, `M2,lens` Paczynski microlensing, `M3` staged strictly by visit count: 3a = 2 params, 3b = circular/linear `r(t)` with merged `rho_G A_eff`, 3c = full 11 params prohibited on `< 8` visits) and joint `(w_i, F_G,i, C_i)` profile GLS (eq. 26) to avoid errors-in-variables attenuation bias.
   - **Refinement:** Encoded all 6 models and joint GLS into Section 6.
5. **C5 — Mandatory DR4 Hygiene & Calibration Deliverables:**
   - `manuscript.pdf` (Table 1, Sec. 3.2, Table 5, Appendix B): 10-element `epoch_astrometry` unpacking (drop index 0 SM; allow 8 valid AF CCDs on row 4), trim noisy first ~127 d (pre–late Nov 2014), strict `(source_id, transit_id)` join, 9-AF coherence (`epoch_photometry_ccd`), constant TDI gate AND `G = 13` window-class tag, other-FoV conflict check, `sigma_AL(G, C, gate)`, intra-pair (`Delta t = 106.5 min`) correlation, and calibrated LSF attenuation curve `gamma(Delta theta_AL)`.
   - **Refinement:** All added explicitly to Section 6.
6. **C6 — Multiwavelength Cross-Matches & Supplementary NSS Tables:**
   - `manuscript.pdf` (Appendix B, Sec. 5.3–5.4): AllWISE W1–W4, NEOWISE W1/W2, supplementary bright-star NSS tables (`*_supp`), CMD `|Delta M_G|`, and RVS twin-binary checks.
   - **Refinement:** Added explicitly to Section 4.
7. **C7 — Drive Folder Naming & Stratification:**
   - Existing Drive folder is `Gaia DR4 Scatterer Search` (`1U7tCG70cnBEoGq8UeW4fIMWKxNofylPi`); brief wrote `Gaia-DR4-Scatterer-Search/`. Stratification aligned to `G x (BP-RP) x |b| x D` with sky-region tile IDs (Sec. 8.2).

## 2. Live Gaia DR4 TAP / DataLink Verification (8 Dec 2026)

Verified directly against `https://gea.esac.esa.int/tap-server/tap` and ESA Gaia DR4 documentation (published 2 Dec 2026):

- `gaiadr4.gaia_source`: 2,000,033,276 rows, 123 columns. Does **not** contain `non_single_star` (located in `gaiadr4.all_source_flags`).
- `gaiadr4.nss_vim_fl`: 3,775 rows (`VIMF`: 2,841; `VIML`: 934). Column name is **`solution_type`** (changed from DR3 `nss_solution_type`).
- `gaiadr4.nss_acceleration_astro` (3,365,947) + `gaiadr4.nss_acceleration_astro_supp` (6,888: `JerkColour` 6,882, `VIMA4` 3, `VIMA2` 3).
- `gaiadr4.nss_two_body_orbit` (5,901,111) + `gaiadr4.nss_two_body_orbit_supp` (37,603).
- `gaiadr4.spurious_signal` (1,984,198,752 rows): contains `astro_scanangle_ampl3`, `astro_scanangle_ampl5`, `astro_scanangle_sig35`, `phot_g_scanangle_ampl2`, `phot_g_scanangle_ampl4`, `phot_g_scanangle_sig24`.
- `gaiadr4.vari_flaring_star` (89,355), `gaiadr4.vari_microlensing` (1,360), `gaiadr4.vari_compact_companion` (6,224).
- **AllWISE/NEOWISE:** No `gaiadr4.allwise_best_neighbour` table on ESA TAP yet; use `gaiadr4.dr3_neighbourhood` -> `gaiadr3.allwise_best_neighbour` (plus `external.catwise2020` and/or IRSA TAP for NEOWISE W1/W2).
- **ESA Official DR4 Known Issues (2 Dec 2026):**
  - ~3M NSS binaries (`JerkColour`, `OrbitalPoorlyConstrained`, `AstroSpectroSB2`) have NULL parallax & proper motion in `gaia_source` -> must left-join `gaiadr4.all_source_astrometry`!
  - Duplicate sources exist in `gaia_source` -> deduplicate on `source_id`.
  - Epoch photometry errors need ESA auxiliary renormalization coefficients.
  - `all_source_flags.has_epoch_rv` erroneously `True` for faint stars (`G_RVS >= 14`) -> check `external_apparent_grvs < 14`.
  - Supplementary bright-star NSS tables are not included in `all_source_flags.non_single_star` -> join explicitly.
- **ESA Official DR4 DataLink Quotas & Syntax:**
  - Anonymous cap: **50 `source_id`s per DataLink call** (registered account: 5,000/call).
  - Serialisation: use `data_structure='DATAMODEL_GAIA'`, `format='fits'` (1 combined `.fits.gz` per product per call).
  - Exact retrieval types: `EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`, `EPOCH_PHOTOMETRY_CCD`; deferred vetting types: `EPOCH_IMAGE`, `RESIDUAL_IMAGE`, `EPOCH_SPECTRUM_XP`, `EPOCH_SPECTRUM_RVS` (not `RVS_EPOCH_SPECTRUM`).
  - Planned ESA Cosmos/CAS Auth maintenance: **Wed 9 Dec 2026 08:00–18:00 CET (17:30–03:30 ACDT)**.
