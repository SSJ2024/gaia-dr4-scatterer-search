# Gaia DR4 Scatterer Search — Phase II Pilot

Population-scale search for positive-only ($\Delta F_G > 0$), off-axis circumstellar optical scatterers around unsaturated FGK main-sequence stars ($G \in [9, 15]$, $D < 200\;\text{pc}$) using **Gaia Data Release 4** (released 2 December 2026) epoch astrometry, epoch photometry, CCD-level photometry, and AllWISE/NEOWISE mid-infrared bounds.

**Source of Truth:** `manuscript.pdf` — *Spatial–Energetic Constraints on Anomalous Circumstellar Optical Scatterers Using Gaia DR4 Epoch Astrometry and Multiwavelength Observations: Theoretical Framework, Feasibility Analysis, and Preregistered Search Design* (Siam Siraji, Adelaide University, 8 Dec 2026).

## Repository Layout

```text
gaia-dr4-scatterer-search/
├── pipeline/          # Modular Python pipeline & Colab GPU notebooks (.py, .ipynb)
├── docs/              # Refined instructions, manuscript audit, DR4 schema notes, run log, handover state
└── pilot-50k/         # Pilot calibration outputs, blinded candidate scores, and mirrored batch manifests
    ├── calibration/   # noise-model.json, diagnostics-summary.md
    ├── candidates/    # candidates.csv (scores only; blinded until Phase VI)
    └── manifests/     # Per-batch manifest.json mirrors (authoritative bulk data stays in Google Drive)
```

## Hard Rules

1. **Free tiers only** — zero paid cloud services or paid APIs.
2. **No credentials** in any file, notebook, or log.
3. **FITS only** (`DATAMODEL_GAIA`, compressed `.fits.gz`) for Gaia DR4 epoch downloads; bulk data stays in Google Drive and is never committed to GitHub.
4. **Blinding & Preregistration** — Phase II calibrates empirical noise, covariance, LSF attenuation, and throughput. No threshold tuning on science stars; no public claims until Phase VI validation.
5. **Clean Handover** — `docs/handover-state.json` and `docs/run-log.md` always reflect the latest pushed commit, completed batches, and next action.
