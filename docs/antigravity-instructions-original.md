# Gaia DR4 Scatterer Search: Phase II Pilot Instructions for Antigravity

Date: 8 Dec 2026. Pilot: 50,000 stars. Written by Dally for Agy to review, refine, then execute.

## 0. Read this first

- The manuscript is the source of truth. Read it fully before doing anything. It is `manuscript.pdf`, Siam will provide it.
- If anything in these instructions conflicts with the manuscript, the manuscript wins. Flag the conflict and do not silently pick a side.
- Your first job is to review these instructions, refine them where needed, and report what you changed before running anything.

## 1. Goal

- Run the Phase II pilot on 50,000 FGK stars, G 9 to 15, distance under 200 pc.
- Purpose: calibrate the pipeline. Measure the real noise, the flux-centroid correlation, the gate-switch rate, the download speed, and the per-star compute time.
- The pilot is not there to set limits and not there to claim a detection.
- Success is a frozen pipeline plus measured calibration numbers, ready for the full search.

## 2. Architecture

- Antigravity (you) drives everything.
- All compute runs in Google Colab through the Colab MCP. L4 GPU, high RAM.
- All storage is Google Drive, 5 TB. Nothing is stored on any local machine. Nothing runs on Siam's PC.
- All code and details live in a new GitHub repo, `SSJ2024/gaia-dr4-scatterer-search` (suggested name, confirm or rename on creation). Colab clones or pulls it at the start of every session.
- Updates are pushed to the repo automatically: after every batch, commit and push the changed code, docs, manifests, and small result files. Bulk data never goes to GitHub, it stays in Drive.

## 3. Folder layout

Create this as a new folder in Drive and a new repo on GitHub. Never mix pilot data with anything else.

GitHub repo (code and details):

```
gaia-dr4-scatterer-search/
  pipeline/
    (notebooks and .py modules, versioned)
  docs/
    (these instructions, run log)
  pilot-50k/
    calibration/
      noise-model.json
      diagnostics-summary.md
    candidates/
      candidates.csv
    manifests/
      (one manifest.json per batch, mirrored from Drive)
```

Drive (bulk data):

```
Gaia-DR4-Scatterer-Search/
  pilot-50k/
    00-sample/
      sample-selection.adql
      sample-50k.csv
      sample-manifest.json
    batches/
      batch-001/
        raw/
        processed/
        analysis/
        diagnostics/
        logs/
        manifest.json
      batch-002/
        ...
      batch-100/
```

Rules:

- One subfolder per batch, with the same six entries every time: `raw/`, `processed/`, `analysis/`, `diagnostics/`, `logs/`, `manifest.json`.
- Never overwrite a finished batch. If a batch must be redone, write a new version and note it in the manifest.
- Every batch analysis lives in its own batch subfolder. Nothing goes in the root except the structures above.
- Batch manifests live in both places. The Drive copy is authoritative during a run, the repo copy is the record.

## 4. Sample selection (TAP first, no downloads yet)

- Query `gaia_source` through TAP with ADQL: FGK dwarfs, G 9 to 15, parallax over 5 mas (distance under 200 pc), with quality cuts on parallax signal to noise and RUWE.
- Stratify by G magnitude, colour (BP minus RP), distance, and sky position. Pick at random inside each stratum. Total 50,000 stars.
- Save the ADQL query, the resulting `sample-50k.csv` (source_id, G, colour, distance, stratum), and a manifest. Check the counts per stratum before downloading anything.
- Also run the VIM-table shortlist query against the NSS VIM tables for the population-level first pass. That runs server-side. No epoch download is needed for it.
- Verify every table and column name against the DR4 data model before running the query.

## 5. Download (DataLink, FITS, batches of 500)

- Products: epoch astrometry plus epoch photometry (FoV transit level and CCD level).
- Format: FITS only. Never CSV or VOTable. Text formats inflate the size several times over.
- Batches of 500 source_ids. 100 batches cover 50,000 stars.
- Do NOT bulk download XP epoch spectra, RVS epoch spectra, or epoch images. Those are for candidates only, later.
- Expected size: roughly 10 to 20 GB for 50,000 stars in FITS. This is an estimate. Measure the real size on the smoke test and re-estimate before batch 1.
- Verify the exact DataLink product names against the DR4 data model and the astroquery docs first. Test on one star before any batch.
- Each batch downloads into `batches/batch-NNN/raw/`, then gets a size and checksum check, then `manifest.json` is updated.

## 6. Per-batch pipeline

For each batch, in order:

1. Unpack the epoch arrays. Hygiene: flags, gate switches, outliers.
2. Calibration diagnostics: per-transit noise, flux-centroid correlation, gate-switch rate.
3. Track A detection on the two-FoV pairs, and Track B where a star has enough visits.
4. Staged model fits M0 to M3, profile likelihood, per the manuscript.
5. Flag candidates by the manuscript's thresholds. Do not hand-vet beyond the pipeline at this stage.
6. Write results to `analysis/`, diagnostics to `diagnostics/`, logs to `logs/`. Update `manifest.json` with status, timing, counts, and checksums.
7. Copy the batch state up to the pilot-level manifest, then commit and push to GitHub: the batch manifest, any changed code, and small result files. Bulk data stays in Drive only.

GPU rule: the fitting code must be batched for the GPU (JAX or CuPy). Plain NumPy runs on the CPU and leaves the GPU idle. Check that the GPU is actually used on the smoke test.

## 7. Checkpoint and resume (Colab sessions die)

- A batch is done only when its `manifest.json` says done, with checksums.
- On a new session, read the pilot manifest first, find the first incomplete batch, and resume there. Never re-download a finished batch.
- Save progress to Drive after every batch, and after every 100 stars inside a batch if a batch takes longer than an hour.
- If a session dies mid-batch, discard the partial analysis and re-run that batch from its `raw/` files, which are already in Drive.

## 8. Compute budget

- About 600 Colab compute units are available. An L4 burns about 2 units per hour, so roughly 250 to 300 L4 hours.
- Fitting 50,000 stars should need only a few GPU hours. Downloading is the slow part, not fitting.
- Size batches to finish inside one Colab session. If a batch times out twice, split it.

## 9. Calibration outputs (the pilot must produce these)

- Measured sigma_AL(G) and sigma_G(G) curves.
- Flux-centroid correlation per magnitude bin.
- Gate-switch rate and its effect on the sample.
- DataLink throughput: GB per hour, minutes per 500-star batch.
- Measured per-star fitting time, CPU and GPU, so the full search can be costed by multiplication.
- Candidate count per batch, and the false-positive rate from injection-recovery on a subset.

## 10. Blinding and preregistration

- The pilot calibrates. Do not tune thresholds on the pilot to manufacture candidates.
- Freeze the pipeline (code version plus thresholds) before the full search. Record the frozen version in the manifest.
- Pilot candidates stay in `candidates/` with scores only. No public claim and no paper text until validation (Phase VI) is done.

## 11. Order of work

1. Review and refine these instructions. Report what you changed.
2. Create the GitHub repo under SSJ2024 (suggested name `gaia-dr4-scatterer-search`). Push these instructions and the empty folder skeleton.
3. Smoke test: 100 stars, end to end (select, download, unpack, fit, checkpoint, push). Report the real sizes and timings.
4. Scale test: 1,000 stars. Re-estimate the full pilot time and size.
5. Full pilot: 100 batches of 500. Report after every 10 batches: batches done, GB used, units used, candidates so far, any failures, repo status.
6. Calibration summary plus frozen pipeline, pushed to the repo.

## 12. Hard rules

- Never spend money. Free tiers only. No paid cloud, no paid API, no purchase.
- Nothing runs on Siam's PC. Everything is Colab plus Drive.
- No credentials, API keys, or passwords in any file, notebook, or log.
- Bulk data never goes to GitHub. GitHub holds code, docs, manifests, and small result files only.
- FITS only for epoch downloads.
- If a step fails twice the same way, stop and report instead of retrying in a loop.
- If the manuscript and these instructions disagree, follow the manuscript and flag it.

## 13. Report format (after each milestone)

- Batches done out of 100, GB in Drive, compute units used, candidates flagged, per-star time measured, repo status (last push), blockers.
