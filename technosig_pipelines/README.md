# Established Technosignature Pipelines (`technosig_pipelines`)

Three independent, literature-grounded technosignature search pipelines built to run on the exact Gaia DR4 + AllWISE data products produced by the Phase II/III fetch (`sample-*.csv`, `wise-crossmatch.csv`, `batches/batch-*/processed/transits_clean.parquet`) without modifying the existing scatterer pipeline (`pipeline/`).

## Pipelines
1. **[`transit_dimming/`](transit_dimming/README.md)** — Periodic BLS transit search (**Kovács et al. 2002**, A&A 391, 369) + aperiodic asymmetric dimming search (**Boyajian et al. 2016**, MNRAS 457, 3988).
2. **[`astrometric_orbit/`](astrometric_orbit/README.md)** — Gaia 1D AL 12-parameter Keplerian two-body orbit fitter via Thiele-Innes variable projection (**Halbwachs et al. 2023**, A&A 674, A9; **Holl et al. 2023**, A&A 674, A10).
3. **[`dyson_ir_excess/`](dyson_ir_excess/README.md)** — AllWISE mid-infrared waste-heat excess & Dyson blackbody search (**Wright et al. 2014**, ApJ 792, 26; **Griffith et al. 2015**, ApJS 217, 25; **Suazo et al. 2024**, MNRAS 531, 695).

## Standardized Output Format
Every pipeline outputs a candidate CSV with the common prefix:
`source_id, batch_id, role, method, significance, p_value, bh_q, fdr_pass`
followed by method-specific physical/diagnostic columns, enabling direct cross-method hit-rate and false-positive comparison on any 50,000-star chunk.

## Usage
```bash
python -m technosig_pipelines.run_all \
  --data-root /home/antigravity/pilot-5k-work \
  --out-dir pilot-5k/technosig-benchmark
```
