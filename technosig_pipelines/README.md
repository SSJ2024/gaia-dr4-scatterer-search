# Established Technosignature Pipelines (`technosig_pipelines`)

Three independent, literature-grounded technosignature search pipelines built to run on the exact Gaia DR4 + AllWISE data products produced by the Phase II/III fetch (`sample-*.csv`, `wise-crossmatch.csv`, `batches/batch-*/processed/transits_clean.parquet`) without modifying the existing scatterer pipeline (`pipeline/`).

## Pipelines
1. **[`transit_dimming/`](transit_dimming/README.md)** — Periodic BLS transit search (**Kovács et al. 2002**, A&A 391, 369) + aperiodic asymmetric dimming search (**Boyajian et al. 2016**, MNRAS 457, 3988), with $2\psi/4\psi$ scan-angle pre-whitening, harmonic-period veto, and time-slide veto.
2. **[`astrometric_orbit/`](astrometric_orbit/README.md)** — Gaia 1D AL 12-parameter Keplerian two-body orbit fitter via Thiele–Innes variable projection (**Halbwachs et al. 2023**, A&A 674, A9; **Holl et al. 2023**, A&A 674, A10), with $2\psi\text{–}6\psi$ pre-whitening, boundary-eccentricity veto ($e < 0.85$), partial-arc `astro_scanangle_sig35` veto, and time-slide veto.
3. **[`dyson_ir_excess/`](dyson_ir_excess/README.md)** — AllWISE mid-infrared waste-heat excess & Dyson blackbody search (**Wright et al. 2014**, ApJ 792, 26; **Griffith et al. 2015**, ApJS 217, 25; **Suazo et al. 2024**, MNRAS 531, 695).
4. **[`cross_match.py`](cross_match.py)** — Cross-method candidate matching across all four methods (`scatterer`, `transit_dimming`, `astrometric_orbit`, `dyson_ir_excess`), emitting `cross_method_candidates.csv` (marking `is_multi_method` for stars flagged by $\ge 2$ methods) and `cross_method_summary.json` (per-method counts and pairwise overlap matrix).
5. **[`vetting.py`](vetting.py)** — Literature & astronomical database vetting on the candidate shortlist (`--vetting`). Propagates Gaia J2016.0 coordinates to J2000.0 using proper motions and cross-matches (3.0 arcsec radius, disk-cached, graceful timeouts/skips) against Gaia DR4 variability/NSS tables, NASA Exoplanet Archive (`pscomppars`), TESS (`toi`), Kepler/K2 (`cumulative`, `k2pandc`), SIMBAD, VizieR (VSX, ZTF, ASAS-SN, Pan-STARRS, OGLE), and NASA ADS (`ADS_API_TOKEN`), emitting `vetted_candidates.csv`, `unexplained_priority_candidates.csv`, and `vetting_summary.json`.

## Standardized Output Format
Every pipeline outputs a candidate CSV with the common prefix:
`source_id, batch_id, role, method, significance, p_value, bh_q, fdr_pass`
followed by method-specific physical/diagnostic columns, enabling direct cross-method hit-rate and false-positive comparison on any 50,000-star chunk.

## Usage
Run all three pipelines in parallel across CPU cores (`--workers 0` uses all available cores), cross-match against the scatterer pipeline, and vet the candidate shortlist:
```bash
python -m technosig_pipelines.run_all \
  --data-root /path/to/chunk-dir \
  --scatterer-candidates /path/to/chunk-dir/candidates/candidates.csv \
  --workers 0 \
  --vetting \
  --out-dir /path/to/chunk-dir/technosig-results
```
To run cross-method matching and vetting alone on existing candidate CSVs:
```bash
python -m technosig_pipelines.run_all \
  --data-root /path/to/chunk-dir \
  --out-dir /path/to/chunk-dir/technosig-results \
  --cross-match-only \
  --vetting
```
