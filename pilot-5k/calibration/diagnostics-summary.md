# Gaia DR4 Phase II Cumulative Calibration (7/10 Batches, 3315 Stars)

- **Stars analyzed (`status == ok`):** 3315 / 3498
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.33` mmag
- **Global median $\rho_{wF}$:** `-0.0065`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1335`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 863 | 0.0347 | 0.0326 | 2.983 | -0.0018 |
| `(12.0, 13.0]` | 499 | 0.0289 | 0.028 | 2.175 | -0.0184 |
| `(13.0, 14.0]` | 316 | 0.0388 | 0.0376 | 2.88 | -0.0053 |
| `(14.0, 15.0]` | 63 | 0.0527 | 0.0509 | 3.066 | -0.025 |
| `(8.999, 10.5]` | 808 | 0.0371 | 0.0352 | 1.387 | -0.0048 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 7,
  "n_row4_af8_transits_total": 46963,
  "mean_frac_gate_switched": 0.2937,
  "mean_frac_gclass_switched": 0.063
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 84 | 0.0565 | 9 | 9 | 10 | 10 | 24 | 27 |
| `neg_quiet_control` | 194 | 0.0326 | 0 | 0 | 0 | 0 | 0 | 33 |
| `pilot_binary_ridge` | 619 | 0.0603 | 68 | 65 | 70 | 65 | 224 | 142 |
| `pilot_fgk_ms` | 2395 | 0.035 | 85 | 78 | 90 | 78 | 316 | 552 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA2` | 1 | 0.139 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 15 | 0.1579 | 12 | 10 | 11 | 10 | 13 | 15 |
| `pos_vim_VIML` | 2 | 0.25 | 2 | 2 | 2 | 2 | 1 | 2 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 7,
  "batches_total": 10,
  "total_download_gb": 1.6732,
  "kb_per_star_mean": 467.11,
  "mean_throughput_gb_per_hr": 642.833,
  "total_fit_cpu_sec": 363.01,
  "ms_per_star_cpu_mean": 103.78
}
```
