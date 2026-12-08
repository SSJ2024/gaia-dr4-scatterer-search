# Gaia DR4 Phase II Cumulative Calibration (1/10 Batches, 476 Stars)

- **Stars analyzed (`status == ok`):** 476 / 499
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0336` mas/FoV
- **Global quiet median $\sigma_G$:** `2.586` mmag
- **Global median $\rho_{wF}$:** `-0.0005`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1589`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 127 | 0.034 | 0.0316 | 3.012 | 0.0079 |
| `(12.0, 13.0]` | 61 | 0.0289 | 0.0281 | 2.722 | -0.021 |
| `(13.0, 14.0]` | 47 | 0.0379 | 0.0365 | 3.064 | 0.0084 |
| `(14.0, 15.0]` | 10 | 0.0549 | 0.0521 | 2.5 | 0.0236 |
| `(8.999, 10.5]` | 104 | 0.0369 | 0.035 | 1.68 | -0.0081 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 1,
  "n_row4_af8_transits_total": 6575,
  "mean_frac_gate_switched": 0.2915,
  "mean_frac_gclass_switched": 0.0559
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 18 | 0.0525 | 0 | 0 | 0 | 0 | 0 | 2 |
| `neg_quiet_control` | 35 | 0.0323 | 0 | 0 | 0 | 0 | 0 | 2 |
| `pilot_binary_ridge` | 96 | 0.0725 | 0 | 0 | 0 | 0 | 0 | 8 |
| `pilot_fgk_ms` | 326 | 0.0356 | 1 | 0 | 0 | 0 | 0 | 29 |
| `pos_vim_VIMO` | 1 | 2.4506 | 0 | 0 | 0 | 0 | 0 | 0 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 1,
  "batches_total": 10,
  "total_download_gb": 0.0447,
  "kb_per_star_mean": 87.43,
  "mean_throughput_gb_per_hr": 804.1486,
  "total_fit_cpu_sec": 51.15,
  "ms_per_star_cpu_mean": 102.51
}
```
