# Gaia DR4 Phase II Cumulative Calibration (10/10 Batches, 4728 Stars)

- **Stars analyzed (`status == ok`):** 4728 / 4997
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0336` mas/FoV
- **Global quiet median $\sigma_G$:** `2.338` mmag
- **Global median $\rho_{wF}$:** `-0.0056`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1346`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 1254 | 0.0346 | 0.0325 | 2.868 | -0.001 |
| `(12.0, 13.0]` | 708 | 0.029 | 0.028 | 2.205 | -0.0197 |
| `(13.0, 14.0]` | 444 | 0.0387 | 0.0374 | 2.912 | -0.008 |
| `(14.0, 15.0]` | 97 | 0.0527 | 0.0511 | 3.052 | -0.028 |
| `(8.999, 10.5]` | 1124 | 0.0372 | 0.0352 | 1.418 | -0.0012 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 10,
  "n_row4_af8_transits_total": 67464,
  "mean_frac_gate_switched": 0.2957,
  "mean_frac_gclass_switched": 0.0632
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 121 | 0.0667 | 16 | 16 | 22 | 21 | 45 | 39 |
| `neg_quiet_control` | 267 | 0.0327 | 1 | 1 | 1 | 1 | 1 | 49 |
| `pilot_binary_ridge` | 860 | 0.0663 | 97 | 91 | 106 | 98 | 337 | 201 |
| `pilot_fgk_ms` | 3449 | 0.0348 | 129 | 119 | 150 | 131 | 481 | 819 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA2` | 2 | 0.2851 | 1 | 1 | 2 | 2 | 2 | 2 |
| `pos_vim_VIMA4` | 2 | 4.8584 | 2 | 2 | 2 | 2 | 2 | 2 |
| `pos_vim_VIMF` | 16 | 0.1691 | 13 | 11 | 12 | 11 | 14 | 16 |
| `pos_vim_VIML` | 5 | 0.2133 | 4 | 4 | 5 | 5 | 3 | 5 |
| `pos_vim_VIMO` | 5 | 1.3525 | 4 | 4 | 4 | 4 | 4 | 4 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 10,
  "batches_total": 10,
  "total_download_gb": 2.4951,
  "kb_per_star_mean": 487.62,
  "mean_throughput_gb_per_hr": 647.6086,
  "total_fit_cpu_sec": 516.4,
  "ms_per_star_cpu_mean": 103.34
}
```
