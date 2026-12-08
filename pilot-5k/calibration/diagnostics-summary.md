# Gaia DR4 Phase II Cumulative Calibration (4/10 Batches, 1893 Stars)

- **Stars analyzed (`status == ok`):** 1893 / 1998
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0336` mas/FoV
- **Global quiet median $\sigma_G$:** `2.331` mmag
- **Global median $\rho_{wF}$:** `-0.0068`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1338`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 493 | 0.0343 | 0.0321 | 2.983 | -0.0059 |
| `(12.0, 13.0]` | 268 | 0.0288 | 0.028 | 2.151 | -0.0246 |
| `(13.0, 14.0]` | 180 | 0.0383 | 0.037 | 2.791 | 0.0007 |
| `(14.0, 15.0]` | 39 | 0.0527 | 0.0509 | 3.066 | -0.0377 |
| `(8.999, 10.5]` | 459 | 0.0372 | 0.0351 | 1.421 | -0.0012 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 4,
  "n_row4_af8_transits_total": 26902,
  "mean_frac_gate_switched": 0.2924,
  "mean_frac_gclass_switched": 0.0598
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 53 | 0.0573 | 6 | 6 | 8 | 8 | 13 | 14 |
| `neg_quiet_control` | 109 | 0.0332 | 0 | 0 | 0 | 0 | 0 | 16 |
| `pilot_binary_ridge` | 367 | 0.0522 | 32 | 29 | 37 | 33 | 107 | 78 |
| `pilot_fgk_ms` | 1351 | 0.035 | 45 | 41 | 45 | 40 | 177 | 281 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMF` | 9 | 0.156 | 6 | 4 | 5 | 5 | 7 | 9 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 4,
  "batches_total": 10,
  "total_download_gb": 0.8517,
  "kb_per_star_mean": 416.29,
  "mean_throughput_gb_per_hr": 650.994,
  "total_fit_cpu_sec": 204.89,
  "ms_per_star_cpu_mean": 102.55
}
```
