# Gaia DR4 Phase II Cumulative Calibration (3/10 Batches, 1419 Stars)

- **Stars analyzed (`status == ok`):** 1419 / 1498
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0338` mas/FoV
- **Global quiet median $\sigma_G$:** `2.331` mmag
- **Global median $\rho_{wF}$:** `-0.0046`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1341`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 370 | 0.0344 | 0.0322 | 2.892 | 0.0035 |
| `(12.0, 13.0]` | 203 | 0.0289 | 0.0281 | 2.205 | -0.0284 |
| `(13.0, 14.0]` | 137 | 0.0379 | 0.0366 | 2.742 | -0.0016 |
| `(14.0, 15.0]` | 30 | 0.0525 | 0.049 | 3.154 | -0.0149 |
| `(8.999, 10.5]` | 339 | 0.0372 | 0.0352 | 1.355 | -0.0033 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 3,
  "n_row4_af8_transits_total": 20235,
  "mean_frac_gate_switched": 0.2909,
  "mean_frac_gclass_switched": 0.0603
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 43 | 0.0557 | 4 | 4 | 5 | 5 | 8 | 11 |
| `neg_quiet_control` | 80 | 0.0333 | 0 | 0 | 0 | 0 | 0 | 11 |
| `pilot_binary_ridge` | 279 | 0.0476 | 23 | 21 | 22 | 19 | 69 | 56 |
| `pilot_fgk_ms` | 1010 | 0.0352 | 29 | 26 | 29 | 24 | 120 | 187 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMF` | 3 | 0.197 | 2 | 1 | 2 | 2 | 3 | 3 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 3,
  "batches_total": 10,
  "total_download_gb": 0.5751,
  "kb_per_star_mean": 374.9,
  "mean_throughput_gb_per_hr": 644.9403,
  "total_fit_cpu_sec": 152.89,
  "ms_per_star_cpu_mean": 102.06
}
```
