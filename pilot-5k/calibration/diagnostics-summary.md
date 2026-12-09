# Gaia DR4 Phase II Cumulative Calibration (8/10 Batches, 3786 Stars)

- **Stars analyzed (`status == ok`):** 3786 / 3998
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.329` mmag
- **Global median $\rho_{wF}$:** `-0.0047`
- **Global median intra-pair (106.5 min) AL corr:** `-0.14`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 1004 | 0.0348 | 0.0326 | 2.889 | 0.0009 |
| `(12.0, 13.0]` | 569 | 0.029 | 0.028 | 2.198 | -0.0176 |
| `(13.0, 14.0]` | 361 | 0.0387 | 0.0375 | 2.898 | -0.0033 |
| `(14.0, 15.0]` | 74 | 0.0532 | 0.0516 | 3.252 | -0.021 |
| `(8.999, 10.5]` | 909 | 0.0372 | 0.0352 | 1.387 | -0.003 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 8,
  "n_row4_af8_transits_total": 53856,
  "mean_frac_gate_switched": 0.2959,
  "mean_frac_gclass_switched": 0.064
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 94 | 0.0662 | 11 | 11 | 14 | 14 | 32 | 32 |
| `neg_quiet_control` | 218 | 0.0331 | 0 | 0 | 0 | 0 | 0 | 39 |
| `pilot_binary_ridge` | 706 | 0.061 | 77 | 74 | 81 | 76 | 264 | 166 |
| `pilot_fgk_ms` | 2744 | 0.0348 | 100 | 91 | 105 | 91 | 360 | 637 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA2` | 1 | 0.139 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 16 | 0.1691 | 13 | 11 | 12 | 11 | 14 | 16 |
| `pos_vim_VIML` | 2 | 0.25 | 2 | 2 | 2 | 2 | 1 | 2 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 8,
  "batches_total": 10,
  "total_download_gb": 1.9485,
  "kb_per_star_mean": 475.95,
  "mean_throughput_gb_per_hr": 641.1991,
  "total_fit_cpu_sec": 413.97,
  "ms_per_star_cpu_mean": 103.54
}
```
