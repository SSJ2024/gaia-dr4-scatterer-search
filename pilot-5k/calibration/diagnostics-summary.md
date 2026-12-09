# Gaia DR4 Phase II Cumulative Calibration (6/10 Batches, 2836 Stars)

- **Stars analyzed (`status == ok`):** 2836 / 2998
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.319` mmag
- **Global median $\rho_{wF}$:** `-0.0056`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1361`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 741 | 0.0345 | 0.0326 | 2.899 | -0.0018 |
| `(12.0, 13.0]` | 413 | 0.0286 | 0.0279 | 2.157 | -0.0207 |
| `(13.0, 14.0]` | 277 | 0.0385 | 0.0374 | 2.909 | -0.0023 |
| `(14.0, 15.0]` | 57 | 0.0523 | 0.0509 | 3.243 | -0.022 |
| `(8.999, 10.5]` | 693 | 0.0372 | 0.0352 | 1.387 | -0.0012 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 6,
  "n_row4_af8_transits_total": 40112,
  "mean_frac_gate_switched": 0.2919,
  "mean_frac_gclass_switched": 0.0626
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 77 | 0.0557 | 7 | 7 | 10 | 10 | 20 | 21 |
| `neg_quiet_control` | 160 | 0.033 | 0 | 0 | 0 | 0 | 0 | 24 |
| `pilot_binary_ridge` | 540 | 0.0576 | 56 | 53 | 57 | 53 | 189 | 123 |
| `pilot_fgk_ms` | 2039 | 0.0349 | 69 | 65 | 77 | 67 | 263 | 454 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA2` | 1 | 0.139 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 12 | 0.1433 | 9 | 7 | 8 | 7 | 10 | 12 |
| `pos_vim_VIML` | 2 | 0.25 | 2 | 2 | 2 | 2 | 1 | 2 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 6,
  "batches_total": 10,
  "total_download_gb": 1.3973,
  "kb_per_star_mean": 455.14,
  "mean_throughput_gb_per_hr": 642.4226,
  "total_fit_cpu_sec": 310.33,
  "ms_per_star_cpu_mean": 103.51
}
```
