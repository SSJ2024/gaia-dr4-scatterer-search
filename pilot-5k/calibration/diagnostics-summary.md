# Gaia DR4 Phase II Cumulative Calibration (5/10 Batches, 2371 Stars)

- **Stars analyzed (`status == ok`):** 2371 / 2498
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.329` mmag
- **Global median $\rho_{wF}$:** `-0.0057`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1346`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 612 | 0.0344 | 0.0325 | 2.978 | -0.0023 |
| `(12.0, 13.0]` | 350 | 0.0286 | 0.0278 | 2.177 | -0.0211 |
| `(13.0, 14.0]` | 228 | 0.0384 | 0.0371 | 2.88 | -0.0018 |
| `(14.0, 15.0]` | 50 | 0.0521 | 0.0505 | 3.154 | -0.0314 |
| `(8.999, 10.5]` | 578 | 0.0372 | 0.0351 | 1.347 | -0.0013 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 5,
  "n_row4_af8_transits_total": 33360,
  "mean_frac_gate_switched": 0.2904,
  "mean_frac_gclass_switched": 0.061
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 63 | 0.0557 | 7 | 7 | 9 | 9 | 16 | 16 |
| `neg_quiet_control` | 133 | 0.0327 | 0 | 0 | 0 | 0 | 0 | 19 |
| `pilot_binary_ridge` | 454 | 0.0551 | 39 | 36 | 47 | 43 | 148 | 99 |
| `pilot_fgk_ms` | 1703 | 0.0349 | 60 | 56 | 64 | 54 | 220 | 369 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 11 | 0.1307 | 8 | 6 | 7 | 7 | 9 | 11 |
| `pos_vim_VIML` | 2 | 0.25 | 2 | 2 | 2 | 2 | 1 | 2 |
| `pos_vim_VIMO` | 3 | 1.5589 | 2 | 2 | 2 | 2 | 2 | 2 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 5,
  "batches_total": 10,
  "total_download_gb": 1.1215,
  "kb_per_star_mean": 438.43,
  "mean_throughput_gb_per_hr": 657.5435,
  "total_fit_cpu_sec": 256.96,
  "ms_per_star_cpu_mean": 102.87
}
```
