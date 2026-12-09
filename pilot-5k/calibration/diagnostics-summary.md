# Gaia DR4 Phase II Cumulative Calibration (9/10 Batches, 4258 Stars)

- **Stars analyzed (`status == ok`):** 4258 / 4498
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0336` mas/FoV
- **Global quiet median $\sigma_G$:** `2.331` mmag
- **Global median $\rho_{wF}$:** `-0.0051`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1398`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 1135 | 0.0348 | 0.0326 | 2.869 | 0.0011 |
| `(12.0, 13.0]` | 644 | 0.0291 | 0.0281 | 2.205 | -0.0196 |
| `(13.0, 14.0]` | 396 | 0.0385 | 0.0374 | 2.885 | -0.0053 |
| `(14.0, 15.0]` | 84 | 0.053 | 0.0515 | 3.059 | -0.0265 |
| `(8.999, 10.5]` | 1014 | 0.0371 | 0.0352 | 1.399 | -0.0011 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 9,
  "n_row4_af8_transits_total": 60809,
  "mean_frac_gate_switched": 0.2957,
  "mean_frac_gclass_switched": 0.0635
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 107 | 0.0607 | 12 | 12 | 16 | 16 | 37 | 33 |
| `neg_quiet_control` | 233 | 0.0327 | 0 | 0 | 0 | 0 | 0 | 42 |
| `pilot_binary_ridge` | 771 | 0.0651 | 85 | 81 | 93 | 86 | 294 | 179 |
| `pilot_fgk_ms` | 3119 | 0.0348 | 116 | 107 | 130 | 114 | 424 | 737 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMA2` | 2 | 0.2851 | 1 | 1 | 2 | 2 | 2 | 2 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 16 | 0.1691 | 13 | 11 | 12 | 11 | 14 | 16 |
| `pos_vim_VIML` | 4 | 0.1822 | 3 | 3 | 4 | 4 | 2 | 4 |
| `pos_vim_VIMO` | 4 | 1.4557 | 3 | 3 | 3 | 3 | 3 | 3 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 9,
  "batches_total": 10,
  "total_download_gb": 2.2258,
  "kb_per_star_mean": 483.24,
  "mean_throughput_gb_per_hr": 645.6683,
  "total_fit_cpu_sec": 465.45,
  "ms_per_star_cpu_mean": 103.48
}
```
