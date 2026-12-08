# Gaia DR4 Phase II Cumulative Calibration (2/10 Batches, 955 Stars)

- **Stars analyzed (`status == ok`):** 955 / 998
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0342` mas/FoV
- **Global quiet median $\sigma_G$:** `2.339` mmag
- **Global median $\rho_{wF}$:** `-0.0023`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1318`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 251 | 0.0342 | 0.032 | 2.972 | 0.0039 |
| `(12.0, 13.0]` | 125 | 0.0291 | 0.0282 | 2.175 | -0.019 |
| `(13.0, 14.0]` | 102 | 0.0378 | 0.0366 | 2.72 | 0.0007 |
| `(14.0, 15.0]` | 18 | 0.054 | 0.0518 | 2.799 | 0.0292 |
| `(8.999, 10.5]` | 229 | 0.0375 | 0.0353 | 1.384 | -0.0104 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_batches_combined": 2,
  "n_row4_af8_transits_total": 13378,
  "mean_frac_gate_switched": 0.2921,
  "mean_frac_gclass_switched": 0.0594
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 31 | 0.0467 | 2 | 2 | 2 | 2 | 3 | 7 |
| `neg_quiet_control` | 60 | 0.0332 | 0 | 0 | 0 | 0 | 0 | 6 |
| `pilot_binary_ridge` | 185 | 0.046 | 9 | 8 | 9 | 8 | 29 | 31 |
| `pilot_fgk_ms` | 676 | 0.0359 | 14 | 12 | 9 | 5 | 61 | 105 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMO` | 2 | 1.9015 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batches_done": 2,
  "batches_total": 10,
  "total_download_gb": 0.3013,
  "kb_per_star_mean": 294.83,
  "mean_throughput_gb_per_hr": 690.8927,
  "total_fit_cpu_sec": 104.46,
  "ms_per_star_cpu_mean": 104.67
}
```
