# Gaia DR4 Phase II Diagnostics — batch-001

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
  "n_raw_transits": 47561,
  "n_row4_af8_transits": 6575,
  "n_early_127d_transits": 1054,
  "n_multipeak_transits": 2040,
  "n_blended_transits": 538,
  "n_intra_transit_gate_mixed": 20256,
  "n_ccd_af_total": 384960,
  "n_ccd_af_flag_ok": 312504,
  "n_joined_transits": 40281,
  "n_sources_joined": 499,
  "n_hygiene_ok": 33952,
  "frac_gate_switched": 0.29152702266577296,
  "frac_gclass_switched": 0.05588242595764752,
  "frac_af_coherent_ok": 0.9936942975596436,
  "frac_in_two_fov_pair": 0.6465331049378119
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
  "batch_name": "batch-001",
  "download_mb": 44.675,
  "kb_per_star": 87.26,
  "download_sec": 0.2,
  "throughput_gb_per_hr": 812.3224,
  "unpack_sec": 69.17,
  "fit_cpu_sec": 51.15,
  "ms_per_star_cpu": 102.51,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 121.02
}
```
