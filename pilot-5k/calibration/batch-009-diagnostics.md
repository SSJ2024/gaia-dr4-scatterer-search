# Gaia DR4 Phase II Diagnostics — batch-009

- **Stars analyzed (`status == ok`):** 472 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0331` mas/FoV
- **Global quiet median $\sigma_G$:** `2.403` mmag
- **Global median $\rho_{wF}$:** `-0.011`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1349`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 131 | 0.0348 | 0.0328 | 2.775 | 0.014 |
| `(12.0, 13.0]` | 75 | 0.0298 | 0.0288 | 2.405 | -0.0461 |
| `(13.0, 14.0]` | 35 | 0.0375 | 0.0367 | 2.853 | -0.0339 |
| `(14.0, 15.0]` | 10 | 0.0517 | 0.0493 | 2.69 | -0.0646 |
| `(8.999, 10.5]` | 105 | 0.0369 | 0.035 | 1.616 | 0.024 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48866,
  "n_row4_af8_transits": 6953,
  "n_early_127d_transits": 941,
  "n_multipeak_transits": 3191,
  "n_blended_transits": 162,
  "n_intra_transit_gate_mixed": 21083,
  "n_ccd_af_total": 395394,
  "n_ccd_af_flag_ok": 319639,
  "n_joined_transits": 41088,
  "n_sources_joined": 500,
  "n_hygiene_ok": 34087,
  "frac_gate_switched": 0.29378407320872274,
  "frac_gclass_switched": 0.05926304517133956,
  "frac_af_coherent_ok": 0.9938181464174455,
  "frac_in_two_fov_pair": 0.6454682632398754
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 13 | 0.0564 | 1 | 1 | 2 | 2 | 5 | 1 |
| `neg_quiet_control` | 15 | 0.0314 | 0 | 0 | 0 | 0 | 0 | 3 |
| `pilot_binary_ridge` | 65 | 0.1049 | 8 | 7 | 12 | 10 | 30 | 13 |
| `pilot_fgk_ms` | 375 | 0.0347 | 16 | 16 | 25 | 23 | 64 | 100 |
| `pos_vim_VIMA2` | 1 | 0.4312 | 0 | 0 | 1 | 1 | 1 | 1 |
| `pos_vim_VIML` | 2 | 0.1648 | 1 | 1 | 2 | 2 | 1 | 2 |
| `pos_vim_VIMO` | 1 | 0.6849 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-009",
  "download_mb": 277.229,
  "kb_per_star": 541.46,
  "download_sec": 1.47,
  "throughput_gb_per_hr": 677.2702,
  "unpack_sec": 30.76,
  "fit_cpu_sec": 51.48,
  "ms_per_star_cpu": 102.96,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 84.09
}
```
