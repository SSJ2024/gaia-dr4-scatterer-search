# Gaia DR4 Phase II Diagnostics — batch-008

- **Stars analyzed (`status == ok`):** 471 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.269` mmag
- **Global median $\rho_{wF}$:** `0.0068`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1629`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 141 | 0.0348 | 0.0323 | 2.414 | 0.0086 |
| `(12.0, 13.0]` | 70 | 0.0292 | 0.0282 | 2.322 | -0.011 |
| `(13.0, 14.0]` | 45 | 0.0383 | 0.0361 | 3.036 | 0.0321 |
| `(14.0, 15.0]` | 11 | 0.0581 | 0.0561 | 4.981 | 0.0092 |
| `(8.999, 10.5]` | 101 | 0.0375 | 0.0355 | 1.372 | 0.0024 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48603,
  "n_row4_af8_transits": 6893,
  "n_early_127d_transits": 958,
  "n_multipeak_transits": 2440,
  "n_blended_transits": 516,
  "n_intra_transit_gate_mixed": 20313,
  "n_ccd_af_total": 393115,
  "n_ccd_af_flag_ok": 312645,
  "n_joined_transits": 40609,
  "n_sources_joined": 500,
  "n_hygiene_ok": 33695,
  "frac_gate_switched": 0.3115319264202517,
  "frac_gclass_switched": 0.0708217390233692,
  "frac_af_coherent_ok": 0.9925139747346647,
  "frac_in_two_fov_pair": 0.6520722007436776
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 10 | 0.2461 | 2 | 2 | 4 | 4 | 8 | 5 |
| `neg_quiet_control` | 24 | 0.0368 | 0 | 0 | 0 | 0 | 0 | 6 |
| `pilot_binary_ridge` | 87 | 0.0878 | 9 | 9 | 11 | 11 | 40 | 24 |
| `pilot_fgk_ms` | 349 | 0.0342 | 15 | 13 | 15 | 13 | 44 | 85 |
| `pos_vim_VIMF` | 1 | 0.4138 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-008",
  "download_mb": 275.381,
  "kb_per_star": 537.85,
  "download_sec": 1.57,
  "throughput_gb_per_hr": 630.0214,
  "unpack_sec": 30.5,
  "fit_cpu_sec": 50.96,
  "ms_per_star_cpu": 101.92,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 83.32
}
```
