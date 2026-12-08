# Gaia DR4 Phase II Diagnostics — batch-003

- **Stars analyzed (`status == ok`):** 464 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0331` mas/FoV
- **Global quiet median $\sigma_G$:** `2.323` mmag
- **Global median $\rho_{wF}$:** `-0.0182`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1469`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 119 | 0.0349 | 0.0327 | 2.798 | -0.0037 |
| `(12.0, 13.0]` | 78 | 0.0286 | 0.0278 | 2.294 | -0.0433 |
| `(13.0, 14.0]` | 35 | 0.0385 | 0.0374 | 3.132 | -0.0245 |
| `(14.0, 15.0]` | 12 | 0.0492 | 0.0484 | 3.297 | -0.0925 |
| `(8.999, 10.5]` | 110 | 0.0371 | 0.0352 | 1.328 | 0.0076 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48435,
  "n_row4_af8_transits": 6857,
  "n_early_127d_transits": 979,
  "n_multipeak_transits": 3087,
  "n_blended_transits": 524,
  "n_intra_transit_gate_mixed": 19962,
  "n_ccd_af_total": 391112,
  "n_ccd_af_flag_ok": 310085,
  "n_joined_transits": 39749,
  "n_sources_joined": 500,
  "n_hygiene_ok": 32916,
  "frac_gate_switched": 0.28828398198696825,
  "frac_gclass_switched": 0.06229087524214446,
  "frac_af_coherent_ok": 0.9934841128078694,
  "frac_in_two_fov_pair": 0.646129462376412
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 12 | 0.073 | 2 | 2 | 3 | 3 | 5 | 4 |
| `neg_quiet_control` | 20 | 0.0336 | 0 | 0 | 0 | 0 | 0 | 5 |
| `pilot_binary_ridge` | 94 | 0.0607 | 14 | 13 | 13 | 11 | 40 | 25 |
| `pilot_fgk_ms` | 334 | 0.0339 | 15 | 14 | 20 | 19 | 59 | 82 |
| `pos_vim_VIMF` | 3 | 0.197 | 2 | 1 | 2 | 2 | 3 | 3 |
| `pos_vim_VIMO` | 1 | 1.5589 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-003",
  "download_mb": 273.766,
  "kb_per_star": 534.7,
  "download_sec": 1.64,
  "throughput_gb_per_hr": 600.5317,
  "unpack_sec": 29.04,
  "fit_cpu_sec": 48.43,
  "ms_per_star_cpu": 96.86,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 79.4
}
```
