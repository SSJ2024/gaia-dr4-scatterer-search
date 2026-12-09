# Gaia DR4 Phase II Diagnostics — batch-006

- **Stars analyzed (`status == ok`):** 465 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0337` mas/FoV
- **Global quiet median $\sigma_G$:** `2.303` mmag
- **Global median $\rho_{wF}$:** `-0.005`
- **Global median intra-pair (106.5 min) AL corr:** `-0.141`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 129 | 0.0352 | 0.0329 | 2.711 | -0.0011 |
| `(12.0, 13.0]` | 63 | 0.0288 | 0.0279 | 1.969 | -0.0174 |
| `(13.0, 14.0]` | 49 | 0.0396 | 0.0387 | 3.188 | -0.0125 |
| `(14.0, 15.0]` | 7 | 0.0579 | 0.0544 | 3.246 | 0.0561 |
| `(8.999, 10.5]` | 115 | 0.0374 | 0.0357 | 1.509 | 0.0001 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48939,
  "n_row4_af8_transits": 6752,
  "n_early_127d_transits": 997,
  "n_multipeak_transits": 3423,
  "n_blended_transits": 460,
  "n_intra_transit_gate_mixed": 20179,
  "n_ccd_af_total": 395207,
  "n_ccd_af_flag_ok": 315664,
  "n_joined_transits": 40377,
  "n_sources_joined": 500,
  "n_hygiene_ok": 33242,
  "frac_gate_switched": 0.2992792926666171,
  "frac_gclass_switched": 0.07053520568640563,
  "frac_af_coherent_ok": 0.9924957277658073,
  "frac_in_two_fov_pair": 0.6472249052678505
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 14 | 0.0524 | 0 | 0 | 1 | 1 | 4 | 5 |
| `neg_quiet_control` | 27 | 0.0332 | 0 | 0 | 0 | 0 | 0 | 5 |
| `pilot_binary_ridge` | 86 | 0.0994 | 17 | 17 | 10 | 10 | 41 | 24 |
| `pilot_fgk_ms` | 336 | 0.0348 | 9 | 9 | 13 | 13 | 43 | 85 |
| `pos_vim_VIMA2` | 1 | 0.139 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 1 | 0.1579 | 1 | 1 | 1 | 0 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-006",
  "download_mb": 275.792,
  "kb_per_star": 538.66,
  "download_sec": 1.69,
  "throughput_gb_per_hr": 585.8976,
  "unpack_sec": 31.61,
  "fit_cpu_sec": 53.37,
  "ms_per_star_cpu": 106.74,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 87.15
}
```
