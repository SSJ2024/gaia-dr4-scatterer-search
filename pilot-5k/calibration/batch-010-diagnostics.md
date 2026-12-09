# Gaia DR4 Phase II Diagnostics — batch-010

- **Stars analyzed (`status == ok`):** 470 / 499
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0334` mas/FoV
- **Global quiet median $\sigma_G$:** `2.473` mmag
- **Global median $\rho_{wF}$:** `-0.0166`
- **Global median intra-pair (106.5 min) AL corr:** `-0.114`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 119 | 0.0337 | 0.0313 | 2.797 | -0.0101 |
| `(12.0, 13.0]` | 64 | 0.0282 | 0.0271 | 2.08 | -0.0197 |
| `(13.0, 14.0]` | 48 | 0.0397 | 0.0391 | 3.211 | -0.0411 |
| `(14.0, 15.0]` | 13 | 0.0517 | 0.0489 | 2.797 | -0.0764 |
| `(8.999, 10.5]` | 110 | 0.0372 | 0.0355 | 1.648 | -0.0034 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 47668,
  "n_row4_af8_transits": 6655,
  "n_early_127d_transits": 1034,
  "n_multipeak_transits": 3070,
  "n_blended_transits": 387,
  "n_intra_transit_gate_mixed": 19711,
  "n_ccd_af_total": 385546,
  "n_ccd_af_flag_ok": 307549,
  "n_joined_transits": 39458,
  "n_sources_joined": 499,
  "n_hygiene_ok": 32530,
  "frac_gate_switched": 0.2965431598155,
  "frac_gclass_switched": 0.06095088448476862,
  "frac_af_coherent_ok": 0.9931826245628262,
  "frac_in_two_fov_pair": 0.6468650210350246
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 14 | 0.163 | 4 | 4 | 6 | 5 | 8 | 6 |
| `neg_quiet_control` | 34 | 0.0343 | 1 | 1 | 1 | 1 | 1 | 7 |
| `pilot_binary_ridge` | 89 | 0.0729 | 12 | 10 | 13 | 12 | 43 | 22 |
| `pilot_fgk_ms` | 330 | 0.0353 | 13 | 12 | 20 | 17 | 57 | 82 |
| `pos_vim_VIMA4` | 1 | 8.9585 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIML` | 1 | 1.303 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMO` | 1 | 0.8588 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-010",
  "download_mb": 269.33,
  "kb_per_star": 526.03,
  "download_sec": 1.46,
  "throughput_gb_per_hr": 664.4484,
  "unpack_sec": 29.83,
  "fit_cpu_sec": 50.95,
  "ms_per_star_cpu": 102.1,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 82.49
}
```
