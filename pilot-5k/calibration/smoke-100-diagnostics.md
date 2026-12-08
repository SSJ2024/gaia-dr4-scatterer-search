# Gaia DR4 Phase II Diagnostics — smoke-100

- **Stars analyzed (`status == ok`):** 95 / 100
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0346` mas/FoV
- **Global quiet median $\sigma_G$:** `2.611` mmag
- **Global median $\rho_{wF}$:** `-0.0277`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1076`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 28 | 0.0332 | 0.0312 | 2.333 | -0.0291 |
| `(12.0, 13.0]` | 10 | 0.0263 | 0.0252 | 3.965 | -0.0624 |
| `(13.0, 14.0]` | 10 | 0.0413 | 0.0396 | 3.274 | -0.0023 |
| `(14.0, 15.0]` | 2 | 0.0514 | 0.0486 | 1.815 | -0.03 |
| `(8.999, 10.5]` | 22 | 0.0373 | 0.0355 | 2.202 | -0.0685 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 9852,
  "n_row4_af8_transits": 1360,
  "n_early_127d_transits": 247,
  "n_multipeak_transits": 450,
  "n_blended_transits": 204,
  "n_intra_transit_gate_mixed": 4217,
  "n_ccd_af_total": 79760,
  "n_ccd_af_flag_ok": 65142,
  "n_joined_transits": 8359,
  "n_sources_joined": 100,
  "n_hygiene_ok": 6904,
  "frac_gate_switched": 0.2986003110419907,
  "frac_gclass_switched": 0.061610240459385096,
  "frac_af_coherent_ok": 0.9937791601866252,
  "frac_in_two_fov_pair": 0.6469673405909798
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 3 | 0.0707 | 0 | 0 | 0 | 0 | 0 | 0 |
| `neg_quiet_control` | 7 | 0.0365 | 0 | 0 | 0 | 0 | 0 | 0 |
| `pilot_binary_ridge` | 19 | 0.0443 | 0 | 0 | 0 | 0 | 0 | 1 |
| `pilot_fgk_ms` | 66 | 0.0359 | 1 | 0 | 0 | 0 | 0 | 6 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "smoke-100",
  "download_mb": 9.236,
  "kb_per_star": 90.19,
  "download_sec": 0.05,
  "throughput_gb_per_hr": 621.4717,
  "unpack_sec": 14.23,
  "fit_cpu_sec": 10.42,
  "ms_per_star_cpu": 104.2,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 24.85
}
```
