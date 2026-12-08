# Gaia DR4 Phase II Diagnostics — batch-005

- **Stars analyzed (`status == ok`):** 478 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0339` mas/FoV
- **Global quiet median $\sigma_G$:** `2.314` mmag
- **Global median $\rho_{wF}$:** `-0.0003`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1476`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 119 | 0.0354 | 0.0334 | 2.893 | 0.0203 |
| `(12.0, 13.0]` | 82 | 0.0283 | 0.0273 | 2.254 | -0.0041 |
| `(13.0, 14.0]` | 48 | 0.0389 | 0.0376 | 3.13 | -0.0234 |
| `(14.0, 15.0]` | 11 | 0.0514 | 0.0479 | 3.279 | -0.025 |
| `(8.999, 10.5]` | 119 | 0.0371 | 0.0352 | 1.213 | -0.0027 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 47481,
  "n_row4_af8_transits": 6458,
  "n_early_127d_transits": 1075,
  "n_multipeak_transits": 1547,
  "n_blended_transits": 342,
  "n_intra_transit_gate_mixed": 19710,
  "n_ccd_af_total": 382964,
  "n_ccd_af_flag_ok": 312056,
  "n_joined_transits": 40214,
  "n_sources_joined": 500,
  "n_hygiene_ok": 34111,
  "frac_gate_switched": 0.28281195603521164,
  "frac_gclass_switched": 0.0657482468791963,
  "frac_af_coherent_ok": 0.9940567961406476,
  "frac_in_two_fov_pair": 0.6511165265827821
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 10 | 0.052 | 1 | 1 | 1 | 1 | 3 | 2 |
| `neg_quiet_control` | 24 | 0.031 | 0 | 0 | 0 | 0 | 0 | 3 |
| `pilot_binary_ridge` | 87 | 0.0651 | 7 | 7 | 10 | 10 | 41 | 21 |
| `pilot_fgk_ms` | 352 | 0.0347 | 15 | 15 | 19 | 14 | 43 | 88 |
| `pos_vim_VIMA4` | 1 | 0.7583 | 1 | 1 | 1 | 1 | 1 | 1 |
| `pos_vim_VIMF` | 2 | 0.1005 | 2 | 2 | 2 | 2 | 2 | 2 |
| `pos_vim_VIML` | 2 | 0.25 | 2 | 2 | 2 | 2 | 1 | 2 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-005",
  "download_mb": 269.76,
  "kb_per_star": 526.87,
  "download_sec": 1.43,
  "throughput_gb_per_hr": 680.0183,
  "unpack_sec": 29.71,
  "fit_cpu_sec": 52.07,
  "ms_per_star_cpu": 104.14,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 83.52
}
```
