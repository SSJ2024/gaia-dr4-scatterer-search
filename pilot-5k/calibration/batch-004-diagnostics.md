# Gaia DR4 Phase II Diagnostics — batch-004

- **Stars analyzed (`status == ok`):** 474 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0335` mas/FoV
- **Global quiet median $\sigma_G$:** `2.313` mmag
- **Global median $\rho_{wF}$:** `-0.0134`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1259`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 123 | 0.0339 | 0.0321 | 3.605 | -0.0292 |
| `(12.0, 13.0]` | 65 | 0.0284 | 0.0272 | 1.715 | -0.0207 |
| `(13.0, 14.0]` | 43 | 0.0394 | 0.0387 | 2.91 | 0.0195 |
| `(14.0, 15.0]` | 9 | 0.0529 | 0.0517 | 2.718 | -0.092 |
| `(8.999, 10.5]` | 120 | 0.0366 | 0.0344 | 1.503 | 0.0077 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48834,
  "n_row4_af8_transits": 6667,
  "n_early_127d_transits": 1073,
  "n_multipeak_transits": 2931,
  "n_blended_transits": 195,
  "n_intra_transit_gate_mixed": 20490,
  "n_ccd_af_total": 393840,
  "n_ccd_af_flag_ok": 317239,
  "n_joined_transits": 40983,
  "n_sources_joined": 500,
  "n_hygiene_ok": 33857,
  "frac_gate_switched": 0.29683039308981773,
  "frac_gclass_switched": 0.05817046092282166,
  "frac_af_coherent_ok": 0.992997096357026,
  "frac_in_two_fov_pair": 0.6559305077715151
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 10 | 0.0615 | 2 | 2 | 3 | 3 | 5 | 3 |
| `neg_quiet_control` | 29 | 0.0325 | 0 | 0 | 0 | 0 | 0 | 5 |
| `pilot_binary_ridge` | 88 | 0.0764 | 9 | 8 | 15 | 14 | 38 | 22 |
| `pilot_fgk_ms` | 341 | 0.0342 | 16 | 15 | 16 | 16 | 57 | 94 |
| `pos_vim_VIMF` | 6 | 0.1433 | 4 | 3 | 3 | 3 | 4 | 6 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-004",
  "download_mb": 276.645,
  "kb_per_star": 540.32,
  "download_sec": 1.5,
  "throughput_gb_per_hr": 663.977,
  "unpack_sec": 30.57,
  "fit_cpu_sec": 52.0,
  "ms_per_star_cpu": 104.0,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 84.32
}
```
