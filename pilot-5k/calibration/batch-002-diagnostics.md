# Gaia DR4 Phase II Diagnostics — batch-002

- **Stars analyzed (`status == ok`):** 479 / 499
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0346` mas/FoV
- **Global quiet median $\sigma_G$:** `2.073` mmag
- **Global median $\rho_{wF}$:** `-0.0044`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1215`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 124 | 0.0355 | 0.0323 | 2.832 | -0.0002 |
| `(12.0, 13.0]` | 64 | 0.0293 | 0.0287 | 1.929 | -0.0135 |
| `(13.0, 14.0]` | 55 | 0.0377 | 0.0366 | 2.632 | -0.0023 |
| `(14.0, 15.0]` | 8 | 0.0537 | 0.0506 | 3.162 | 0.0292 |
| `(8.999, 10.5]` | 125 | 0.0384 | 0.0356 | 1.242 | -0.0118 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 49108,
  "n_row4_af8_transits": 6803,
  "n_early_127d_transits": 984,
  "n_multipeak_transits": 2591,
  "n_blended_transits": 320,
  "n_intra_transit_gate_mixed": 20066,
  "n_ccd_af_total": 396036,
  "n_ccd_af_flag_ok": 320085,
  "n_joined_transits": 41204,
  "n_sources_joined": 499,
  "n_hygiene_ok": 34437,
  "frac_gate_switched": 0.2927628385593632,
  "frac_gclass_switched": 0.06285797495388797,
  "frac_af_coherent_ok": 0.9933744296670226,
  "frac_in_two_fov_pair": 0.6592321133870498
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 13 | 0.0456 | 2 | 2 | 2 | 2 | 3 | 5 |
| `neg_quiet_control` | 25 | 0.0347 | 0 | 0 | 0 | 0 | 0 | 4 |
| `pilot_binary_ridge` | 89 | 0.0418 | 9 | 8 | 9 | 8 | 29 | 23 |
| `pilot_fgk_ms` | 350 | 0.0363 | 13 | 12 | 9 | 5 | 61 | 76 |
| `pos_microlens` | 1 | 0.1765 | 1 | 1 | 0 | 0 | 1 | 1 |
| `pos_vim_VIMO` | 1 | 1.3525 | 1 | 1 | 1 | 1 | 1 | 1 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-002",
  "download_mb": 256.631,
  "kb_per_star": 501.23,
  "download_sec": 1.37,
  "throughput_gb_per_hr": 676.7262,
  "unpack_sec": 34.53,
  "fit_cpu_sec": 53.31,
  "ms_per_star_cpu": 106.83,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 90.09
}
```
