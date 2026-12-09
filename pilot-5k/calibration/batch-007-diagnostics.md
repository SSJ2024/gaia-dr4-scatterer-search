# Gaia DR4 Phase II Diagnostics — batch-007

- **Stars analyzed (`status == ok`):** 479 / 500
- **Global quiet median $\sigma_{\mathrm{AL}}$ (M1):** `0.0334` mas/FoV
- **Global quiet median $\sigma_G$:** `2.447` mmag
- **Global median $\rho_{wF}$:** `-0.012`
- **Global median intra-pair (106.5 min) AL corr:** `-0.1171`

## Empirical Noise & Flux–Centroid Correlation by $G$ Bin

| $G$ Bin | $N$ | Median $\sigma_{\mathrm{AL}}$ (M0) [mas] | Median $\sigma_{\mathrm{AL}}$ (M1) [mas] | Median $\sigma_G$ [mmag] | Median $\rho_{wF}$ |
|---|---:|---:|---:|---:|---:|
| `(10.5, 12.0]` | 122 | 0.0359 | 0.0339 | 3.243 | -0.0005 |
| `(12.0, 13.0]` | 86 | 0.03 | 0.0294 | 2.531 | -0.0035 |
| `(13.0, 14.0]` | 39 | 0.0401 | 0.0393 | 2.571 | -0.0225 |
| `(14.0, 15.0]` | 6 | 0.0589 | 0.0574 | 2.63 | -0.0601 |
| `(8.999, 10.5]` | 115 | 0.037 | 0.035 | 1.395 | -0.0153 |

## Hygiene & Focal-Plane Rates

```json
{
  "n_raw_transits": 48477,
  "n_row4_af8_transits": 6851,
  "n_early_127d_transits": 960,
  "n_multipeak_transits": 1851,
  "n_blended_transits": 551,
  "n_intra_transit_gate_mixed": 20792,
  "n_ccd_af_total": 391738,
  "n_ccd_af_flag_ok": 315640,
  "n_joined_transits": 40915,
  "n_sources_joined": 500,
  "n_hygiene_ok": 34442,
  "frac_gate_switched": 0.30409385311010634,
  "frac_gclass_switched": 0.0656727361603324,
  "frac_af_coherent_ok": 0.9938897714774533,
  "frac_in_two_fov_pair": 0.6574605890260296
}
```

## Control Family & Dimming-Mirror Audit

| Role | $N$ | Med $\sigma_{\mathrm{AL}}$ [mas] | Track A $>4\sigma$ | Track A $>5\sigma$ | Dim Mirror $>4\sigma$ | Dim Mirror $>5\sigma$ | M2 Fixed $\Delta\chi^2>25$ | Track B Eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_scanangle` | 7 | 0.0667 | 2 | 2 | 0 | 0 | 4 | 6 |
| `neg_quiet_control` | 34 | 0.0307 | 0 | 0 | 0 | 0 | 0 | 9 |
| `pilot_binary_ridge` | 79 | 0.09 | 12 | 12 | 13 | 12 | 35 | 19 |
| `pilot_fgk_ms` | 356 | 0.0351 | 16 | 13 | 13 | 11 | 53 | 98 |
| `pos_vim_VIMF` | 3 | 0.2244 | 3 | 3 | 3 | 3 | 3 | 3 |

## DataLink & Compute Throughput

```json
{
  "batch_name": "batch-007",
  "download_mb": 275.882,
  "kb_per_star": 538.83,
  "download_sec": 1.54,
  "throughput_gb_per_hr": 644.6893,
  "unpack_sec": 30.59,
  "fit_cpu_sec": 52.68,
  "ms_per_star_cpu": 105.36,
  "n_time_slides_per_star": 200,
  "wall_sec_total": 85.11
}
```
