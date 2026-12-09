# Pipeline 1: Periodic & Aperiodic Megastructure Transit / Dimming Search

## Published Literature Implemented
1. **Kovács, G., Zucker, S., & Mazeh, T. (2002), A&A, 391, 369** — *A box-fitting algorithm in the search for periodic transits* (Box-fitting Least Squares, BLS). Implemented via `astropy.timeseries.BoxLeastSquares` on cleaned Gaia DR4 `G`-band epoch photometry (`hygiene_ok == True`), searching trial periods $P \in [0.5, \min(500, 0.5\Delta T)]\,\text{d}$ and restricting to positive flux decrements (`depth > 0`) with $\ge 3$ in-transit epochs spanning $\ge 2$ distinct transit windows.
2. **Boyajian, T. S., LaCourse, D. M., Rappaport, S. A., et al. (2016), MNRAS, 457, 3988** — *Planet Hunters IX. KIC 8462852 – where's the flux?* Quantifies deep, irregular, **asymmetric** aperiodic dimming events relative to a robust median baseline and the empirical Gaia DR4 quiet-star photometric floor ($\sigma_{G,\text{floor}} = 2.153\times 10^{-3}$ in relative flux $\leftrightarrow 2.338\,\text{mmag}$), clustering 106.5-min FoV pairs into independent visits (`> 0.25 d`) and requiring dimming-dominated asymmetry (`dim_asymmetry >= 0.5`).

## Input & Output Schema
- **Inputs:** Gaia DR4 `transits_clean.parquet` (`t_days`, `af_flux_clean`, `af_flux_err_clean`, `hygiene_ok`) + sample table (`source_id`, `batch_id`, `role`).
- **Outputs:** Standardized candidate table (`source_id`, `batch_id`, `role`, `method`, `significance`, `p_value`, `bh_q`, `fdr_pass`) plus `dimming_mode` (`periodic_bls` or `aperiodic_dim`), `bls_period_d`, `bls_depth_frac`, `bls_snr`, `max_dim_frac`, `n_dim_visits_3sig`, `dim_snr_aperiodic`, and `dim_asymmetry`.
