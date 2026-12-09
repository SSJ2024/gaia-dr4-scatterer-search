# Pipeline 2: Astrometric Wobble & Keplerian Companion Fitting

## Published Literature Implemented
1. **Halbwachs, J.-L., Pourbaix, D., Arenou, F., et al. (2023), A&A, 674, A9** — *Gaia Data Release 3: Astrometric binary star processing* (12-parameter two-body Keplerian model: 5 single-star astrometric parameters + 4 linear Thiele-Innes constants $(A, B, F, G)$ + 3 nonlinear orbital elements $(P, e, T_0)$, with exact Thiele-Innes $\rightarrow$ Campbell inversion for photocentric semi-major axis $a_0$ and inclination $i$).
2. **Holl, B., Sozzetti, A., Sahlmann, J., et al. (2023), A&A, 674, A10** — *Gaia Data Release 3: Astrometric orbit determination with MCMC and genetic algorithms* (two-stage circular periodogram screen followed by eccentric Keplerian refinement and $F$-test model comparison against the 5-parameter single-star null).

## Input & Output Schema
- **Inputs:** Gaia DR4 `transits_clean.parquet` (`t_days`, `dt_yr`, `w_al_mas`, `sigma_al_formal_mas`, `psi_deg`, `parallax_factor_al`, `hygiene_ok`) + `distance_pc` from sample table.
- **Outputs:** Standardized candidate table (`source_id`, `batch_id`, `role`, `method`, `significance`, `p_value`, `bh_q`, `fdr_pass`) plus `f_stat`, `delta_chi2`, `chi2_0_red`, `chi2_orb_red`, `period_d`, `eccentricity`, `a0_mas`, `a0_au`, and `inclination_deg`.
