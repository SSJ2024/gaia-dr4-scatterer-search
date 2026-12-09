# Pipeline 3: Dyson Sphere & Mid-Infrared Waste-Heat Excess (AllWISE)

## Published Literature Implemented
1. **Wright, J. T., Griffith, R. L., Sigurdsson, S., Povich, M. S., & Mullan, B. (2014), ApJ, 792, 26** & **Griffith, R. L., Wright, J. T., Maldonado, J., et al. (2015), ApJS, 217, 25** — *The $\hat{G}$ Infrared Search for Extraterrestrial Civilizations with Large Energy Supplies*: mid-infrared waste-heat parameterization ($\gamma = L_{\text{IR}}/L_*$, Dyson blackbody temperature $T_D$) in WISE $W1$–$W4$ after strict quality/contamination vetting (`cc_flags == '0000'`, non-upper-limit `ph_qual` in `{'A','B','C'}`).
2. **Suazo, M., Zackrisson, E., Maurya, P. K., et al. (2024), MNRAS, 531, 695** — *Project Hephaistos – II. Dyson sphere candidates from Gaia DR3, 2MASS, and WISE*: empirical stellar photospheric color-locus calibration versus reddening-corrected Gaia color $(G_{\text{BP}}-G_{\text{RP}})_0$ to measure standardized mid-IR excess $Z_{13}$ ($W1-W3$) and $Z_{14}$ ($W1-W4$), followed by two-component stellar + Dyson blackbody ($T_D \in [100, 600]\,\text{K}$) fitting.

## Input & Output Schema
- **Inputs:** Gaia sample table (`source_id`, `bp_rp`, `ebpminrp`, `teff`, `batch_id`, `role`) + AllWISE cross-match (`wise-crossmatch.csv`: `w1mpro`..`w4mpro`, errors, `ph_qual`, `cc_flags`, `wise_sep_arcsec`).
- **Outputs:** Standardized candidate table (`source_id`, `batch_id`, `role`, `method`, `significance`, `p_value`, `bh_q`, `fdr_pass`) plus `excess_w1_w3`, `excess_w1_w4`, `z_w1_w3`, `z_w1_w4`, `gamma_ir` ($L_{\text{IR}}/L_*$), and `t_dyson_k`.
