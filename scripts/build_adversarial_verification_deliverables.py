"""Build publication-grade adversarial verification figures, JSON summary, and markdown report
for 1961338872041630720 and 1866662369619375744 under interim-305786/adversarial-verification/.
"""

from __future__ import annotations

import json
import math
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search")
WORK = Path("/home/antigravity/interim-305786-work")
ADV = WORK / "adversarial_results"
OUT = REPO / "interim-305786" / "adversarial-verification"
PLOTS = OUT / "plots"
OUT.mkdir(parents=True, exist_ok=True)
PLOTS.mkdir(parents=True, exist_ok=True)

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pipeline.models import quiet_star_noise_floor
from scripts.run_acceleration_anomaly import _build_5p, _build_nuisance_matrix, _orthonormal_basis, _proj_2col_dchi2
from scripts.adversarial_bayesian_orbits import _kepler_design_cols


def make_candidate_figure(sid: int, bid: str, tb_jump: float, verdict_tag: str, best_kep_pars: tuple) -> Path:
    df_tr = pd.read_parquet(WORK / "batches" / bid / "processed" / "transits_clean.parquet")
    df = df_tr[(df_tr["source_id"] == sid) & df_tr["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
    b = json.loads((ADV / f"bayesian_summary_{sid}.json").read_text())
    p_arr = json.loads((ADV / f"bayesian_posteriors_{sid}.json").read_text())
    f = json.loads((ADV / f"artefact_forensics_{sid}.json").read_text())

    t = df["t_days"].to_numpy(float)
    dt = df["dt_yr"].to_numpy(float)
    w = df["w_al_mas"].to_numpy(float)
    sig_f = df["sigma_al_formal_mas"].to_numpy(float)
    psi_d = df["psi_deg"].to_numpy(float)
    psi_r = np.deg2rad(psi_d)
    s_p, c_p = np.sin(psi_r), np.cos(psi_r)
    pal = df["parallax_factor_al"].to_numpy(float)
    gates = df["gate_mode"].to_numpy(int)
    gcs = df["g_class"].to_numpy(int)
    sf_al, _ = quiet_star_noise_floor(float(np.nanmedian(df["g_mag"])))
    sig = np.maximum(sig_f, sf_al)
    sw = 1.0 / sig

    X5 = _build_5p(dt, psi_r, pal)
    U5, _ = _orthonormal_basis(X5 * sw[:, None])
    r5_mas = (w * sw - U5 @ (U5.T @ (w * sw))) * sig

    X0, _ = _build_nuisance_matrix(dt, psi_r, pal, gates, gcs, len(t))
    U0, _ = _orthonormal_basis(X0 * sw[:, None])
    r0_w = w * sw - U0 @ (U0.T @ (w * sw))
    r0_mas = r0_w * sig

    # Jump vector and projected temporal bins
    step = (t >= tb_jump).astype(float)
    H_j = np.column_stack([step * sw * s_p, step * sw * c_p])
    dc_j, th_j = _proj_2col_dchi2(H_j, U0, r0_w)
    dr_j = float(np.hypot(th_j[0], th_j[1]))
    u_ra, u_dec = th_j[0] / dr_j, th_j[1] / dr_j
    pf = u_ra * s_p + u_dec * c_p

    # Best high-e Keplerian model projected along the same direction
    P_k, e_k, tp_k = best_kep_pars
    phi0_k = ((tp_k - t[0]) / P_k) % 1.0
    Hk = _kepler_design_cols(t, s_p, c_p, P_k, e_k, phi0_k)
    Hp_k = (Hk * sw[:, None]) - U0 @ (U0.T @ (Hk * sw[:, None]))
    th_k = np.linalg.lstsq(Hp_k, r0_w, rcond=None)[0]
    w_kep_proj_res = (Hp_k @ th_k) * sig
    w_jump_proj_res = ((H_j - U0 @ (U0.T @ H_j)) @ th_j) * sig

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2))
    fig.suptitle(
        f"Adversarial Verification: Gaia DR4 {sid} ({bid}) — VERDICT: {verdict_tag}",
        fontsize=13, fontweight="bold", y=0.98,
    )

    # Panel 1: Binned AL offset along jump vector vs Jump & High-e Keplerian models
    ax = axes[0, 0]
    t_bins, y_obs, y_err, y_jm, y_km = [], [], [], [], []
    for b0 in np.arange(t[0], t[-1], 200.0):
        m = (t >= b0) & (t < b0 + 200.0)
        if np.sum(m) < 2:
            continue
        iv = 1.0 / (sig[m] ** 2)
        den = float(np.sum(iv * pf[m] ** 2))
        if den < 1e-6:
            continue
        t_bins.append(0.5 * (b0 + min(b0 + 200.0, t[-1])))
        y_obs.append(float(np.sum(iv * pf[m] * r0_mas[m]) / den))
        y_err.append(float(np.sqrt(1.0 / den)))
        y_jm.append(float(np.sum(iv * pf[m] * w_jump_proj_res[m]) / den))
        y_km.append(float(np.sum(iv * pf[m] * w_kep_proj_res[m]) / den))
    ax.errorbar(t_bins, y_obs, yerr=y_err, fmt="o", color="navy", ms=5, lw=1.2, label="Observed (200d bins)")
    ax.plot(t_bins, y_jm, "-s", color="crimson", ms=4, lw=1.4, label=f"Step Jump (dc={dc_j:.1f})")
    ax.plot(t_bins, y_km, "--^", color="darkorange", ms=4, lw=1.4, label=f"Kepler (P={P_k:.0f}d, e={e_k:.2f})")
    ax.axvline(tb_jump, color="crimson", ls=":", lw=1.1, alpha=0.7)
    ax.axhline(0, color="0.4", lw=0.7)
    ax.set_xlabel("Time since J2010.0 (days)")
    ax.set_ylabel("Projected AL residual along jump dir (mas)")
    ax.set_title("1. Temporal Profile: Jump vs Eccentric Kepler")
    ax.legend(fontsize=7.8, loc="best")

    # Panel 2: Pure-5p AL residual vs scan angle psi (pre vs post tb) -> exposes 1961 close-binary S-curve!
    ax = axes[0, 1]
    pre = t < tb_jump
    ax.scatter(psi_d[pre], r5_mas[pre], s=22, alpha=0.8, color="crimson", label=f"Pre-tb (n={int(pre.sum())})")
    ax.scatter(psi_d[~pre], r5_mas[~pre], s=18, alpha=0.65, color="steelblue", label=f"Post-tb (n={int((~pre).sum())})")
    ax.axhline(0, color="0.4", lw=0.7)
    ax.set_xlabel("Scan angle $\\psi$ (deg)")
    ax.set_ylabel("Pure-5p AL residual (mas)")
    ax.set_title("2. Pure-5p Residual vs Scan Angle $\\psi$")
    ax.legend(fontsize=8)

    # Panel 3: Harmonic order collapse scan (2..0psi through 2..12psi)
    ax = axes[0, 2]
    orders = [0, 2, 4, 6, 8, 10, 12]
    c0_reds, dcs = [], []
    for mk in orders:
        cols = [X5] + [fn(k * psi_r) for k in range(2, mk + 1) for fn in (np.cos, np.sin)]
        Xk = np.column_stack(cols)
        Uk, rk = _orthonormal_basis(Xk * sw[:, None])
        r_k = w * sw - Uk @ (Uk.T @ (w * sw))
        c0_k = float(np.sum(r_k ** 2))
        dc_k, _ = _proj_2col_dchi2(H_j, Uk, r_k)
        c0_reds.append(c0_k / max(len(t) - rk, 1))
        dcs.append(dc_k)
    ax2 = ax.twinx()
    l1 = ax.plot(orders, dcs, "-o", color="crimson", lw=1.8, label="$\\Delta\\chi^2_{\\rm jump}$")
    l2 = ax2.plot(orders, c0_reds, "--s", color="teal", lw=1.6, label="$\\chi^2_{\\rm red}(M_0)$")
    ax2.axhline(1.0, color="teal", ls=":", lw=0.9, alpha=0.7)
    ax.set_xlabel("Max static scan-angle harmonic order $k_{\\max}$")
    ax.set_ylabel("Step-jump $\\Delta\\chi^2$", color="crimson")
    ax2.set_ylabel("Baseline $\\chi^2_{\\rm red}$", color="teal")
    ax.set_title("3. Static Harmonic Collapse Test ($2\\psi$–$12\\psi$)")
    lns = l1 + l2
    ax.legend(lns, [l.get_label() for l in lns], fontsize=8, loc="upper right")

    # Panel 4: Bayesian Eccentricity & Period posterior (Kepler e in [0, 0.99], free jitter)
    ax = axes[1, 0]
    e_post = np.array(p_arr["kepler_jit"]["e"])
    ax.hist(e_post, bins=30, range=(0, 0.99), density=True, color="darkorange", alpha=0.78, edgecolor="k", lw=0.4)
    kj = b["models_free_jitter"]["kepler"]
    ax.axvline(0.95, color="crimson", ls="--", lw=1.1, label=f"P(e>0.95)={kj['frac_e_gt_0p95']:.2f}")
    ax.set_xlabel("Eccentricity $e$ (prior $U[0, 0.99]$)")
    ax.set_ylabel("Posterior density")
    ax.set_title(f"4. Keplerian $e$ Posterior (med={kj['ecc']['q50']:.3f}, P(e>0.9)={kj['frac_e_gt_0p90']:.2f})")
    ax.legend(fontsize=8)

    # Panel 5: Bayesian Evidence comparison (Delta ln Z vs Null, free jitter)
    ax = axes[1, 1]
    bf = b["bayes_factors_free_jitter"]
    m_order = ["null", "acc7", "jerk9", "kink", "kepler", "kep_kink", "kep_jump", "jump"]
    m_lbls = ["Null", "Acc7", "Jerk9", "Kink", "Kepler", "Kep+Kink", "Kep+Jump", "Jump"]
    vals = [bf[m]["lnB_vs_null"] for m in m_order]
    errs = [bf[m]["lnZ_err"] for m in m_order]
    cols_bar = ["0.6", "0.5", "0.5", "steelblue", "darkorange", "goldenrod", "indianred", "crimson"]
    y_pos = np.arange(len(m_order))
    ax.barh(y_pos, vals, xerr=errs, color=cols_bar, alpha=0.85, edgecolor="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(m_lbls, fontsize=8.5)
    ax.set_xlabel("$\\ln B = \\ln Z - \\ln Z_{\\rm null}$ (free jitter, $\\sigma_{\\rm lin}=0.5$ mas)")
    ax.set_title("5. Nested-Sampling Bayesian Evidences")

    # Panel 6: Per-AF CCD (AF1-AF9) & FoV-split jump vector consistency
    ax = axes[1, 2]
    afs = f["raw_ccd_and_fov"]["per_af_ccd_jump"]
    ras = [afs[f"AF{k}"]["dRA_mas"] for k in range(1, 10) if f"AF{k}" in afs]
    decs = [afs[f"AF{k}"]["dDec_mas"] for k in range(1, 10) if f"AF{k}" in afs]
    lbls_af = [f"AF{k}" for k in range(1, 10) if f"AF{k}" in afs]
    ax.scatter(ras, decs, s=45, color="steelblue", edgecolor="k", zorder=3, label="Individual AF1–AF9")
    for lx, ly, lb in zip(ras, decs, lbls_af):
        ax.annotate(lb, (lx, ly), xytext=(3, 3), textcoords="offset points", fontsize=7.5)
    ax.scatter([th_j[0]], [th_j[1]], s=110, marker="*", color="crimson", zorder=5, label=f"Combined ({dr_j:.3f} mas)")
    ax.axhline(0, color="0.5", lw=0.7, ls="--")
    ax.axvline(0, color="0.5", lw=0.7, ls="--")
    ax.set_xlabel("$\\Delta\\alpha^*$ (mas)")
    ax.set_ylabel("$\\Delta\\delta$ (mas)")
    ax.set_title("6. Per-CCD (AF1–AF9) Jump Vector Coherence")
    ax.legend(fontsize=8, loc="best")

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = PLOTS / f"adversarial_verify_{sid}.png"
    fig.savefig(out_p, dpi=140)
    plt.close(fig)
    return out_p


def main() -> None:
    p1 = make_candidate_figure(
        1961338872041630720, "batch-0590", 2221.29,
        "KILL (Close Binary / High-Order Scan-Angle IPD Systematic)",
        (1450.0, 0.972, 2177.2),
    )
    p2 = make_candidate_figure(
        1866662369619375744, "batch-0554", 2415.87,
        "KILL (Eccentric Binary Degeneracy + 42k Look-Elsewhere / Occam FP)",
        (1263.1, 0.990, 2412.7),
    )
    print("Saved plots:", p1, p2)

    # Copy compact JSON summaries into repo deliverables folder
    for fn in [
        "bayesian_summary_1961338872041630720.json",
        "bayesian_summary_1866662369619375744.json",
        "artefact_forensics_1961338872041630720.json",
        "artefact_forensics_1866662369619375744.json",
        "archives_audit_1961338872041630720.json",
        "archives_audit_1866662369619375744.json",
        "matched_prior_and_binary_confusion.json",
    ]:
        src = ADV / fn
        if src.exists():
            shutil.copy2(src, OUT / fn)

    # Build master adversarial summary JSON
    verdict_summary = {
        "date_utc": "2026-12-25",
        "disclaimer": "Candidate language only. No technosignature, artificial-acceleration, or planet claim. Nothing published, posted, or emailed.",
        "n_candidates_tested": 2,
        "n_surviving_candidates": 0,
        "n_killed": 2,
        "candidates": {
            "1961338872041630720": {
                "verdict": "KILL",
                "kill_category": "Partially resolved close binary / unmodeled high-order IPD scan-angle systematic (7psi-12psi)",
                "decisive_numbers": {
                    "pure_5p_chi2_0": 489.65,
                    "pure_5p_chi2_red": 4.619,
                    "pure_5p_dchi2_jump": 229.77,
                    "m0_2to6psi_dchi2_jump": 63.33,
                    "m0_2to8psi_dchi2_jump": 30.78,
                    "m0_2to10psi_dchi2_jump": 13.25,
                    "m0_2to12psi_chi2_0": 85.68,
                    "m0_2to12psi_chi2_red": 1.020,
                    "m0_2to12psi_dchi2_jump": 4.39,
                    "m0_2to12psi_snr_f": 0.73,
                    "synthetic_real_jump_under_2to12psi_median_dchi2": 17.77,
                    "ipd_gof_harmonic_amplitude_dr4": 0.2666,
                    "ipd_gof_harmonic_amplitude_dr3": 0.0235,
                    "ipd_gof_harmonic_phase_deg": 44.01,
                    "astro_scanangle_sig35": 11.93,
                    "phot_g_scanangle_sig24": 7.87,
                    "phot_g_corr_ipd": -0.5275,
                    "has_residual_image": True,
                    "rv_nb_deblended_transits": "15/51",
                    "dr4_minus_dr3_dpm_sigma": 5.92,
                    "dr4_minus_dr2_dpm_sigma": 4.25,
                    "visit_wild_bootstrap_50k_f_global_42k_p": 1.0,
                    "bayesian_no_harmonics_lnB_kep_minus_jump": 1.50,
                    "bayesian_2to6psi_kepler_frac_e_gt_0p95": 0.6629,
                },
            },
            "1866662369619375744": {
                "verdict": "KILL",
                "kill_category": "Ordinary eccentric Keplerian binary degeneracy + failure of 42,281-star population look-elsewhere significance",
                "decisive_numbers": {
                    "m0_2to6psi_chi2_0": 116.25,
                    "m0_2to6psi_chi2_red": 1.118,
                    "inter_visit_jump_dchi2": 33.71,
                    "inter_visit_jump_chi2_after": 82.54,
                    "kepler_e0p50_dchi2": 32.51,
                    "kepler_e0p80_P1298d_dchi2": 36.05,
                    "kepler_e0p90_P1275d_dchi2": 36.67,
                    "kepler_e0p95_P1269d_dchi2": 37.33,
                    "kepler_e0p99_P1263d_dchi2": 37.92,
                    "kepler_e0p99_chi2_after": 78.32,
                    "post_kepler_jump_snr": 0.725,
                    "synthetic_true_e0p95_binary_lnB_jump_minus_kep_3trials": [7.82, 5.37, 1.31],
                    "white_noise_50k_M_eff": 12.74,
                    "white_noise_single_star_lee_p": 6.10e-7,
                    "white_noise_42281_star_global_p": 0.0255,
                    "visit_wild_bootstrap_300k_dc_global_42k_p": 0.7047,
                    "visit_wild_bootstrap_300k_f_global_42k_p": 1.0,
                    "leave_2_visits_out_dchi2": 18.63,
                    "leave_2_visits_out_chi2_0_red": 0.9816,
                    "gaia_dr4_astrometric_gof_al": 0.655,
                    "gaia_dr4_ruwe": 1.014,
                    "gaia_dr4_aen_mas": 0.0,
                    "dr4_minus_dr3_dpm_sigma": 2.03,
                    "dr4_minus_dr2_dpm_sigma": 1.61,
                    "neighbor_3p23_ruled_out": True,
                },
            },
        },
    }
    (OUT / "adversarial_verdicts_summary.json").write_text(json.dumps(verdict_summary, indent=2) + "\n", encoding="utf-8")
    print("Wrote adversarial_verdicts_summary.json")


if __name__ == "__main__":
    main()
