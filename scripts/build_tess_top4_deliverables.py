"""Build the per-star TESS verification CSV table and copy JSON/plots into
interim-33500/followup-33/tess-top4/.
"""

from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

WORK_DIR = Path("/home/antigravity/interim-33500-work/tess-top4")
REPO_OUT = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search/interim-33500/followup-33/tess-top4")
REPO_OUT.mkdir(parents=True, exist_ok=True)
(REPO_OUT / "plots").mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tess_top4_analysis import TARGETS, _load_qlp_sectors


def _lov_and_gaia_phase(df: pd.DataFrame, ev: Dict, gaia_first_dip_btjd: float):
    p = ev["period_d"]
    t0 = ev["t0_btjd"]
    dur_d = ev["dur_hr"] / 24.0
    t = df["time"].to_numpy(float)
    f = df["flux"].to_numpy(float)
    fe = df["flux_err"].to_numpy(float)
    ep_f = (t - t0) / p
    ep_i = np.round(ep_f).astype(int)
    in_tr = np.abs((ep_f - ep_i) * p) <= 0.5 * dur_d
    tr_list = []
    for e in np.unique(ep_i[in_tr]):
        m = in_tr & (ep_i == e)
        if np.sum(m) < 2:
            continue
        w = 1.0 / (fe[m] ** 2)
        dep_ppm = (1.0 - np.sum(w * f[m]) / np.sum(w)) * 1e6
        tr_list.append((round(float(np.median(t[m])), 2), dep_ppm))
    if len(tr_list) >= 2:
        deepest_t = max(tr_list, key=lambda x: x[1])[0]
        m_lov = in_tr & (np.abs(t - deepest_t) > 0.5)
        w_lov = 1.0 / (fe[m_lov] ** 2)
        lov_dep = (1.0 - np.sum(w_lov * f[m_lov]) / np.sum(w_lov)) * 1e6
        lov_err = (1.0 / math.sqrt(np.sum(w_lov))) * 1e6
        lov_snr = lov_dep / lov_err
    else:
        lov_dep, lov_snr = np.nan, 0.0
    gaia_ph_off = (((gaia_first_dip_btjd - t0) / p + 0.5) % 1.0) - 0.5
    return (None if not np.isfinite(lov_dep) else round(lov_dep, 0), round(lov_snr, 2), round(gaia_ph_off, 3))


VERDICTS: Dict[int, Dict[str, str]] = {
    57827306532537472: {
        "classification": "refuted (no transit at Gaia ephemeris)",
        "period_needs_refining": "No (no repeating astrophysical transit found at Gaia P, local window, or 0.5–30 d blind BLS)",
        "blind_bls_verdict": "Systematic artefact (Sector 71 scattered-light ramp at BTJD 3236/3249; LAG/SML=2.44x, Cent=34.2σ; S70 flat)",
        "summary_note": (
            "10 Gaia transit windows covered across 4 QLP sectors (42,43,70,71; Sector 44 has no MAST QLP/SPOC product). "
            "Expected 8,160 ppm (19.6σ); measured -446±416 ppm (SNR=-1.07, 3σ UL=1,248 ppm, 6.5x below Gaia). "
            "Local (±0.06d) & blind peaks both grow >2x in large aperture (LAG>OPT>SML) and trace Sector 71 scattered light."
        ),
    },
    206354108918011776: {
        "classification": "refuted (no transit at Gaia ephemeris)",
        "period_needs_refining": "No (no repeating astrophysical transit found at Gaia P, local window, or 0.5–30 d blind BLS)",
        "blind_bls_verdict": "Systematic artefact (S59/S73 orbit-edge ramps at BTJD 2912.5/3290.0; LAG/SML=1.74x, Cent=50.7σ, n_tr=2)",
        "summary_note": (
            "34 Gaia transit windows covered across 4 QLP sectors (19,59,73,86; T=11.91, 1-hr CDPP=734 ppm). "
            "Expected 4,964 ppm (68.0σ); measured -20±73 ppm (SNR=-0.27, 3σ UL=218 ppm, 22.8x below Gaia). "
            "Local peak (2.019d, 462 ppm) is 11x shallower than Gaia with LAG/SML=2.07x and Cent=5.1σ; S19 is completely flat."
        ),
    },
    116035452104873472: {
        "classification": "refuted (no transit at Gaia ephemeris)",
        "period_needs_refining": "No (no repeating astrophysical transit found at Gaia P, local window, or 0.5–30 d blind BLS)",
        "blind_bls_verdict": "Systematic artefact (bipolar down-then-up ringing from S70/S85 scattered light at BTJD 3232.5/3624.1; LAG/SML=2.30x, O/E=4.5σ, Cent=6.2σ)",
        "summary_note": (
            "11 Gaia transit windows covered across all 8 QLP sectors (18,42,43,44,58,70,71,85). "
            "Expected 5,751 ppm (18.3σ); measured -158±314 ppm (SNR=-0.50, 3σ UL=942 ppm, 6.1x below Gaia). "
            "All local/divisor/blind peaks stem from a single Sector 70/71 scattered-light drop at BTJD 3232.5 shared with TIC 25911027."
        ),
    },
    70416302354371712: {
        "classification": "refuted (no transit at Gaia ephemeris)",
        "period_needs_refining": "No (no repeating astrophysical transit found at Gaia P, local window, or 0.5–30 d blind BLS)",
        "blind_bls_verdict": "Systematic artefact (S42/S71 orbit-edge gap drop at BTJD 2455.2/3246.0; LAG/SML=1.84x, Cent=19.3σ, n_tr=2)",
        "summary_note": (
            "9 Gaia transit windows covered across all 5 QLP sectors (18,42,43,44,71). "
            "Expected 5,517 ppm (10.8σ); measured -1,760±509 ppm (SNR=-3.46, zero dip, 3σ UL=1,528 ppm, 3.6x below Gaia). "
            "Local/blind peaks grow ~1.85x in large aperture and stem from Sector 71 scattered light (BTJD 3246.0)."
        ),
    },
}


def main() -> None:
    manifest = json.loads((WORK_DIR / "manifest.json").read_text())
    results = json.loads((WORK_DIR / "tess_top4_results.json").read_text())

    rows: List[Dict] = []
    for cfg, r in zip(TARGETS, results):
        sid = cfg["source_id"]
        df, _ = _load_qlp_sectors(manifest[str(sid)]["files"], detrend_win_d=0.75 if cfg["gaia_p"] < 4.0 else 1.2)
        lov_loc_dep, lov_loc_snr, ph_loc = _lov_and_gaia_phase(df, r["local_gaia_window"], cfg["gaia_first_dip_btjd"])
        lov_bl_dep, lov_bl_snr, ph_bl = _lov_and_gaia_phase(df, r["blind_bls"], cfg["gaia_first_dip_btjd"])

        eg = r["exact_gaia"]
        lg = r["local_gaia_window"]
        bl = r["blind_bls"]
        v = VERDICTS[sid]

        lag_sml_bl = (
            round(bl["lag_depth_ppm"] / bl["sml_depth_ppm"], 2)
            if (bl.get("lag_depth_ppm") and bl.get("sml_depth_ppm") and bl["sml_depth_ppm"] > 0)
            else None
        )
        lag_sml_loc = (
            round(lg["lag_depth_ppm"] / lg["sml_depth_ppm"], 2)
            if (lg.get("lag_depth_ppm") and lg.get("sml_depth_ppm") and lg["sml_depth_ppm"] > 0)
            else None
        )

        rows.append({
            "rank_followup33": TARGETS.index(cfg) + 1,
            "source_id": sid,
            "tic_id": r["tic"],
            "toi_status": r["toi_status"],
            "classification": v["classification"],
            "period_needs_refining": v["period_needs_refining"],
            "tmag": r["tmag"],
            "dilution_factor": r["dilution_factor"],
            "gaia_nb_21arcsec": r["gaia_nb_21arcsec"],
            "tess_sectors_analyzed": r["sectors_analyzed"],
            "n_sectors": r["n_sectors"],
            "n_cadences_clean": r["n_cadences_clean"],
            "median_cdpp_1hr_ppm": r["median_cdpp_1hr_ppm"],
            "gaia_period_d": r["gaia_period_d"],
            "gaia_t0_btjd": r["gaia_t0_btjd"],
            "gaia_dur_hr": r["gaia_dur_hr"],
            "gaia_depth_ppm": r["gaia_depth_ppm"],
            "expected_tess_depth_ppm": r["expected_tess_depth_ppm"],
            "expected_tess_snr_sigma": r["expected_tess_snr_at_gaia"],
            "exact_gaia_n_transits": eg["n_transits_covered"],
            "exact_gaia_depth_ppm": eg["depth_ppm"],
            "exact_gaia_err_ppm": eg["depth_err_ppm"],
            "exact_gaia_snr": eg["snr"],
            "exact_gaia_3sig_ul_ppm": eg["ul_3sig_ppm"],
            "exact_gaia_odd_even_sigma": eg["odd_even_diff_sigma"],
            "exact_gaia_sec_depth_ppm": eg["sec_depth_ppm"],
            "exact_gaia_sec_snr": eg["sec_snr"],
            "exact_gaia_centroid_sigma": eg["centroid_shift_sigma"],
            "local_window_period_d": lg["period_d"],
            "local_window_depth_ppm": lg["depth_ppm"],
            "local_window_snr": lg["snr"],
            "local_window_lov_snr": lov_loc_snr,
            "local_window_lag_to_sml": lag_sml_loc,
            "local_window_centroid_sigma": lg["centroid_shift_sigma"],
            "blind_bls_period_d": bl["period_d"],
            "blind_bls_dur_hr": bl["dur_hr"],
            "blind_bls_depth_ppm": bl["depth_ppm"],
            "blind_bls_snr": bl["snr"],
            "blind_bls_sde": bl["sde"],
            "blind_bls_n_transits": bl["n_transits_covered"],
            "blind_bls_odd_even_sigma": bl["odd_even_diff_sigma"],
            "blind_bls_sec_snr": bl["sec_snr"],
            "blind_bls_lag_to_sml": lag_sml_bl,
            "blind_bls_centroid_sigma": bl["centroid_shift_sigma"],
            "blind_bls_verdict": v["blind_bls_verdict"],
            "summary_note": v["summary_note"],
            "plot_file": r["plot_file"],
        })

    df_out = pd.DataFrame(rows)
    df_out.to_csv(REPO_OUT / "tess_top4_table.csv", index=False)
    df_out.to_csv(WORK_DIR / "tess_top4_table.csv", index=False)
    shutil.copy2(WORK_DIR / "tess_top4_results.json", REPO_OUT / "tess_top4_results.json")
    for p in (WORK_DIR / "plots").glob("*.png"):
        shutil.copy2(p, REPO_OUT / "plots" / p.name)

    print(df_out[["rank_followup33", "source_id", "tic_id", "classification", "expected_tess_snr_sigma", "exact_gaia_depth_ppm", "exact_gaia_3sig_ul_ppm"]].to_string(index=False))


if __name__ == "__main__":
    main()
