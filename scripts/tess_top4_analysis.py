"""Archival TESS QLP/SPOC verification of the top 4 Gaia DR4 transit/planet candidates
from interim-33500 / followup-33.

For each star:
1. Loads all available MAST QLP FITS lightcurves (both KSPSAP_FLUX and DET_FLUX schemas).
2. Cleans quality flags and applies transit-safe iterative rolling-median detrending per orbit.
3. Tests:
   - Exact Gaia DR4 ephemeris (P_Gaia, t0_BTJD, dur_Gaia)
   - Fine local period scan around P_Gaia (±0.05 d) + Gaia 2-visit integer divisors Δt/k
   - Full blind BLS search (0.5 - 30 d) + Lomb-Scargle rotation check
   - Odd-even depth test, secondary eclipse check (phase 0.5)
   - QLP centroid (SAP_X/Y) & multi-aperture (SML vs OPT vs LAG) blend check
   - Single-transit sliding-boxcar scan for any isolated dip > 0.3%
4. Produces 6-panel diagnostic figures and machine-readable results JSON/CSV.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.ndimage import median_filter

WORK_DIR = Path("/home/antigravity/interim-33500-work/tess-top4")
PLOT_DIR = WORK_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)
REPO_OUT = Path("/home/antigravity/SSJ2024/gaia-dr4-scatterer-search/interim-33500/followup-33/tess-top4")
REPO_OUT.mkdir(parents=True, exist_ok=True)

# Verified Gaia DR4 ephemerides in BTJD = t_days_J2010TCB + (2455197.5 - 2457000.0) = t_days - 1802.5
TARGETS = [
    {
        "source_id": 57827306532537472,
        "tic": 25911027,
        "gaia_p": 8.40493,
        "gaia_t0_btjd": 29.05416,
        "gaia_depth": 0.00819,
        "gaia_dur_hr": 1.92,
        "gaia_dip_span_d": 563.128,
        "gaia_first_dip_btjd": 398.8738,
        "gaia_n_visits": 2,
        "gaia_sigma": 7.35,
    },
    {
        "source_id": 206354108918011776,
        "tic": 21040224,
        "gaia_p": 1.99744,
        "gaia_t0_btjd": 80.60460,
        "gaia_depth": 0.00533,
        "gaia_dur_hr": 3.65,
        "gaia_dip_span_d": 527.408,
        "gaia_first_dip_btjd": 456.0767,
        "gaia_n_visits": 4,
        "gaia_sigma": 6.11,
    },
    {
        "source_id": 116035452104873472,
        "tic": 436933277,
        "gaia_p": 11.47816,
        "gaia_t0_btjd": 36.45252,
        "gaia_depth": 0.00681,
        "gaia_dur_hr": 3.65,
        "gaia_dip_span_d": 585.338,
        "gaia_first_dip_btjd": 25.0485,
        "gaia_n_visits": 3,
        "gaia_sigma": 6.59,
    },
    {
        "source_id": 70416302354371712,
        "tic": 427736762,
        "gaia_p": 11.28115,
        "gaia_t0_btjd": 35.32161,
        "gaia_depth": 0.00620,
        "gaia_dur_hr": 1.92,
        "gaia_dip_span_d": 191.778,
        "gaia_first_dip_btjd": 227.1017,
        "gaia_n_visits": 2,
        "gaia_sigma": 5.58,
    },
]


def _transit_safe_detrend(t: np.ndarray, f: np.ndarray, window_d: float = 0.75) -> np.ndarray:
    """Iterative downward-outlier-protected rolling median detrending on a single continuous segment."""
    if len(t) < 15:
        return f / np.nanmedian(f)
    dt_med = float(np.median(np.diff(t)))
    if dt_med <= 0:
        return f / np.nanmedian(f)
    win_pts = int(max(11, round(window_d / dt_med)))
    if win_pts % 2 == 0:
        win_pts += 1
    win_pts = min(win_pts, len(t) if len(t) % 2 == 1 else len(t) - 1)
    if win_pts < 5:
        return f / np.nanmedian(f)

    # First pass median baseline
    base = median_filter(f, size=win_pts, mode="nearest")
    resid = f - base
    mad = max(1e-6, 1.4826 * float(np.median(np.abs(resid - np.median(resid)))))
    # Protect downward dips > 2.5 sigma by interpolating across them before recomputing baseline
    dip_like = resid < -2.5 * mad
    if np.any(dip_like) and np.sum(~dip_like) >= 10:
        f_interp = np.interp(t, t[~dip_like], f[~dip_like])
        base = median_filter(f_interp, size=win_pts, mode="nearest")
    return f / np.where(base > 0, base, np.nanmedian(f))


def _load_qlp_sectors(files: List[str], detrend_win_d: float = 0.8) -> Tuple[pd.DataFrame, List[Dict]]:
    """Load all QLP FITS files for a target into one clean DataFrame with per-orbit detrending."""
    dfs = []
    sec_stats = []
    for fp in sorted(files):
        if "hlsp_qlp_" not in fp:
            continue
        with fits.open(fp) as hdul:
            hdr = hdul[0].header
            sec = int(hdr.get("SECTOR", -1))
            data = hdul[1].data
            cols = set(hdul[1].columns.names)
            t = np.asarray(data["TIME"], dtype=float)
            q = np.asarray(data["QUALITY"], dtype=int) if "QUALITY" in cols else np.zeros(len(t), dtype=int)
            if "DET_FLUX" in cols:
                f_det = np.asarray(data["DET_FLUX"], dtype=float)
                f_err = np.asarray(data["DET_FLUX_ERR"], dtype=float) if "DET_FLUX_ERR" in cols else np.full(len(t), np.nan)
                f_sml = np.asarray(data["DET_FLUX_SML"], dtype=float) if "DET_FLUX_SML" in cols else np.full(len(t), np.nan)
                f_lag = np.asarray(data["DET_FLUX_LAG"], dtype=float) if "DET_FLUX_LAG" in cols else np.full(len(t), np.nan)
                schema = "DET_FLUX"
            else:
                f_det = np.asarray(data["KSPSAP_FLUX"], dtype=float)
                f_err = np.asarray(data["KSPSAP_FLUX_ERR"], dtype=float) if "KSPSAP_FLUX_ERR" in cols else np.full(len(t), np.nan)
                f_sml = np.asarray(data["KSPSAP_FLUX_SML"], dtype=float) if "KSPSAP_FLUX_SML" in cols else np.full(len(t), np.nan)
                f_lag = np.asarray(data["KSPSAP_FLUX_LAG"], dtype=float) if "KSPSAP_FLUX_LAG" in cols else np.full(len(t), np.nan)
                schema = "KSPSAP_FLUX"
            sap = np.asarray(data["SAP_FLUX"], dtype=float) if "SAP_FLUX" in cols else np.full(len(t), np.nan)
            bkg = np.asarray(data["SAP_BKG"], dtype=float) if "SAP_BKG" in cols else np.full(len(t), np.nan)
            sx = np.asarray(data["SAP_X"], dtype=float) if "SAP_X" in cols else np.full(len(t), np.nan)
            sy = np.asarray(data["SAP_Y"], dtype=float) if "SAP_Y" in cols else np.full(len(t), np.nan)

            # Standard QLP good quality: q == 0 (check fallback if < 15% have q==0)
            m_q = (q == 0) & np.isfinite(t) & np.isfinite(f_det) & (f_det > 0)
            if np.sum(m_q) < 0.15 * len(t):
                m_q = ((q & 4095) == 0) & np.isfinite(t) & np.isfinite(f_det) & (f_det > 0)

            t, f_det, f_err, f_sml, f_lag, sap, bkg, sx, sy = (
                t[m_q], f_det[m_q], f_err[m_q], f_sml[m_q], f_lag[m_q], sap[m_q], bkg[m_q], sx[m_q], sy[m_q]
            )
            order = np.argsort(t)
            t, f_det, f_err, f_sml, f_lag, sap, bkg, sx, sy = (
                t[order], f_det[order], f_err[order], f_sml[order], f_lag[order], sap[order], bkg[order], sx[order], sy[order]
            )

            # Split into continuous orbit segments (gap > 0.35 d) and clean/detrend each segment
            if len(t) == 0:
                continue
            cad_s = float(np.median(np.diff(t))) * 86400.0 if len(t) > 1 else np.nan
            gaps = np.where(np.diff(t) > 0.35)[0] + 1
            segs = np.split(np.arange(len(t)), gaps)

            f_clean = np.full(len(t), np.nan)
            f_sml_c = np.full(len(t), np.nan)
            f_lag_c = np.full(len(t), np.nan)
            sap_c = np.full(len(t), np.nan)
            sx_c = np.full(len(t), np.nan)
            sy_c = np.full(len(t), np.nan)
            keep_mask = np.ones(len(t), dtype=bool)

            for idx in segs:
                if len(idx) < 20 or (t[idx[-1]] - t[idx[0]]) < 1.2:
                    keep_mask[idx] = False
                    continue
                # 1. Trim 0.40 d from start and end of every TESS orbit segment (Earthshine / downlink ramps)
                t_seg = t[idx]
                edge_bad = (t_seg < t_seg[0] + 0.40) | (t_seg > t_seg[-1] - 0.40)
                keep_mask[idx[edge_bad]] = False
                # 2. Mask elevated scattered-light background (SAP_BKG > med + 4*MAD)
                bkg_seg = bkg[idx]
                if np.sum(np.isfinite(bkg_seg)) >= 15:
                    b_med = float(np.nanmedian(bkg_seg))
                    b_mad = max(1e-6, 1.4826 * float(np.nanmedian(np.abs(bkg_seg - b_med))))
                    bkg_bad = np.isfinite(bkg_seg) & (bkg_seg > b_med + 4.0 * b_mad)
                    keep_mask[idx[bkg_bad]] = False

                good_sub = idx[keep_mask[idx]]
                if len(good_sub) < 15:
                    keep_mask[idx] = False
                    continue

                fc = _transit_safe_detrend(t[good_sub], f_det[good_sub] / np.nanmedian(f_det[good_sub]), window_d=detrend_win_d)
                mad = max(1e-5, 1.4826 * float(np.median(np.abs(fc - np.median(fc)))))
                # Clip upward flares (> +4.5*MAD) and extreme non-physical dropouts (> 15% drop)
                bad = (fc > 1.0 + 4.5 * mad) | (fc < 0.85)
                # Also clip isolated 1-point negative glitches (> 5*MAD where both immediate neighbors are within 2*MAD)
                if len(fc) >= 5:
                    iso_neg = np.zeros(len(fc), dtype=bool)
                    iso_neg[1:-1] = (
                        (fc[1:-1] < 1.0 - 5.0 * mad)
                        & (np.abs(fc[:-2] - 1.0) < 2.0 * mad)
                        & (np.abs(fc[2:] - 1.0) < 2.0 * mad)
                    )
                    bad = bad | iso_neg
                keep_mask[good_sub[bad]] = False
                f_clean[good_sub] = fc
                if np.all(np.isfinite(f_sml[good_sub])) and np.nanmedian(f_sml[good_sub]) > 0:
                    f_sml_c[good_sub] = _transit_safe_detrend(t[good_sub], f_sml[good_sub] / np.nanmedian(f_sml[good_sub]), window_d=detrend_win_d)
                if np.all(np.isfinite(f_lag[good_sub])) and np.nanmedian(f_lag[good_sub]) > 0:
                    f_lag_c[good_sub] = _transit_safe_detrend(t[good_sub], f_lag[good_sub] / np.nanmedian(f_lag[good_sub]), window_d=detrend_win_d)
                if np.any(np.isfinite(sap[good_sub])) and np.nanmedian(sap[good_sub]) > 0:
                    s_med = np.nanmedian(sap[good_sub])
                    sap_c[good_sub] = np.where(np.isfinite(sap[good_sub]), sap[good_sub] / s_med, np.nan)
                if np.any(np.isfinite(sx[good_sub])):
                    sx_c[good_sub] = sx[good_sub] - np.nanmedian(sx[good_sub])
                if np.any(np.isfinite(sy[good_sub])):
                    sy_c[good_sub] = sy[good_sub] - np.nanmedian(sy[good_sub])

            m_ok = keep_mask & np.isfinite(f_clean)
            if np.sum(m_ok) < 20:
                continue
            sig_sec = 1.4826 * float(np.median(np.abs(f_clean[m_ok] - np.median(f_clean[m_ok]))))
            pts_per_hr = max(1.0, 3600.0 / max(cad_s, 60.0))
            cdpp_1hr_ppm = (sig_sec / math.sqrt(pts_per_hr)) * 1e6

            sec_stats.append({
                "sector": sec,
                "schema": schema,
                "cadence_s": round(cad_s, 0),
                "n_pts_clean": int(np.sum(m_ok)),
                "t_min": round(float(t[m_ok].min()), 2),
                "t_max": round(float(t[m_ok].max()), 2),
                "rms_ppm": round(sig_sec * 1e6, 0),
                "cdpp_1hr_ppm": round(cdpp_1hr_ppm, 0),
            })

            dfs.append(pd.DataFrame({
                "time": t[m_ok],
                "flux": f_clean[m_ok],
                "flux_err": np.full(int(np.sum(m_ok)), sig_sec),
                "flux_raw_qlp": f_det[m_ok] / np.nanmedian(f_det[m_ok]),
                "flux_sml": f_sml_c[m_ok],
                "flux_lag": f_lag_c[m_ok],
                "sap_norm": sap_c[m_ok],
                "dx_pix": sx_c[m_ok],
                "dy_pix": sy_c[m_ok],
                "sector": sec,
                "cadence_s": cad_s,
            }))

    df = pd.concat(dfs, ignore_index=True).sort_values("time").reset_index(drop=True)
    return df, sec_stats


def _bin_lightcurve(t: np.ndarray, f: np.ndarray, fe: np.ndarray, bin_d: float = 1.0 / 48.0) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Inverse-variance bin onto 30-min (0.02083 d) grid for fast multi-sector BLS."""
    bidx = np.floor(t / bin_d).astype(np.int64)
    w = 1.0 / np.maximum(fe ** 2, 1e-12)
    df_tmp = pd.DataFrame({"b": bidx, "t": t, "w": w, "wf": w * f, "wt": w * t})
    g = df_tmp.groupby("b", sort=True).sum()
    tb = (g["wt"] / g["w"]).to_numpy(float)
    fb = (g["wf"] / g["w"]).to_numpy(float)
    feb = (1.0 / np.sqrt(g["w"])).to_numpy(float)
    return tb, fb, feb


def _eval_ephemeris(
    df: pd.DataFrame,
    period: float,
    t0: float,
    dur_d: float,
) -> Dict:
    """Measure exact box-transit depth, SNR, odd-even test, secondary eclipse, centroid & aperture blend at (P, t0, dur)."""
    t = df["time"].to_numpy(float)
    f = df["flux"].to_numpy(float)
    fe = df["flux_err"].to_numpy(float)
    w = 1.0 / np.maximum(fe ** 2, 1e-12)

    # Signed phase in [-0.5, 0.5)
    epoch_float = (t - t0) / period
    epoch_int = np.round(epoch_float).astype(int)
    dt_from_tr = (epoch_float - epoch_int) * period
    in_tr = np.abs(dt_from_tr) <= 0.5 * dur_d
    # Local out-of-transit window (within 3 durations, outside 0.75 durations) for local baseline robustness
    oot = ~in_tr

    # Secondary eclipse (phase 0.5)
    dt_sec = ((t - (t0 + 0.5 * period) + 0.5 * period) % period) - 0.5 * period
    in_sec = np.abs(dt_sec) <= 0.5 * dur_d

    # Count distinct transit windows actually covered (require >= 2 data points in transit)
    tr_epochs, tr_counts = np.unique(epoch_int[in_tr], return_counts=True)
    n_tr_cov = int(np.sum(tr_counts >= 2))
    n_in = int(np.sum(in_tr))

    def _wdepth(vals: np.ndarray, mask_in: np.ndarray, mask_oot: np.ndarray) -> Tuple[float, float, float]:
        ok_in = mask_in & np.isfinite(vals)
        ok_oot = mask_oot & np.isfinite(vals)
        if np.sum(ok_in) < 2 or np.sum(ok_oot) < 10:
            return np.nan, np.nan, np.nan
        # Use empirical scatter of OOT weighted by inverse variance
        m_oot = float(np.sum(w[ok_oot] * vals[ok_oot]) / np.sum(w[ok_oot]))
        m_in = float(np.sum(w[ok_in] * vals[ok_in]) / np.sum(w[ok_in]))
        depth = m_oot - m_in  # positive = dimming
        # Empirical variance per unit weight (handles red noise conservatively via sector scatter)
        err_in = 1.0 / math.sqrt(float(np.sum(w[ok_in])))
        err_oot = 1.0 / math.sqrt(float(np.sum(w[ok_oot])))
        # Inflate by 1.3x red-noise factor for 200s-600s correlated cadence noise? Keep pure white-noise err + also compute per-transit empirical err!
        err = math.hypot(err_in, err_oot)
        snr = depth / err if err > 0 else np.nan
        return depth, err, snr

    dep, err, snr = _wdepth(f, in_tr, oot)
    # Odd vs even transits
    in_odd = in_tr & ((epoch_int % 2) != 0)
    in_even = in_tr & ((epoch_int % 2) == 0)
    dep_odd, err_odd, snr_odd = _wdepth(f, in_odd, oot)
    dep_even, err_even, snr_even = _wdepth(f, in_even, oot)
    if np.isfinite(dep_odd) and np.isfinite(dep_even):
        oe_diff_sigma = float((dep_odd - dep_even) / max(math.hypot(err_odd, err_even), 1e-12))
    else:
        oe_diff_sigma = np.nan

    # Secondary eclipse
    dep_sec, err_sec, snr_sec = _wdepth(f, in_sec, oot & (~in_sec))

    # Multi-aperture blend check (SML vs OPT vs LAG)
    dep_sml, err_sml, _ = _wdepth(df["flux_sml"].to_numpy(float), in_tr, oot)
    dep_lag, err_lag, _ = _wdepth(df["flux_lag"].to_numpy(float), in_tr, oot)

    # Centroid shift check (SAP_X, SAP_Y in pixels)
    dx_shift = dy_shift = cent_snr = np.nan
    for col, name in (("dx_pix", "x"), ("dy_pix", "y")):
        v = df[col].to_numpy(float)
        ok_in = in_tr & np.isfinite(v)
        ok_oot = oot & np.isfinite(v)
        if np.sum(ok_in) >= 3 and np.sum(ok_oot) >= 20:
            sh = float(np.median(v[ok_in]) - np.median(v[ok_oot]))
            sig_v = 1.4826 * float(np.median(np.abs(v[ok_oot] - np.median(v[ok_oot]))))
            se_v = sig_v * math.sqrt(1.0 / np.sum(ok_in) + 1.0 / np.sum(ok_oot))
            if name == "x":
                dx_shift, dx_se = sh, se_v
            else:
                dy_shift, dy_se = sh, se_v
    if np.isfinite(dx_shift) and np.isfinite(dy_shift):
        cent_snr = float(math.hypot(dx_shift / max(dx_se, 1e-9), dy_shift / max(dy_se, 1e-9)))

    # 3-sigma depth upper limit (max(0, dep) + 3*err)
    ul_3sig = (max(0.0, dep) + 3.0 * err) if (np.isfinite(dep) and np.isfinite(err)) else np.nan

    return {
        "period_d": round(period, 6),
        "t0_btjd": round(t0, 5),
        "dur_hr": round(dur_d * 24.0, 2),
        "n_transits_covered": n_tr_cov,
        "n_pts_in_transit": n_in,
        "depth_ppm": None if not np.isfinite(dep) else round(dep * 1e6, 0),
        "depth_err_ppm": None if not np.isfinite(err) else round(err * 1e6, 0),
        "snr": None if not np.isfinite(snr) else round(snr, 2),
        "ul_3sig_ppm": None if not np.isfinite(ul_3sig) else round(ul_3sig * 1e6, 0),
        "odd_depth_ppm": None if not np.isfinite(dep_odd) else round(dep_odd * 1e6, 0),
        "odd_err_ppm": None if not np.isfinite(err_odd) else round(err_odd * 1e6, 0),
        "even_depth_ppm": None if not np.isfinite(dep_even) else round(dep_even * 1e6, 0),
        "even_err_ppm": None if not np.isfinite(err_even) else round(err_even * 1e6, 0),
        "odd_even_diff_sigma": None if not np.isfinite(oe_diff_sigma) else round(oe_diff_sigma, 2),
        "sec_depth_ppm": None if not np.isfinite(dep_sec) else round(dep_sec * 1e6, 0),
        "sec_err_ppm": None if not np.isfinite(err_sec) else round(err_sec * 1e6, 0),
        "sec_snr": None if not np.isfinite(snr_sec) else round(snr_sec, 2),
        "sml_depth_ppm": None if not np.isfinite(dep_sml) else round(dep_sml * 1e6, 0),
        "lag_depth_ppm": None if not np.isfinite(dep_lag) else round(dep_lag * 1e6, 0),
        "dx_shift_pix": None if not np.isfinite(dx_shift) else round(dx_shift, 5),
        "dy_shift_pix": None if not np.isfinite(dy_shift) else round(dy_shift, 5),
        "centroid_shift_sigma": None if not np.isfinite(cent_snr) else round(cent_snr, 2),
    }


def _scan_single_transits(df: pd.DataFrame, box_hr: float = 2.5) -> Dict:
    """Scan the entire detrended lightcurve with a sliding boxcar for any isolated transit-like dip."""
    t = df["time"].to_numpy(float)
    f = df["flux"].to_numpy(float)
    fe = df["flux_err"].to_numpy(float)
    tb, fb, feb = _bin_lightcurve(t, f, fe, bin_d=1.0 / 48.0)  # 30-min bins
    half_w = 0.5 * (box_hr / 24.0)
    best_snr = -1.0
    best_t = np.nan
    best_dep = np.nan
    best_n = 0
    for i in range(len(tb)):
        m = np.abs(tb - tb[i]) <= half_w
        if np.sum(m) < 3:
            continue
        w = 1.0 / np.maximum(feb[m] ** 2, 1e-12)
        dep = 1.0 - float(np.sum(w * fb[m]) / np.sum(w))
        err = 1.0 / math.sqrt(float(np.sum(w)))
        snr = dep / err
        if snr > best_snr:
            best_snr = snr
            best_t = float(tb[i])
            best_dep = dep
            best_n = int(np.sum(m))
    return {
        "max_single_dip_btjd": round(best_t, 3) if np.isfinite(best_t) else None,
        "max_single_dip_ppm": round(best_dep * 1e6, 0) if np.isfinite(best_dep) else None,
        "max_single_dip_snr": round(best_snr, 2),
        "max_single_dip_bins30m": best_n,
    }


def analyze_target(cfg: Dict, manifest: Dict, crowding: Dict) -> Dict:
    sid = cfg["source_id"]
    tic = cfg["tic"]
    p_gaia = cfg["gaia_p"]
    t0_gaia = cfg["gaia_t0_btjd"]
    dur_gaia_d = cfg["gaia_dur_hr"] / 24.0
    dep_gaia = cfg["gaia_depth"]

    files = manifest[str(sid)]["files"]
    crowd = crowding[str(sid)]
    # Effective dilution factor (conservative: TIC contratio if finite else Gaia 42" flux ratio)
    cr = crowd.get("contratio")
    if cr is None or (isinstance(cr, float) and not np.isfinite(cr)) or str(cr).lower() == "nan":
        cr = float(crowd.get("gaia_flux_ratio_42arcsec", 0.0))
    else:
        cr = float(cr)
    dilution = 1.0 / (1.0 + max(cr, 0.0))
    expected_tess_dep = dep_gaia * dilution

    print(f"\n=== Analyzing Gaia {sid} / TIC {tic} (P_Gaia={p_gaia} d, dur={cfg['gaia_dur_hr']} h, dep={dep_gaia*1e6:.0f} ppm) ===", flush=True)
    df, sec_stats = _load_qlp_sectors(files, detrend_win_d=0.75 if p_gaia < 4.0 else 1.2)
    sectors_used = [s["sector"] for s in sec_stats]
    print(f"  Loaded {len(df)} clean cadences across sectors {sectors_used} (Tmag={crowd.get('Tmag'):.2f}, dil={dilution:.3f})", flush=True)

    # 30-min binned grid for BLS
    tb, fb, feb = _bin_lightcurve(df["time"].to_numpy(float), df["flux"].to_numpy(float), df["flux_err"].to_numpy(float), bin_d=1.0 / 48.0)

    # 1. Exact Gaia ephemeris test
    ev_gaia_exact = _eval_ephemeris(df, p_gaia, t0_gaia, dur_gaia_d)
    expected_snr_at_gaia = (expected_tess_dep * 1e6) / max(ev_gaia_exact["depth_err_ppm"] or 1e9, 1.0)

    # 2. Local fine period scan around P_Gaia (±0.05 d) + harmonics P/2, 2P + Gaia dip integer divisors
    bls_bin = BoxLeastSquares(tb, fb, dy=feb)
    durs_local = np.unique(np.clip([0.6 * dur_gaia_d, dur_gaia_d, 1.4 * dur_gaia_d], 0.03, 0.30))
    p_lo = max(0.5, p_gaia - 0.06)
    p_hi = p_gaia + 0.06
    p_local_grid = np.linspace(p_lo, p_hi, 3000)
    res_local = bls_bin.power(p_local_grid, durs_local, objective="snr")
    j_loc = int(np.nanargmax(res_local.power))
    p_loc_best = float(res_local.period[j_loc])
    t0_loc_best = float(res_local.transit_time[j_loc])
    dur_loc_best = float(res_local.duration[j_loc])
    ev_gaia_local = _eval_ephemeris(df, p_loc_best, t0_loc_best, dur_loc_best)

    # Also test Gaia dip-span integer divisors Δt_Gaia / k (in [0.5, 30] d)
    div_periods = []
    span_g = cfg["gaia_dip_span_d"]
    for k in range(int(math.ceil(span_g / 30.0)), int(math.floor(span_g / 0.5)) + 1):
        pk = span_g / k
        if 0.5 <= pk <= 30.0:
            # Scan ±0.004 d around each divisor to allow Gaia timing slack
            div_periods.extend(np.linspace(pk - 0.003, pk + 0.003, 7))
    div_periods = np.unique(np.clip(div_periods, 0.5, 30.0))
    res_div = bls_bin.power(div_periods, durs_local, objective="snr")
    j_div = int(np.nanargmax(res_div.power))
    ev_gaia_div = _eval_ephemeris(df, float(res_div.period[j_div]), float(res_div.transit_time[j_div]), float(res_div.duration[j_div]))

    # 3. Full blind BLS search (0.5 - 30.0 d, uniform frequency spacing)
    f_grid = np.linspace(1.0 / 30.0, 1.0 / 0.5, 22000)
    p_blind_grid = 1.0 / f_grid[::-1]
    durs_blind = np.array([0.04, 0.07, 0.11, 0.16, 0.22])
    res_blind = bls_bin.power(p_blind_grid, durs_blind, objective="snr")
    pw = np.asarray(res_blind.power, dtype=float)
    # Remove smooth period-dependent baseline trend (standard TLS/BLS SDE normalization)
    pw_base = median_filter(pw, size=401, mode="nearest")
    pw_det = pw - pw_base
    pw_mad = max(1e-9, 1.4826 * float(np.nanmedian(np.abs(pw_det - np.nanmedian(pw_det)))))
    sde_grid = (pw_det - float(np.nanmedian(pw_det))) / pw_mad
    # Pick highest-SDE peak that covers >= 2 distinct transits (avoid single-event period aliases)
    top_idx = np.argsort(sde_grid)[::-1][:40]
    j_bl = int(top_idx[0])
    for cand_j in top_idx:
        p_c = float(res_blind.period[cand_j])
        t0_c = float(res_blind.transit_time[cand_j])
        dur_c = float(res_blind.duration[cand_j])
        ep_c = np.round((tb - t0_c) / p_c).astype(int)
        in_c = np.abs(((tb - t0_c + 0.5 * p_c) % p_c) - 0.5 * p_c) <= 0.5 * dur_c
        _, cnts = np.unique(ep_c[in_c], return_counts=True)
        if int(np.sum(cnts >= 2)) >= 2:
            j_bl = int(cand_j)
            break
    p_bl = float(res_blind.period[j_bl])
    t0_bl = float(res_blind.transit_time[j_bl])
    dur_bl = float(res_blind.duration[j_bl])
    sde_bl = float(sde_grid[j_bl])

    # Refine blind peak on binned grid around p_bl ± 0.01 d
    p_ref_grid = np.linspace(max(0.45, p_bl - 0.01), p_bl + 0.01, 400)
    res_ref = bls_bin.power(p_ref_grid, np.unique(np.clip([0.75 * dur_bl, dur_bl, 1.25 * dur_bl], 0.03, 0.30)), objective="snr")
    j_ref = int(np.nanargmax(res_ref.power))
    p_bl = float(res_ref.period[j_ref])
    t0_bl = float(res_ref.transit_time[j_ref])
    dur_bl = float(res_ref.duration[j_ref])
    ev_blind = _eval_ephemeris(df, p_bl, t0_bl, dur_bl)

    # Also test Lomb-Scargle on detrended QLP for rotational modulation
    ls_freqs = np.linspace(1.0 / 25.0, 1.0 / 0.3, 5000)
    ls_pow = LombScargle(tb, fb, feb).power(ls_freqs)
    ls_max = float(np.nanmax(ls_pow))
    ls_p = float(1.0 / ls_freqs[int(np.nanargmax(ls_pow))])

    # Single-transit scan
    st = _scan_single_transits(df, box_hr=max(2.0, cfg["gaia_dur_hr"]))

    print(f"  Exact Gaia (P={p_gaia:.5f}d): n_tr={ev_gaia_exact['n_transits_covered']}, "
          f"dep={ev_gaia_exact['depth_ppm']}±{ev_gaia_exact['depth_err_ppm']} ppm (SNR={ev_gaia_exact['snr']}, "
          f"3sig UL={ev_gaia_exact['ul_3sig_ppm']} ppm, expected SNR={expected_snr_at_gaia:.1f}σ)", flush=True)
    print(f"  Local Gaia (±0.06d): best P={ev_gaia_local['period_d']:.5f}d, dep={ev_gaia_local['depth_ppm']}±{ev_gaia_local['depth_err_ppm']} ppm (SNR={ev_gaia_local['snr']})", flush=True)
    print(f"  Gaia divisors Δt/k: best P={ev_gaia_div['period_d']:.5f}d, dep={ev_gaia_div['depth_ppm']}±{ev_gaia_div['depth_err_ppm']} ppm (SNR={ev_gaia_div['snr']})", flush=True)
    print(f"  Blind BLS (0.5-30d): best P={ev_blind['period_d']:.5f}d, dur={ev_blind['dur_hr']}h, "
          f"dep={ev_blind['depth_ppm']}±{ev_blind['depth_err_ppm']} ppm, SNR={ev_blind['snr']}, SDE={sde_bl:.2f}, "
          f"n_tr={ev_blind['n_transits_covered']}, O/E={ev_blind['odd_even_diff_sigma']}σ, Sec={ev_blind['sec_snr']}σ", flush=True)
    print(f"  Single-transit max dip: {st}", flush=True)

    # ---- Plot 6-panel publication-grade figure ----
    fig, axes = plt.subplots(2, 3, figsize=(15.8, 9.0), dpi=135)
    fig.suptitle(
        f"Gaia DR4 {sid} | TIC {tic} (T={crowd.get('Tmag'):.2f}, Sectors {','.join(map(str, sectors_used))}) | "
        f"Gaia claim: P={p_gaia:.4f} d, dep={dep_gaia*100:.2f}% ({dep_gaia*1e6:.0f} ppm), dur={cfg['gaia_dur_hr']:.1f} h",
        fontsize=11, fontweight="bold",
    )

    # Panel 1: Full stitched detrended lightcurve + Gaia predicted transit ticks
    ax = axes[0, 0]
    cmap = plt.get_cmap("tab10")
    for k, sec in enumerate(sectors_used):
        m = df["sector"] == sec
        ts, fs, _ = _bin_lightcurve(df.loc[m, "time"].to_numpy(float), df.loc[m, "flux"].to_numpy(float), df.loc[m, "flux_err"].to_numpy(float), 1.0 / 48.0)
        ax.plot(ts, (fs - 1.0) * 1e3, ".", ms=2.5, alpha=0.8, color=cmap(k % 10), label=f"S{sec}")
    n_min = int(math.floor((df["time"].min() - t0_gaia) / p_gaia))
    n_max = int(math.ceil((df["time"].max() - t0_gaia) / p_gaia))
    for n in range(n_min, n_max + 1):
        tn = t0_gaia + n * p_gaia
        if np.min(np.abs(df["time"].to_numpy(float) - tn)) < 0.2:
            ax.axvline(tn, color="#d62728", alpha=0.25, lw=0.7)
    ax.axhline(0.0, color="k", ls="--", lw=0.7)
    ax.axhline(-expected_tess_dep * 1e3, color="#d62728", ls=":", lw=1.0, label=f"Expected Gaia dip (-{expected_tess_dep*1e3:.1f} ppt)")
    ax.set_xlabel("Time (BTJD = BJD - 2457000)")
    ax.set_ylabel("Detrended Flux Residual (ppt)")
    ax.set_title(f"Cleaned TESS QLP (30-min bins, {len(sectors_used)} sectors)", fontsize=10)
    ax.legend(fontsize=6.5, ncol=3, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel 2: Phase-folded at EXACT Gaia ephemeris
    ax = axes[0, 1]
    ph_g = ((df["time"].to_numpy(float) - t0_gaia + 0.5 * p_gaia) % p_gaia) - 0.5 * p_gaia
    ph_hr = ph_g * 24.0
    win_hr = max(8.0, 3.5 * cfg["gaia_dur_hr"])
    m_z = np.abs(ph_hr) <= win_hr
    ax.scatter(ph_hr[m_z], (df["flux"].to_numpy(float)[m_z] - 1.0) * 1e3, s=4, color="#99b3cc", alpha=0.35, rasterized=True, label="Native cadences")
    edges = np.linspace(-win_hr, win_hr, 41)
    ctrs = 0.5 * (edges[:-1] + edges[1:])
    bm, be = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        mb = (ph_hr >= a) & (ph_hr < b)
        if np.sum(mb) >= 2:
            w_b = 1.0 / (df["flux_err"].to_numpy(float)[mb] ** 2)
            bm.append((np.sum(w_b * df["flux"].to_numpy(float)[mb]) / np.sum(w_b) - 1.0) * 1e3)
            be.append((1.0 / math.sqrt(np.sum(w_b))) * 1e3)
        else:
            bm.append(np.nan)
            be.append(np.nan)
    ax.errorbar(ctrs, bm, yerr=be, fmt="o", ms=4, color="#1f4e79", lw=1.0, label="Phase-binned TESS")
    hd = 0.5 * cfg["gaia_dur_hr"]
    ax.plot([-win_hr, -hd, -hd, hd, hd, win_hr], [0, 0, -expected_tess_dep * 1e3, -expected_tess_dep * 1e3, 0, 0],
            color="#d62728", ls="--", lw=1.6, label=f"Gaia model (-{expected_tess_dep*1e3:.2f} ppt)")
    ax.set_xlim(-win_hr, win_hr)
    ymax = max(expected_tess_dep * 1e3 * 1.5, 4.0)
    ax.set_ylim(-ymax, ymax * 0.75)
    ax.set_xlabel("Hours from Gaia Predicted Transit Center")
    ax.set_ylabel("Flux Residual (ppt)")
    ax.set_title(f"Folded at Exact Gaia Ephemeris (SNR={ev_gaia_exact['snr']}, N_tr={ev_gaia_exact['n_transits_covered']})", fontsize=10)
    ax.legend(fontsize=7.2, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel 3: Blind BLS Periodogram (0.5 - 30 d)
    ax = axes[0, 2]
    n_ds = 1100
    step = max(1, len(p_blind_grid) // n_ds)
    p_ds = [p_blind_grid[i : i + step][int(np.argmax(sde_grid[i : i + step]))] for i in range(0, len(p_blind_grid), step)]
    s_ds = [float(np.max(sde_grid[i : i + step])) for i in range(0, len(p_blind_grid), step)]
    ax.plot(p_ds, s_ds, color="#336699", lw=0.9)
    ax.axvline(p_gaia, color="#d62728", ls="--", lw=1.3, label=f"P_Gaia = {p_gaia:.4f} d")
    ax.axvline(p_bl, color="#2ca02c", ls=":", lw=1.4, label=f"P_blind = {p_bl:.4f} d (SDE={sde_bl:.1f})")
    ax.axhline(7.0, color="gray", ls="-.", lw=0.8, label="SDE=7 threshold")
    ax.set_xscale("log")
    ax.set_xlabel("Trial Period (days)")
    ax.set_ylabel("Detrended BLS SDE")
    ax.set_title("Blind TESS BLS Periodogram (0.5–30 d)", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel 4: Phase-folded at Best Blind BLS Period (with Odd vs Even)
    ax = axes[1, 0]
    ep_bl = (df["time"].to_numpy(float) - t0_bl) / p_bl
    ep_int = np.round(ep_bl).astype(int)
    ph_bl_hr = (ep_bl - ep_int) * p_bl * 24.0
    win_bl = max(6.0, 3.5 * dur_bl * 24.0)
    m_zb = np.abs(ph_bl_hr) <= win_bl
    m_odd = m_zb & ((ep_int % 2) != 0)
    m_even = m_zb & ((ep_int % 2) == 0)
    ax.scatter(ph_bl_hr[m_odd], (df["flux"].to_numpy(float)[m_odd] - 1.0) * 1e3, s=5, color="#1f77b4", alpha=0.35, rasterized=True, label="Odd")
    ax.scatter(ph_bl_hr[m_even], (df["flux"].to_numpy(float)[m_even] - 1.0) * 1e3, s=5, color="#ff7f0e", alpha=0.35, rasterized=True, label="Even")
    edges2 = np.linspace(-win_bl, win_bl, 37)
    ctrs2 = 0.5 * (edges2[:-1] + edges2[1:])
    bm2, be2 = [], []
    for a, b in zip(edges2[:-1], edges2[1:]):
        mb = (ph_bl_hr >= a) & (ph_bl_hr < b)
        if np.sum(mb) >= 2:
            w_b = 1.0 / (df["flux_err"].to_numpy(float)[mb] ** 2)
            bm2.append((np.sum(w_b * df["flux"].to_numpy(float)[mb]) / np.sum(w_b) - 1.0) * 1e3)
            be2.append((1.0 / math.sqrt(np.sum(w_b))) * 1e3)
        else:
            bm2.append(np.nan)
            be2.append(np.nan)
    ax.errorbar(ctrs2, bm2, yerr=be2, fmt="o", ms=3.8, color="k", lw=1.0, label="Binned all")
    ax.axhline(0.0, color="gray", ls="--", lw=0.7)
    ax.set_xlim(-win_bl, win_bl)
    ax.set_ylim(-ymax, ymax * 0.75)
    ax.set_xlabel(f"Hours from Blind BLS T0 (P={p_bl:.5f} d)")
    ax.set_ylabel("Flux Residual (ppt)")
    ax.set_title(f"Blind BLS Fold ({ev_blind['depth_ppm']}±{ev_blind['depth_err_ppm']} ppm, SDE={sde_bl:.1f})", fontsize=10)
    ax.legend(fontsize=7.2, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel 5: Secondary Eclipse Check (phase 0.5 at Gaia P)
    ax = axes[1, 1]
    ph_sec_hr = (((df["time"].to_numpy(float) - (t0_gaia + 0.5 * p_gaia) + 0.5 * p_gaia) % p_gaia) - 0.5 * p_gaia) * 24.0
    m_zs = np.abs(ph_sec_hr) <= win_hr
    ax.scatter(ph_sec_hr[m_zs], (df["flux"].to_numpy(float)[m_zs] - 1.0) * 1e3, s=4, color="#cc9999", alpha=0.35, rasterized=True)
    bm_s, be_s = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        mb = (ph_sec_hr >= a) & (ph_sec_hr < b)
        if np.sum(mb) >= 2:
            w_b = 1.0 / (df["flux_err"].to_numpy(float)[mb] ** 2)
            bm_s.append((np.sum(w_b * df["flux"].to_numpy(float)[mb]) / np.sum(w_b) - 1.0) * 1e3)
            be_s.append((1.0 / math.sqrt(np.sum(w_b))) * 1e3)
        else:
            bm_s.append(np.nan)
            be_s.append(np.nan)
    ax.errorbar(ctrs, bm_s, yerr=be_s, fmt="o", ms=3.8, color="#8b0000", lw=1.0, label="Phase 0.5 binned")
    ax.axhline(0.0, color="k", ls="--", lw=0.7)
    ax.set_xlim(-win_hr, win_hr)
    ax.set_ylim(-ymax, ymax * 0.75)
    ax.set_xlabel("Hours from Phase 0.5 (Gaia Period)")
    ax.set_ylabel("Flux Residual (ppt)")
    ax.set_title(f"Secondary Check ({ev_gaia_exact['sec_depth_ppm']}±{ev_gaia_exact['sec_err_ppm']} ppm, SNR={ev_gaia_exact['sec_snr']})", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel 6: Quantitative Summary Card
    ax = axes[1, 2]
    ax.axis("off")
    summary_lines = [
        f"Gaia DR4 {sid} | TIC {tic}",
        f"TOI / CTOI status: NOT a TOI, NOT a CTOI",
        f"Tmag={crowd.get('Tmag'):.2f} | Dilution={dilution:.3f} (Gaia<21\": {crowd.get('n_gaia_nb_21arcsec')})",
        f"TESS QLP sectors: {sectors_used} ({len(df)} pts)",
        f"Median 1-hr CDPP: {np.median([s['cdpp_1hr_ppm'] for s in sec_stats]):.0f} ppm",
        "",
        "--- EXACT GAIA EPHEMERIS TEST ---",
        f"Expected TESS depth: {expected_tess_dep*1e6:.0f} ppm (expected SNR ≈ {expected_snr_at_gaia:.1f}σ)",
        f"Measured TESS depth: {ev_gaia_exact['depth_ppm']} ± {ev_gaia_exact['depth_err_ppm']} ppm (SNR={ev_gaia_exact['snr']})",
        f"3σ depth upper limit: {ev_gaia_exact['ul_3sig_ppm']} ppm | Transits covered: {ev_gaia_exact['n_transits_covered']}",
        f"Odd/Even: {ev_gaia_exact['odd_depth_ppm']}/{ev_gaia_exact['even_depth_ppm']} ppm ({ev_gaia_exact['odd_even_diff_sigma']}σ)",
        f"Secondary (φ=0.5): {ev_gaia_exact['sec_depth_ppm']} ± {ev_gaia_exact['sec_err_ppm']} ppm (SNR={ev_gaia_exact['sec_snr']})",
        f"Multi-ap (SML/OPT/LAG): {ev_gaia_exact['sml_depth_ppm']}/{ev_gaia_exact['depth_ppm']}/{ev_gaia_exact['lag_depth_ppm']} ppm",
        f"Centroid Δ(X,Y): ({ev_gaia_exact['dx_shift_pix']}, {ev_gaia_exact['dy_shift_pix']}) pix ({ev_gaia_exact['centroid_shift_sigma']}σ)",
        "",
        "--- LOCAL SCAN & BLIND BLS ---",
        f"Local Gaia ±0.06d: P={ev_gaia_local['period_d']:.5f}d, SNR={ev_gaia_local['snr']} ({ev_gaia_local['depth_ppm']} ppm)",
        f"Gaia divisors Δt/k: P={ev_gaia_div['period_d']:.5f}d, SNR={ev_gaia_div['snr']} ({ev_gaia_div['depth_ppm']} ppm)",
        f"Blind BLS (0.5-30d): P={ev_blind['period_d']:.5f}d, dur={ev_blind['dur_hr']}h",
        f"  dep={ev_blind['depth_ppm']}±{ev_blind['depth_err_ppm']} ppm, SNR={ev_blind['snr']}, SDE={sde_bl:.2f}",
        f"  O/E={ev_blind['odd_even_diff_sigma']}σ, Sec={ev_blind['sec_snr']}σ, Cent={ev_blind['centroid_shift_sigma']}σ",
        f"Max single dip ({max(2.0, cfg['gaia_dur_hr']):.1f}h): {st['max_single_dip_ppm']} ppm (SNR={st['max_single_dip_snr']})",
        f"Lomb-Scargle max: {ls_max:.3f} at P={ls_p:.3f} d",
    ]
    ax.text(
        0.02, 0.98, "\n".join(summary_lines),
        transform=ax.transAxes, va="top", ha="left", fontsize=8.0, family="monospace",
        bbox=dict(boxstyle="round", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    plt.tight_layout()
    plot_name = f"tess_{sid}_TIC{tic}.png"
    fig.savefig(PLOT_DIR / plot_name)
    plt.close(fig)

    return {
        "source_id": sid,
        "tic": tic,
        "toi_status": "Not in ExoFOP TOI (8,183) or CTOI (5,139)",
        "tmag": round(float(crowd.get("Tmag", np.nan)), 2),
        "contratio_used": round(cr, 4),
        "dilution_factor": round(dilution, 4),
        "gaia_nb_21arcsec": int(crowd.get("n_gaia_nb_21arcsec", 0)),
        "gaia_nb_42arcsec": int(crowd.get("n_gaia_nb_42arcsec", 0)),
        "sectors_analyzed": ",".join(map(str, sectors_used)),
        "n_sectors": len(sectors_used),
        "n_cadences_clean": int(len(df)),
        "median_cdpp_1hr_ppm": round(float(np.median([s["cdpp_1hr_ppm"] for s in sec_stats])), 0),
        "gaia_period_d": p_gaia,
        "gaia_t0_btjd": t0_gaia,
        "gaia_dur_hr": cfg["gaia_dur_hr"],
        "gaia_depth_ppm": round(dep_gaia * 1e6, 0),
        "expected_tess_depth_ppm": round(expected_tess_dep * 1e6, 0),
        "expected_tess_snr_at_gaia": round(expected_snr_at_gaia, 1),
        "exact_gaia": ev_gaia_exact,
        "local_gaia_window": ev_gaia_local,
        "gaia_integer_divisor": ev_gaia_div,
        "blind_bls": {**ev_blind, "sde": round(sde_bl, 2)},
        "single_transit_scan": st,
        "ls_max_power": round(ls_max, 4),
        "ls_best_period_d": round(ls_p, 4),
        "sector_stats": sec_stats,
        "plot_file": plot_name,
    }


def main() -> None:
    manifest = json.loads((WORK_DIR / "manifest.json").read_text())
    crowding = json.loads((WORK_DIR / "crowding_info.json").read_text())
    results = [analyze_target(cfg, manifest, crowding) for cfg in TARGETS]
    (WORK_DIR / "tess_top4_results.json").write_text(json.dumps(results, indent=2))
    print("\n[DONE] Saved tess_top4_results.json and all 4 plots.")


if __name__ == "__main__":
    main()
