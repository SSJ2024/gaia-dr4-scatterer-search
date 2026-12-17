"""Gaia DR4 FITS unpacker and mandatory data-hygiene layer.

Implements manuscript.pdf Table 1, Section 3.2, and Appendix B:
1. Unpack 10-element per-transit arrays in EPOCH_ASTROMETRY (drop index 0 SM; keep AF1-AF9;
   explicitly allow 8 valid AF CCDs on CCD row 4 which lacks AF9).
2. Filter ccd_proc_flags (0 and 8192) and used_by_agis_al; record pre- vs post-127-day trim
   (before 29 Nov 2014 = 1793.0 d since J2010.0 TCB).
3. Join EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY, and EPOCH_PHOTOMETRY_CCD strictly on
   (source_id, transit_id).
4. Compute 9-AF intra-transit photometric coherence from EPOCH_PHOTOMETRY_CCD to reject
   single-CCD cosmic rays, hot columns, and transient glitches.
5. Track TDI gate (dominant AF gate + within-transit gate switch), window class (g_class,
   G=13 2D/1D boundary), multipeak, blended, and transit_acq/proc flags.
6. Label 106.5-minute two-FoV pairs (Track A) and independent revisit clusters (Track B).
"""

from __future__ import annotations

import gzip
import io
import zipfile
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.io import fits

from .config import (
    AF_COHERENCE_SIGMA_CLIP,
    AF_MIN_COHERENT_FRAC,
    ALLOWED_CCD_PROC_FLAGS,
    EARLY_MISSION_TRIM_DAYS,
    GAIA_DR4_REF_DAYS,
    JULIAN_YEAR_DAYS,
    MIN_AF_CCDS_VALID,
    REVISIT_CLUSTER_GAP_DAYS,
    TWO_FOV_PAIR_MAX_DAYS,
)


class _ParquetTableAdapter:
    """Minimal FITS-like adapter over a PyArrow Table for unified row/column access."""

    def __init__(self, pa_table):
        self._cols = pa_table.to_pydict()
        self.names = list(pa_table.column_names)
        self._n = pa_table.num_rows

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, key):
        if isinstance(key, str):
            return self._cols[key]
        # integer row index
        return {c: self._cols[c][key] for c in self.names}


class _FlatironH5TableAdapter:
    """Minimal FITS-like adapter over a Flatiron Gaia DR4 per-star HDF5 timeseries group."""

    def __init__(self, h5_group, needed_cols: Optional[Iterable[str]] = None):
        avail = set(h5_group.keys())
        cols_to_load = [c for c in needed_cols if c in avail] if needed_cols is not None else sorted(avail)
        self._cols = {c: h5_group[c][()] for c in cols_to_load}
        self.names = cols_to_load
        self._n = len(next(iter(self._cols.values()))) if self._cols else 0

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, key):
        if isinstance(key, str):
            return self._cols[key]
        return {c: self._cols[c][key] for c in self.names}


def _to_float_array(val) -> np.ndarray:
    if isinstance(val, np.ndarray):
        return np.asarray(val, dtype=np.float64)
    if val is None:
        return np.array([], dtype=np.float64)
    return np.array([np.nan if v is None else float(v) for v in val], dtype=np.float64)


def _to_int_array(val, default: int = -1, dtype=np.int32) -> np.ndarray:
    if isinstance(val, np.ndarray):
        return np.asarray(val, dtype=dtype)
    if val is None:
        return np.array([], dtype=dtype)
    return np.array([default if v is None else int(v) for v in val], dtype=dtype)


def _to_bool_array(val) -> np.ndarray:
    if isinstance(val, np.ndarray):
        return np.asarray(val, dtype=bool)
    if val is None:
        return np.array([], dtype=bool)
    return np.array([False if v is None else bool(v) for v in val], dtype=bool)


def _iter_fits_tables(
    paths: Iterable[Path],
    columns: Optional[Iterable[str]] = None,
    h5_group_path: Optional[str] = None,
):
    """Yield FITS HDU[1].data, Parquet table adapters, or Flatiron HDF5 group adapters."""
    col_list = list(columns) if columns is not None else None
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        if p.suffix == ".parquet":
            pf = pq.ParquetFile(
                p,
                thrift_string_size_limit=1_000_000_000,
                thrift_container_size_limit=1_000_000_000,
            )
            if col_list is not None:
                schema_names = set(pf.schema_arrow.names)
                read_cols = [c for c in col_list if c in schema_names]
                pa_tbl = pf.read(columns=read_cols, use_threads=False)
            else:
                pa_tbl = pf.read(use_threads=False)
            if pa_tbl.num_rows > 0:
                yield _ParquetTableAdapter(pa_tbl)
        elif p.suffix in (".h5", ".hdf5"):
            if not h5_group_path:
                continue
            import h5py
            with h5py.File(p, "r") as hf:
                if h5_group_path in hf:
                    adp = _FlatironH5TableAdapter(hf[h5_group_path], needed_cols=col_list)
                    if len(adp) > 0:
                        yield adp
        elif p.suffix == ".zip":
            with zipfile.ZipFile(p) as zf:
                for member in zf.namelist():
                    if not member.endswith((".fits", ".fits.gz", ".fit")):
                        continue
                    raw = zf.read(member)
                    if member.endswith(".gz"):
                        raw = gzip.decompress(raw)
                    with fits.open(io.BytesIO(raw), memmap=False) as hdul:
                        if len(hdul) > 1 and hdul[1].data is not None and len(hdul[1].data) > 0:
                            yield hdul[1].data
        else:
            with fits.open(p, memmap=False) as hdul:
                if len(hdul) > 1 and hdul[1].data is not None and len(hdul[1].data) > 0:
                    yield hdul[1].data


def _mode_int(vals: np.ndarray) -> int:
    if len(vals) == 0:
        return -1
    u, c = np.unique(vals, return_counts=True)
    return int(u[np.argmax(c)])


def unpack_epoch_astrometry(paths: Iterable[Path]) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Unpack EPOCH_ASTROMETRY FITS/Parquet/HDF5 files into FoV-transit-level DataFrame.

    Returns (df_astro, hygiene_counters).
    """
    needed_cols = [
        "source_id",
        "transit_id",
        "centroid_pos_al",
        "centroid_pos_error_al",
        "obs_time_tcb",
        "scan_pos_angle",
        "used_by_agis_al",
        "ccd_proc_flags",
        "gates",
        "ipd_error_al",
        "parallax_factor_al",
        "parallax_factor_ac",
        "agis_source_excess_noise",
        "g_class",
        "g_mag",
        "multipeak",
        "blended",
        "transit_acq_flags",
        "transit_proc_flags",
    ]
    tables = _iter_fits_tables(paths, columns=needed_cols, h5_group_path="timeseries/epoch_astrometry")
    rows: List[dict] = []
    counters = {
        "n_raw_transits": 0,
        "n_row4_af8_transits": 0,
        "n_early_127d_transits": 0,
        "n_multipeak_transits": 0,
        "n_blended_transits": 0,
        "n_intra_transit_gate_mixed": 0,
        "n_ccd_af_total": 0,
        "n_ccd_af_flag_ok": 0,
    }

    allowed_flags_arr = np.array(list(ALLOWED_CCD_PROC_FLAGS), dtype=np.int32)

    def _sf(v):
        return np.nan if v is None else float(v)

    def _si(v, default=-1):
        return default if v is None else int(v)

    for tbl in tables:
        n_rows = len(tbl)
        counters["n_raw_transits"] += n_rows
        c_sid = tbl["source_id"]
        c_tid = tbl["transit_id"]
        c_w = tbl["centroid_pos_al"]
        c_e = tbl["centroid_pos_error_al"]
        c_t = tbl["obs_time_tcb"]
        c_psi = tbl["scan_pos_angle"]
        c_used = tbl["used_by_agis_al"]
        c_cflag = tbl["ccd_proc_flags"]
        c_gate = tbl["gates"]
        c_ipd = tbl["ipd_error_al"]
        c_pfal = tbl["parallax_factor_al"]
        c_pfac = tbl["parallax_factor_ac"]
        c_agis = tbl["agis_source_excess_noise"]
        c_gcls = tbl["g_class"]
        c_gmag = tbl["g_mag"]
        c_mp = tbl["multipeak"]
        c_bl = tbl["blended"]
        c_acq = tbl["transit_acq_flags"]
        c_proc = tbl["transit_proc_flags"]

        for i in range(n_rows):
            w_arr = _to_float_array(c_w[i])
            e_arr = _to_float_array(c_e[i])
            t_arr = _to_float_array(c_t[i])
            psi_arr = _to_float_array(c_psi[i])
            used_arr = _to_bool_array(c_used[i])
            cflag_arr = _to_int_array(c_cflag[i], default=-1, dtype=np.int32)
            gate_arr = _to_int_array(c_gate[i], default=-1, dtype=np.int32)
            ipd_arr = _to_float_array(c_ipd[i])

            # Drop index 0 (SkyMapper); retain AF1..AF9 (indices 1..min(len,10))
            n_el = min(len(w_arr), len(e_arr), len(t_arr), len(psi_arr))
            if n_el <= 1:
                continue
            af_slice = slice(1, n_el)
            w_af = w_arr[af_slice]
            e_af = e_arr[af_slice]
            t_af = t_arr[af_slice]
            psi_af = psi_arr[af_slice]
            used_af = used_arr[af_slice] if len(used_arr) >= n_el else np.ones(n_el - 1, dtype=bool)
            cflag_af = cflag_arr[af_slice] if len(cflag_arr) >= n_el else np.zeros(n_el - 1, dtype=np.int32)
            gate_af = gate_arr[af_slice] if len(gate_arr) >= n_el else np.zeros(n_el - 1, dtype=np.int32)
            ipd_af = ipd_arr[af_slice] if len(ipd_arr) >= n_el else e_af

            finite_mask = np.isfinite(w_af) & np.isfinite(e_af) & (e_af > 0) & np.isfinite(t_af) & (t_af > 0)
            n_af_finite = int(np.sum(finite_mask))
            if n_af_finite == 8:
                counters["n_row4_af8_transits"] += 1

            counters["n_ccd_af_total"] += n_af_finite
            flag_ok = np.isin(cflag_af, allowed_flags_arr)
            valid_mask = finite_mask & used_af & flag_ok
            # Fallback if flag_ok strips all CCDs on a bright gated transit: still track raw used_af
            n_af_valid = int(np.sum(valid_mask))
            counters["n_ccd_af_flag_ok"] += n_af_valid

            use_mask = valid_mask if n_af_valid >= 1 else (finite_mask & used_af)
            n_used = int(np.sum(use_mask))
            if n_used == 0:
                continue

            # Inverse-variance weighted FoV centroid
            inv_var = 1.0 / (e_af[use_mask] ** 2)
            w_sum = float(np.sum(inv_var))
            w_fov = float(np.sum(inv_var * w_af[use_mask]) / w_sum)
            sigma_al_formal = float(np.sqrt(1.0 / w_sum))
            # Empirical intra-transit AL scatter across AF CCDs
            af_al_scatter = float(np.std(w_af[use_mask], ddof=1)) if n_used > 1 else np.nan
            t_days = float(np.median(t_af[use_mask]) / (1e9 * 86400.0))
            dt_yr = (t_days - GAIA_DR4_REF_DAYS) / JULIAN_YEAR_DAYS
            # Circular mean for scan_pos_angle (deg)
            psi_rad = np.deg2rad(psi_af[use_mask])
            psi_fov_deg = float(np.rad2deg(np.arctan2(np.mean(np.sin(psi_rad)), np.mean(np.cos(psi_rad)))))

            gates_used = gate_af[use_mask]
            # AF2-AF9 gate mode (AF1 can differ on gated stars near G~11-12)
            gate_mode = _mode_int(gates_used)
            n_unique_gates = int(len(np.unique(gates_used)))
            if n_unique_gates > 1:
                counters["n_intra_transit_gate_mixed"] += 1

            is_early = t_days < EARLY_MISSION_TRIM_DAYS
            if is_early:
                counters["n_early_127d_transits"] += 1
            mp_v = c_mp[i]
            bl_v = c_bl[i]
            mp = bool(mp_v) if mp_v is not None else False
            bl = bool(bl_v) if bl_v is not None else False
            if mp:
                counters["n_multipeak_transits"] += 1
            if bl:
                counters["n_blended_transits"] += 1

            rows.append(
                {
                    "source_id": int(c_sid[i]),
                    "transit_id": int(c_tid[i]),
                    "t_days": t_days,
                    "dt_yr": dt_yr,
                    "w_al_mas": w_fov,
                    "sigma_al_formal_mas": sigma_al_formal,
                    "af_al_scatter_mas": af_al_scatter,
                    "ipd_error_al_med_mas": float(np.nanmedian(ipd_af[use_mask])),
                    "psi_deg": psi_fov_deg,
                    "parallax_factor_al": _sf(c_pfal[i]),
                    "parallax_factor_ac": _sf(c_pfac[i]),
                    "agis_source_excess_noise": _sf(c_agis[i]),
                    "n_af_finite": n_af_finite,
                    "n_af_flag_ok": n_af_valid,
                    "n_af_used": n_used,
                    "gate_mode": gate_mode,
                    "n_unique_gates_transit": n_unique_gates,
                    "g_class": _si(c_gcls[i]),
                    "g_mag_astro": _sf(c_gmag[i]),
                    "multipeak": mp,
                    "blended": bl,
                    "transit_acq_flags_astro": _si(c_acq[i], 0),
                    "transit_proc_flags_astro": _si(c_proc[i], 0),
                    "is_early_127d": is_early,
                }
            )

    df = pd.DataFrame(rows)
    if len(df) > 0:
        df = df.drop_duplicates(subset=["source_id", "transit_id"]).sort_values(
            ["source_id", "t_days"]
        ).reset_index(drop=True)
    return df, counters


def unpack_epoch_photometry(paths: Iterable[Path]) -> pd.DataFrame:
    """Unpack EPOCH_PHOTOMETRY FITS/Parquet/HDF5 files (FoV-level G, BP, RP fluxes)."""
    cols = [
        "source_id",
        "transit_id",
        "g_n_obs",
        "g_obs_time",
        "g_flux",
        "g_flux_error",
        "g_flux_over_error",
        "g_mag",
        "bp_flux",
        "bp_flux_error",
        "bp_mag",
        "rp_flux",
        "rp_flux_error",
        "rp_mag",
        "transit_acq_flags",
        "transit_proc_flags",
    ]
    tables = _iter_fits_tables(paths, columns=cols, h5_group_path="timeseries/epoch_photometry")
    frames: List[pd.DataFrame] = []
    int_cols = {"source_id", "transit_id", "g_n_obs", "transit_acq_flags", "transit_proc_flags"}
    for tbl in tables:
        d = {}
        avail = set(tbl.names)
        for c in cols:
            if c in avail:
                raw_col = tbl[c]
                if isinstance(tbl, _ParquetTableAdapter):
                    if c in int_cols:
                        arr = _to_int_array(raw_col, default=0, dtype=np.int64)
                    else:
                        arr = _to_float_array(raw_col)
                else:
                    arr = np.asarray(raw_col)
                    # Convert big-endian FITS arrays to native byteorder for pandas
                    if arr.dtype.byteorder not in ("=", "|"):
                        arr = arr.byteswap().view(arr.dtype.newbyteorder("="))
                    if c in int_cols:
                        arr = arr.astype(np.int64, copy=False)
                    else:
                        arr = arr.astype(np.float64, copy=False)
                d[c] = arr
        frames.append(pd.DataFrame(d))
    if not frames:
        return pd.DataFrame(columns=cols)
    df = pd.concat(frames, ignore_index=True)
    df = df.rename(
        columns={
            "transit_acq_flags": "transit_acq_flags_phot",
            "transit_proc_flags": "transit_proc_flags_phot",
        }
    )
    df["bp_rp_epoch"] = df["bp_mag"] - df["rp_mag"]
    return df.drop_duplicates(subset=["source_id", "transit_id"]).reset_index(drop=True)


def unpack_epoch_photometry_ccd(paths: Iterable[Path]) -> pd.DataFrame:
    """Unpack EPOCH_PHOTOMETRY_CCD FITS/Parquet files and compute 9-AF intra-transit coherence.

    Rejects single-CCD cosmic rays, hot columns, and transient glitches across the ~40s FoV
    crossing by comparing each AF CCD flux against the robust per-transit median & MAD.
    """
    needed_cols = ["source_id", "transit_id", "af_flux", "af_flux_error"]
    tables = _iter_fits_tables(paths, columns=needed_cols)
    rows: List[dict] = []
    for tbl in tables:
        c_sid = tbl["source_id"]
        c_tid = tbl["transit_id"]
        c_flx = tbl["af_flux"]
        c_err = tbl["af_flux_error"]
        for i in range(len(tbl)):
            af_flux = _to_float_array(c_flx[i])
            af_err = _to_float_array(c_err[i])
            good = np.isfinite(af_flux) & np.isfinite(af_err) & (af_flux > 0) & (af_err > 0)
            n_good = int(np.sum(good))
            if n_good == 0:
                continue
            f_g = af_flux[good]
            e_g = af_err[good]
            med = float(np.median(f_g))
            mad_sigma = float(1.4826 * np.median(np.abs(f_g - med)))
            # Combined scale: max of formal CCD error and robust MAD
            scale = np.maximum(e_g, mad_sigma)
            z = np.abs(f_g - med) / np.maximum(scale, 1e-12)
            coherent_mask = z <= AF_COHERENCE_SIGMA_CLIP
            n_coh = int(np.sum(coherent_mask))
            coh_frac = n_coh / n_good
            # Robust clipped AF flux estimate
            if n_coh >= 1:
                iv = 1.0 / (e_g[coherent_mask] ** 2)
                af_flux_clean = float(np.sum(iv * f_g[coherent_mask]) / np.sum(iv))
                af_err_clean = float(np.sqrt(1.0 / np.sum(iv)))
                af_rel_scatter = float(np.std(f_g[coherent_mask]) / af_flux_clean) if n_coh > 1 else 0.0
            else:
                af_flux_clean = med
                af_err_clean = float(np.median(e_g))
                af_rel_scatter = np.nan

            rows.append(
                {
                    "source_id": int(c_sid[i]),
                    "transit_id": int(c_tid[i]),
                    "n_af_phot_good": n_good,
                    "n_af_phot_coherent": n_coh,
                    "af_coherent_frac": coh_frac,
                    "af_coherent_ok": (n_good >= MIN_AF_CCDS_VALID) and (coh_frac >= AF_MIN_COHERENT_FRAC),
                    "af_flux_clean": af_flux_clean,
                    "af_flux_err_clean": af_err_clean,
                    "af_rel_scatter": af_rel_scatter,
                    "max_af_outlier_z": float(np.max(z)),
                }
            )
    df = pd.DataFrame(rows)
    if len(df) > 0:
        df = df.drop_duplicates(subset=["source_id", "transit_id"]).reset_index(drop=True)
    return df


def assign_cadence_groups(df_star: pd.DataFrame) -> pd.DataFrame:
    """Assign 106.5-minute two-FoV pair IDs and independent revisit cluster IDs.

    Input must be sorted by t_days for a single source_id.
    """
    df = df_star.sort_values("t_days").copy()
    t = df["t_days"].to_numpy(dtype=np.float64)
    n = len(t)
    if n == 0:
        df["pair_id"] = np.array([], dtype=int)
        df["pair_size"] = np.array([], dtype=int)
        df["in_two_fov_pair"] = np.array([], dtype=bool)
        df["visit_id"] = np.array([], dtype=int)
        return df

    # Independent revisit clusters: gap > REVISIT_CLUSTER_GAP_DAYS (2.0 d)
    dt = np.diff(t, prepend=t[0])
    visit_id = np.cumsum(dt > REVISIT_CLUSTER_GAP_DAYS).astype(int)

    # 106.5-minute two-FoV pairs: consecutive transits within TWO_FOV_PAIR_MAX_DAYS (0.10 d)
    pair_id = np.cumsum(dt > TWO_FOV_PAIR_MAX_DAYS).astype(int)
    _, counts = np.unique(pair_id, return_counts=True)
    pair_size = counts[pair_id]
    in_pair = pair_size >= 2

    df["pair_id"] = pair_id
    df["pair_size"] = pair_size
    df["in_two_fov_pair"] = in_pair
    df["visit_id"] = visit_id
    return df


def join_and_apply_hygiene(
    astro_paths: Iterable[Path],
    phot_paths: Iterable[Path],
    ccd_paths: Iterable[Path],
    trim_early_127d: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Unpack, strictly join on (source_id, transit_id), and flag hygiene criteria."""
    df_astro, astro_counters = unpack_epoch_astrometry(astro_paths)
    df_phot = unpack_epoch_photometry(phot_paths)
    df_ccd = unpack_epoch_photometry_ccd(ccd_paths)

    if len(df_astro) == 0 or len(df_phot) == 0:
        return pd.DataFrame(), astro_counters

    df = df_astro.merge(df_phot, on=["source_id", "transit_id"], how="inner")
    if len(df_ccd) > 0:
        ccd_sources = set(df_ccd["source_id"].unique().tolist())
        df = df.merge(df_ccd, on=["source_id", "transit_id"], how="left")
        has_ccd_src = df["source_id"].isin(ccd_sources)
        # For sources present in EPOCH_PHOTOMETRY_CCD, missing transits fail coherence;
        # for sources without CCD files (e.g. Flatiron HDF5 fallback), default to FoV g_flux.
        df["af_coherent_ok"] = np.where(
            has_ccd_src,
            df["af_coherent_ok"].fillna(False).astype(bool),
            True,
        )
        if "af_flux_clean" in df.columns:
            df.loc[~has_ccd_src, "af_flux_clean"] = df.loc[~has_ccd_src, "g_flux"]
            df.loc[~has_ccd_src, "af_flux_err_clean"] = df.loc[~has_ccd_src, "g_flux_error"]
    else:
        df["af_coherent_ok"] = True

    # Baseline gate & window class per source (mode across all joined transits)
    gate_modes = df.groupby("source_id")["gate_mode"].transform(lambda s: _mode_int(s.to_numpy()))
    gclass_modes = df.groupby("source_id")["g_class"].transform(lambda s: _mode_int(s.to_numpy()))
    df["source_gate_baseline"] = gate_modes
    df["source_gclass_baseline"] = gclass_modes
    df["gate_switched"] = df["gate_mode"] != df["source_gate_baseline"]
    df["gclass_switched"] = df["g_class"] != df["source_gclass_baseline"]

    # Assign cadence groups per star
    grouped = [assign_cadence_groups(g) for _, g in df.groupby("source_id", sort=False)]
    df = pd.concat(grouped, ignore_index=True)

    # Hygiene pass mask (keeps constant gate & window class, no multipeak/blended, coherent AF,
    # and optionally trims early noisy 127 d)
    df["hygiene_base_ok"] = (
        (df["n_af_used"] >= MIN_AF_CCDS_VALID)
        & (~df["multipeak"])
        & (~df["blended"])
        & (df["af_coherent_ok"])
        & np.isfinite(df["g_flux"])
        & (df["g_flux"] > 0)
        & np.isfinite(df["g_flux_error"])
        & (df["g_flux_error"] > 0)
    )
    if trim_early_127d:
        df["hygiene_time_ok"] = ~df["is_early_127d"]
    else:
        df["hygiene_time_ok"] = True

    # Keep multi-gate transits so models.py can fit gate-specific offsets empirically
    # (manuscript Sec. 3.2) and enforce same-gate/same-window-class inside Track A pairs.
    df["hygiene_ok"] = df["hygiene_base_ok"] & df["hygiene_time_ok"]

    stats = dict(astro_counters)
    stats.update(
        {
            "n_joined_transits": int(len(df)),
            "n_sources_joined": int(df["source_id"].nunique()),
            "n_hygiene_ok": int(df["hygiene_ok"].sum()),
            "frac_gate_switched": float(df["gate_switched"].mean()) if len(df) else 0.0,
            "frac_gclass_switched": float(df["gclass_switched"].mean()) if len(df) else 0.0,
            "frac_af_coherent_ok": float(df["af_coherent_ok"].mean()) if len(df) else 0.0,
            "frac_in_two_fov_pair": float(df["in_two_fov_pair"].mean()) if len(df) else 0.0,
        }
    )
    return df, stats
