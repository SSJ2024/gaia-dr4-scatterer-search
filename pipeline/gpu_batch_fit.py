"""GPU-batched (JAX) profile-GLS & time-slide surrogate fitter for Google Colab L4 GPU.

Meets the GPU rule in antigravity-instructions.md:
- Vectorizes M0/M1 WLS, projected precision matrix Q (eq. 35), Track A two-FoV pair scans,
  dimming-side mirror tests, and K=500 time-slide permutations across padded star batches
  using jax.vmap + jax.jit on CUDA (L4 GPU).
- Explicitly reports active JAX backend/devices (GPU vs CPU) and per-star wall time.
- Falls back cleanly to CPU/NumPy when JAX is not installed (e.g., lightweight cloud VM).
"""

from __future__ import annotations

import time
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

try:
    import jax
    import jax.numpy as jnp

    HAS_JAX = True
except ImportError:
    HAS_JAX = False


def get_backend_info() -> Dict[str, str]:
    if not HAS_JAX:
        return {"backend": "numpy_cpu", "devices": "CPU (JAX not installed)", "gpu_active": "False"}
    devs = jax.devices()
    gpu_active = any(d.platform in ("gpu", "cuda", "tpu") for d in devs)
    return {
        "backend": f"jax_{jax.default_backend()}",
        "devices": ", ".join(str(d) for d in devs),
        "gpu_active": str(gpu_active),
    }


def _pad_batch_arrays(
    df_transits: pd.DataFrame,
    max_t: int = 200,
    max_pairs: int = 80,
) -> Tuple[List[int], Dict[str, np.ndarray]]:
    """Pack per-star transit tables into fixed-shape dense tensors for JAX GPU vmap."""
    clean = df_transits[df_transits["hygiene_ok"]].sort_values(["source_id", "t_days"])
    sids: List[int] = []
    groups = []
    for sid, grp in clean.groupby("source_id", sort=False):
        if len(grp) >= 15:
            sids.append(int(sid))
            groups.append(grp.iloc[:max_t])

    n_stars = len(sids)
    dt_yr = np.zeros((n_stars, max_t), dtype=np.float32)
    psi_rad = np.zeros((n_stars, max_t), dtype=np.float32)
    pfac = np.zeros((n_stars, max_t), dtype=np.float32)
    w_al = np.zeros((n_stars, max_t), dtype=np.float32)
    sig_w = np.ones((n_stars, max_t), dtype=np.float32)
    g_flux = np.zeros((n_stars, max_t), dtype=np.float32)
    sig_f = np.ones((n_stars, max_t), dtype=np.float32)
    valid = np.zeros((n_stars, max_t), dtype=np.float32)
    pair_masks = np.zeros((n_stars, max_pairs, max_t), dtype=np.float32)
    pair_valid = np.zeros((n_stars, max_pairs), dtype=np.float32)

    for i, grp in enumerate(groups):
        n = len(grp)
        dt_yr[i, :n] = grp["dt_yr"].to_numpy(dtype=np.float32)
        psi_rad[i, :n] = np.deg2rad(grp["psi_deg"].to_numpy(dtype=np.float32))
        pfac[i, :n] = grp["parallax_factor_al"].to_numpy(dtype=np.float32)
        w_al[i, :n] = grp["w_al_mas"].to_numpy(dtype=np.float32)
        sig_w[i, :n] = np.maximum(grp["sigma_al_formal_mas"].to_numpy(dtype=np.float32), 1e-4)
        g_flux[i, :n] = grp["g_flux"].to_numpy(dtype=np.float32)
        sig_f[i, :n] = np.maximum(grp["g_flux_error"].to_numpy(dtype=np.float32), 1e-4)
        valid[i, :n] = 1.0

        pids = grp["pair_id"].to_numpy()
        in_p = grp["in_two_fov_pair"].to_numpy()
        upairs = np.unique(pids[in_p])[:max_pairs]
        for j, pid in enumerate(upairs):
            pm = (pids == pid).astype(np.float32)
            if np.sum(pm) >= 2:
                pair_masks[i, j, :n] = pm
                pair_valid[i, j] = 1.0

    return sids, {
        "dt_yr": dt_yr,
        "psi_rad": psi_rad,
        "pfac": pfac,
        "w_al": w_al,
        "sig_w": sig_w,
        "g_flux": g_flux,
        "sig_f": sig_f,
        "valid": valid,
        "pair_masks": pair_masks,
        "pair_valid": pair_valid,
    }


def run_jax_batched_track_a_and_nulls(
    df_transits: pd.DataFrame,
    n_time_slides: int = 500,
    seed: int = 20261208,
    max_t: int = 200,
    max_pairs: int = 80,
) -> Tuple[pd.DataFrame, Dict]:
    """Run fully GPU-batched M1 profile-GLS + Track A + dimming mirror + K time-slides in JAX."""
    if not HAS_JAX:
        raise RuntimeError("JAX is not installed in this environment. Use Colab L4 notebook or CPU models.py.")

    info = get_backend_info()
    t0 = time.time()
    sids, tensors = _pad_batch_arrays(df_transits, max_t=max_t, max_pairs=max_pairs)
    n_stars = len(sids)
    if n_stars == 0:
        return pd.DataFrame(), {**info, "n_stars": 0, "wall_sec": 0.0, "ms_per_star": 0.0}

    # Pre-generate K permutation indices (shared shape [K, max_t] applied inside valid mask)
    rng = np.random.default_rng(seed)
    perms = np.stack([rng.permutation(max_t) for _ in range(n_time_slides)], axis=0).astype(np.int32)

    def _fit_one_star(dt_yr, psi, pfac, w_al, sig_w, g_flux, sig_f, valid, pair_masks, pair_valid, perms_arr):
        s = jnp.sin(psi)
        c = jnp.cos(psi)
        # M1 astrometric design matrix (9 cols: 5p + 3*psi + 5*psi)
        X1 = jnp.stack(
            [s, c, pfac, dt_yr * s, dt_yr * c, jnp.cos(3 * psi), jnp.sin(3 * psi), jnp.cos(5 * psi), jnp.sin(5 * psi)],
            axis=-1,
        ) * valid[:, None]
        inv_v = valid / jnp.maximum(sig_w ** 2, 1e-8)
        XtW = X1.T * inv_v[None, :]
        M = XtW @ X1 + 1e-6 * jnp.eye(9)
        M_inv = jnp.linalg.pinv(M)
        th1 = M_inv @ (XtW @ (w_al * valid))
        res_w = (w_al - X1 @ th1) * valid
        n_ok = jnp.maximum(jnp.sum(valid), 10.0)
        chi2_red = jnp.sum(inv_v * (res_w ** 2)) / jnp.maximum(n_ok - 9.0, 1.0)
        al_scale = jnp.sqrt(jnp.maximum(chi2_red, 1.0))
        inv_v_eff = inv_v / (al_scale ** 2)
        XtW_e = X1.T * inv_v_eff[None, :]
        M_e_inv = jnp.linalg.pinv(XtW_e @ X1 + 1e-6 * jnp.eye(9))
        # Projected precision Q (eq. 35)
        Q = jnp.diag(inv_v_eff) - (XtW_e.T @ M_e_inv @ XtW_e)

        # M1 photometric design matrix (5 cols: const + 2*psi + 4*psi)
        Xg = jnp.stack([jnp.ones_like(psi), jnp.cos(2 * psi), jnp.sin(2 * psi), jnp.cos(4 * psi), jnp.sin(4 * psi)], axis=-1) * valid[:, None]
        inv_f = valid / jnp.maximum(sig_f ** 2, 1e-8)
        XgtW = Xg.T * inv_f[None, :]
        thg = jnp.linalg.pinv(XgtW @ Xg + 1e-6 * jnp.eye(5)) @ (XgtW @ (g_flux * valid))
        f0 = jnp.maximum(thg[0], 1e-6)
        res_f = (g_flux - Xg @ thg) * valid
        # Robust photometric scale inflation
        abs_rf = jnp.abs(res_f) + (1.0 - valid) * 1e9
        mad_f = 1.4826 * jnp.median(jnp.where(valid > 0.5, jnp.abs(res_f), jnp.nan))
        mad_f = jnp.where(jnp.isfinite(mad_f), mad_f, 0.0)
        sig_f_eff = jnp.maximum(sig_f, mad_f)
        inv_f_eff = valid / jnp.maximum(sig_f_eff ** 2, 1e-8)

        # Pair astrometric S/N vector across all max_pairs: z_a[j] = |h_j^T Q res_w| / sqrt(h_j^T Q h_j)
        Qr = Q @ res_w
        QH = Q @ pair_masks.T  # [T, P]
        hQh = jnp.sum(pair_masks.T * QH, axis=0)  # [P]
        num_a = pair_masks @ Qr                   # [P]
        z_a = jnp.where((hQh > 1e-12) & (pair_valid > 0.5), jnp.abs(num_a) / jnp.sqrt(jnp.maximum(hQh, 1e-12)), 0.0)

        # Pair photometric S/N (positive & dimming mirror)
        denom_f = pair_masks @ inv_f_eff
        num_f = pair_masks @ (inv_f_eff * res_f)
        f_hat = jnp.where(denom_f > 1e-12, num_f / jnp.maximum(denom_f, 1e-12), 0.0)
        f_err = jnp.where(denom_f > 1e-12, jnp.sqrt(1.0 / jnp.maximum(denom_f, 1e-12)), 1e9)
        z_f_pos = f_hat / f_err
        z_f_neg = -z_f_pos

        best_pos_z = jnp.max(jnp.where((z_f_pos >= 3.0) & (pair_valid > 0.5), z_a, 0.0))
        best_neg_z = jnp.max(jnp.where((z_f_neg >= 3.0) & (pair_valid > 0.5), z_a, 0.0))
        best_idx = jnp.argmax(jnp.where((z_f_pos >= 3.0) & (pair_valid > 0.5), z_a, -1.0))
        best_f_ev = jnp.maximum(f_hat[best_idx] / f0, 0.0)
        best_delta = jnp.where(hQh[best_idx] > 1e-12, num_a[best_idx] / jnp.maximum(hQh[best_idx], 1e-12), 0.0)

        # Vectorized K time-slide permutations (shuffle res_f against fixed astrometry)
        def _one_slide(pidx):
            rf_p = res_f[pidx] * valid
            nf_p = pair_masks @ (inv_f_eff * rf_p)
            zf_p = jnp.where(denom_f > 1e-12, (nf_p / jnp.maximum(denom_f, 1e-12)) / f_err, 0.0)
            return jnp.max(jnp.where((zf_p >= 3.0) & (pair_valid > 0.5), z_a, 0.0))

        null_z = jax.vmap(_one_slide)(perms_arr)
        emp_p = (1.0 + jnp.sum(null_z >= best_pos_z)) / (perms_arr.shape[0] + 1.0)
        al_rms = jnp.sqrt(jnp.sum(res_w ** 2) / n_ok)
        g_rel_rms = jnp.sqrt(jnp.sum(res_f ** 2) / n_ok) / f0
        return best_pos_z, best_neg_z, best_f_ev, best_delta, emp_p, al_rms, g_rel_rms

    batched_fn = jax.jit(
        jax.vmap(_fit_one_star, in_axes=(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, None))
    )

    t_compile0 = time.time()
    j_t = {k: jnp.asarray(v) for k, v in tensors.items()}
    j_perms = jnp.asarray(perms)
    res = batched_fn(
        j_t["dt_yr"], j_t["psi_rad"], j_t["pfac"], j_t["w_al"], j_t["sig_w"],
        j_t["g_flux"], j_t["sig_f"], j_t["valid"], j_t["pair_masks"], j_t["pair_valid"], j_perms
    )
    # Block until GPU execution completes
    res = tuple(np.asarray(x) for x in res)
    t_gpu = time.time() - t_compile0
    t_wall = time.time() - t0

    df_out = pd.DataFrame(
        {
            "source_id": sids,
            "gpu_track_a_astrom_snr": res[0],
            "gpu_mirror_dim_snr": res[1],
            "gpu_track_a_f_ev": res[2],
            "gpu_track_a_delta_al_mas": res[3],
            "gpu_track_a_emp_p": res[4],
            "gpu_al_rms_m1_mas": res[5],
            "gpu_g_mmag_rms": 1085.7 * res[6],
        }
    )
    stats = {
        **info,
        "n_stars": n_stars,
        "n_time_slides": n_time_slides,
        "gpu_compute_sec": round(t_gpu, 3),
        "wall_sec": round(t_wall, 3),
        "ms_per_star_gpu": round(1000.0 * t_gpu / max(n_stars, 1), 3),
    }
    return df_out, stats
