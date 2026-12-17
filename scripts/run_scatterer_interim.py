"""Run fixed v0.2.0-trackb-veto scatterer pipeline on all unpacked batches + deep time-slides.

Stage 1: Run pipeline.models.analyze_single_star (M1 3*psi/5*psi AL & 2*psi/4*psi G
         scan-angle pre-whitening, Track A & Track B, K=200 time slides, dimming-mirror
         veto, M2_fixed, M2_lens) on all stars across all batches in parallel.
Stage 2: Run deep time slides (K=50,000, escalating to K=200,000 if 0 exceedances) on
         all mirror-vetoed >=5 sigma survivors with K=200 emp_p <= 0.02 so that global
         Benjamini-Hochberg FDR q < 0.01 across N ~ 33,000 stars has genuine empirical
         p-value resolution.

Outputs under --out-dir:
- scatterer_all.csv              (all stars with Stage 1 + Stage 2 deep emp_p & global BH q)
- scatterer_candidates.csv       (strict preregistered bar: >=5 sigma, deep global BH q < 0.01,
                                  dimming-mirror veto < 5 sigma, r_AL > 10 R_sun)
- scatterer_v020_p01_mirror.csv  (intermediate v0.2.0 tier: >=5 sigma, emp_p < 0.01,
                                  dimming-mirror veto < 5 sigma, r_AL > 10 R_sun)
- scatterer_summary.json         (counts across all tiers + calibration metrics)
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.config import PIPELINE_VERSION
from pipeline.models import (
    analyze_single_star,
    benjamini_hochberg_fdr,
    build_astrometric_design_matrix,
    quiet_star_noise_floor,
    robust_baseline_flux,
    wls_fit,
)


def _run_batch_stage1(args: Tuple[str, str, Dict[int, float], Dict[int, str], int, int]) -> Tuple[str, List[Dict], float]:
    bid, work_root_s, dist_map, role_map, n_slides, seed = args
    work_root = Path(work_root_s)
    cache_csv = work_root / "batches" / bid / "analysis" / "scatterer_stage1.csv"
    if cache_csv.exists() and cache_csv.stat().st_size > 100:
        df_c = pd.read_csv(cache_csv)
        return bid, df_c.to_dict(orient="records"), 0.0

    t0 = time.time()
    rng = np.random.default_rng(seed + abs(hash(bid)) % 100000)
    pq_path = work_root / "batches" / bid / "processed" / "transits_clean.parquet"
    df_tr = pd.read_parquet(pq_path)
    rows: List[Dict] = []
    for sid, grp in df_tr.groupby("source_id", sort=False):
        sid_i = int(sid)
        d_pc = dist_map.get(sid_i, 100.0)
        if not np.isfinite(d_pc) or d_pc <= 0:
            d_pc = 100.0
        r = analyze_single_star(
            grp,
            distance_pc=float(d_pc),
            rho_wf=0.0,
            n_time_slides=n_slides,
            rng=rng,
        )
        r["batch_id"] = bid
        r["role"] = role_map.get(sid_i, "unknown")
        rows.append(r)

    cache_csv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(cache_csv, index=False)
    return bid, rows, round(time.time() - t0, 2)


def _deep_slides_single_star(
    df_star: pd.DataFrame,
    ta_snr_obs: float,
    tb_snr_obs: float,
    k_slides: int = 50000,
    k_escalate: int = 200000,
    seed: int = 20261213,
) -> Dict[str, float | int]:
    """Run fast deep empirical time slides for Track A and Track B matching pipeline/models.py exactly."""
    df = df_star[df_star["hygiene_ok"]].sort_values("t_days").reset_index(drop=True)
    n_ok = len(df)
    if n_ok < 15:
        return {"deep_ta_p": 1.0, "deep_tb_p": 1.0, "deep_ta_k": 0, "deep_tb_k": 0}

    dt_yr = df["dt_yr"].to_numpy(dtype=np.float64)
    psi_deg = df["psi_deg"].to_numpy(dtype=np.float64)
    pfac = df["parallax_factor_al"].to_numpy(dtype=np.float64)
    w_al = df["w_al_mas"].to_numpy(dtype=np.float64)
    sig_w = df["sigma_al_formal_mas"].to_numpy(dtype=np.float64)
    g_flux = df["g_flux"].to_numpy(dtype=np.float64)
    sig_f = df["g_flux_error"].to_numpy(dtype=np.float64)
    g_med = float(np.nanmedian(df["g_mag"].to_numpy(dtype=np.float64))) if "g_mag" in df.columns else np.nan
    sigma_al_floor, sigma_g_floor_mmag = quiet_star_noise_floor(g_med)

    gates = df["gate_mode"].to_numpy(dtype=int)
    gclasses = df["g_class"].to_numpy(dtype=int)
    gate_dummies = []
    u_gates = np.unique(gates)
    if len(u_gates) > 1:
        ref_gate = u_gates[np.argmax([np.sum(gates == g) for g in u_gates])]
        for g in u_gates:
            if g != ref_gate and np.sum(gates == g) >= 2:
                gate_dummies.append((gates == g).astype(np.float64))
    u_gc = np.unique(gclasses)
    if len(u_gc) > 1:
        ref_gc = u_gc[np.argmax([np.sum(gclasses == c) for c in u_gc])]
        for c in u_gc:
            if c != ref_gc and np.sum(gclasses == c) >= 2:
                gate_dummies.append((gclasses == c).astype(np.float64))
    X_gate = np.column_stack(gate_dummies) if gate_dummies else None

    sig_w_eff = np.maximum(sig_w, sigma_al_floor)
    X1_base = build_astrometric_design_matrix(dt_yr, psi_deg, pfac, include_harmonics=True)
    X1 = np.column_stack([X1_base, X_gate]) if X_gate is not None else X1_base
    _, res_w1, _, Q_al = wls_fit(X1, w_al, sig_w_eff)

    _, res_f1, _, f0 = robust_baseline_flux(g_flux, sig_f, psi_deg)
    if X_gate is not None:
        _, res_fg, _, _ = wls_fit(np.column_stack([np.ones(n_ok), X_gate]), res_f1, sig_f)
        res_f1 = res_fg
    sig_f_floor = max(f0, 1e-12) * (sigma_g_floor_mmag / 1085.736)
    sig_f_eff = np.maximum(sig_f, sig_f_floor)
    sf_rel_eff = sig_f_eff / max(f0, 1e-12)

    sid = int(df["source_id"].iloc[0])
    rng = np.random.default_rng(seed + (sid % 10000000))

    # --- Deep Track A (exact fast check: only pairs with pair_astrom_z >= ta_thresh can exceed) ---
    deep_ta_p = 1.0
    deep_ta_k = 0
    if ta_snr_obs >= 5.0:
        pair_ids = df["pair_id"].to_numpy()
        in_pair = df["in_two_fov_pair"].to_numpy()
        gates = df["gate_mode"].to_numpy()
        gcls = df["g_class"].to_numpy()
        unique_pairs = np.unique(pair_ids[in_pair])
        Qr_al = Q_al @ res_w1
        ta_thresh = ta_snr_obs * (1.0 - 1e-12)

        hot_pair_indices: List[np.ndarray] = []
        for pid in unique_pairs:
            m = pair_ids == pid
            if np.sum(m) < 2:
                continue
            if len(np.unique(gates[m])) > 1 or len(np.unique(gcls[m])) > 1:
                continue
            h = np.where(m, 1.0, 0.0)
            hQh = float(h @ (Q_al @ h))
            if hQh > 1e-18:
                z_pair = abs(float(h @ Qr_al)) / np.sqrt(hQh)
                if z_pair >= ta_thresh:
                    hot_pair_indices.append(np.where(m)[0])

        if not hot_pair_indices:
            deep_ta_k = k_escalate
            deep_ta_p = 1.0 / (k_escalate + 1)
        else:
            ge_ta = 0
            k_target = k_slides
            inv_v = 1.0 / np.maximum(sig_f_eff ** 2, 1e-18)
            wf = inv_v * res_f1
            k_done = 0
            batch_k = 5000
            while k_done < k_target:
                cur = min(batch_k, k_target - k_done)
                # Random permutation indices for just the hot pair slots (exact distribution)
                # Draw unique indices per slide using argsort on small array or choice
                # Exact full permutation in chunks
                for _ in range(cur):
                    perm = rng.permutation(n_ok)
                    hit = False
                    for idx in hot_pair_indices:
                        pidx = perm[idx]
                        w_sum = float(np.sum(inv_v[pidx]))
                        f_hat = float(np.sum(wf[pidx]) / w_sum)
                        f_err = float(np.sqrt(1.0 / w_sum))
                        if f_hat / max(f_err, 1e-18) >= 3.0:
                            hit = True
                            break
                    if hit:
                        ge_ta += 1
                k_done += cur
                if ge_ta >= 50:
                    break
                if k_done == k_slides and ge_ta == 0 and k_escalate > k_slides:
                    k_target = k_escalate
            deep_ta_k = k_done
            deep_ta_p = float((1 + ge_ta) / (k_done + 1))

    # --- Deep Track B (with early exit once ge_tb >= 50, escalate to k_escalate if ge_tb == 0) ---
    deep_tb_p = 1.0
    deep_tb_k = 0
    if tb_snr_obs >= 5.0:
        f_rel_b = res_f1 / max(f0, 1e-12)
        illum_b = (f_rel_b / np.maximum(sf_rel_eff, 1e-9)) >= 2.5
        eta_b = np.where(illum_b, f_rel_b / (1.0 + np.maximum(f_rel_b, 0.0)), 0.0)
        n_pos = int(np.sum(eta_b > 0.0))
        if n_pos >= 3:
            eta_pos = eta_b[eta_b > 0.0]
            psi_rad_b = np.deg2rad(psi_deg)
            A_b = np.column_stack([np.sin(psi_rad_b), np.cos(psi_rad_b), dt_yr * np.sin(psi_rad_b), dt_yr * np.cos(psi_rad_b)])
            Qr_b = Q_al @ res_w1
            visits_b = df["visit_id"].to_numpy()
            tb_thresh = tb_snr_obs * (1.0 - 1e-12)
            tb_thresh_sq = tb_thresh ** 2
            eye4 = 1e-12 * np.eye(4)

            ge_tb = 0
            k_target = k_slides
            k_done = 0
            while k_done < k_target:
                # Choose n_pos distinct positions without replacement (exact equivalence to permuting eta_b)
                idx_p = rng.choice(n_ok, size=n_pos, replace=False)
                # Fast visit count check
                v_p = visits_b[idx_p]
                if len(np.unique(v_p)) >= 3:
                    H_sub = eta_pos[:, None] * A_b[idx_p]
                    Q_sub = Q_al[np.ix_(idx_p, idx_p)]
                    M_p = H_sub.T @ (Q_sub @ H_sub) + eye4
                    b_p = H_sub.T @ Qr_b[idx_p]
                    try:
                        th_p = np.linalg.solve(M_p, b_p)
                    except np.linalg.LinAlgError:
                        th_p = np.linalg.pinv(M_p) @ b_p
                    chi2_p = float(max(th_p @ b_p, 0.0))
                    if chi2_p >= tb_thresh_sq:
                        ge_tb += 1
                k_done += 1
                if ge_tb >= 50:
                    break
                if k_done == k_slides and ge_tb == 0 and k_escalate > k_slides:
                    k_target = k_escalate
            deep_tb_k = k_done
            deep_tb_p = float((1 + ge_tb) / (k_done + 1))

    return {
        "deep_ta_p": deep_ta_p,
        "deep_tb_p": deep_tb_p,
        "deep_ta_k": deep_ta_k,
        "deep_tb_k": deep_tb_k,
    }


def _worker_deep_star(task: Tuple) -> Dict:
    sid, df_star, ta_snr, tb_snr, k_slides, k_escalate = task
    res = _deep_slides_single_star(df_star, ta_snr, tb_snr, k_slides=k_slides, k_escalate=k_escalate)
    res["source_id"] = sid
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-33500-work"))
    ap.add_argument("--sample-csv", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-slides", type=int, default=200)
    ap.add_argument("--deep-k", type=int, default=50000)
    ap.add_argument("--deep-k-escalate", type=int, default=200000)
    ap.add_argument("--max-new-batches", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261213)
    args = ap.parse_args()

    t0 = time.time()
    sample_csv = args.sample_csv or (args.work_root / "00-sample" / "sample-33500.csv")
    out_dir = args.out_dir or (args.work_root / "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    df_sample = pd.read_csv(sample_csv)
    df_sample["source_id"] = df_sample["source_id"].astype(np.int64)
    dist_map = dict(zip(df_sample["source_id"].astype(int), df_sample["distance_pc"].astype(float)))
    role_map = dict(zip(df_sample["source_id"].astype(int), df_sample["role"].astype(str)))

    batch_dirs = sorted((args.work_root / "batches").glob("batch-*"))
    batch_ids = [b.name for b in batch_dirs if (b / "processed" / "transits_clean.parquet").exists()]

    uncached = [
        bid for bid in batch_ids
        if not ((args.work_root / "batches" / bid / "analysis" / "scatterer_stage1.csv").exists()
                and (args.work_root / "batches" / bid / "analysis" / "scatterer_stage1.csv").stat().st_size > 100)
    ]
    todo_uncached = uncached[: args.max_new_batches]
    if todo_uncached:
        print(
            f"[Scatterer] Stage 1 running {len(todo_uncached)} uncached batches "
            f"({len(batch_ids) - len(uncached)}/{len(batch_ids)} already cached, workers={args.workers})",
            flush=True,
        )
        tasks = [(bid, str(args.work_root), dist_map, role_map, args.n_slides, args.seed) for bid in todo_uncached]
        done_new = 0
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for bid, _, sec in pool.map(_run_batch_stage1, tasks):
                done_new += 1
                if done_new % 5 == 0 or done_new == len(todo_uncached):
                    print(
                        f"  [Stage 1] +{done_new}/{len(todo_uncached)} new batches "
                        f"({bid} in {sec:.1f}s, elapsed={time.time()-t0:.1f}s)",
                        flush=True,
                    )
        if len(todo_uncached) < len(uncached):
            rem = len(uncached) - len(todo_uncached)
            print(f"[Scatterer] Checkpointed cleanly ({rem} batches remaining). Re-run to continue.", flush=True)
            return

    print(f"[Scatterer] Loading all {len(batch_ids)} cached Stage 1 batches...", flush=True)
    all_rows_frames = [
        pd.read_csv(args.work_root / "batches" / bid / "analysis" / "scatterer_stage1.csv")
        for bid in batch_ids
    ]
    df = pd.concat(all_rows_frames, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    df["source_id"] = df["source_id"].astype(np.int64)
    ok_mask = df["status"] == "ok"
    n_ok = int(ok_mask.sum())
    print(f"[Scatterer] Stage 1 complete: {n_ok:,}/{len(df):,} ok stars in {time.time()-t0:.1f}s", flush=True)

    # Identify Stage 2 deep time-slide candidates:
    # Any ok star with r_al > 10 R_sun, mirror < 5 sigma, Gate 12 veto pass, SNR >= 5 sigma, and K=200 emp_p <= 0.02
    ta_mir_ok = df["mirror_dim_astrom_snr"].fillna(999.0) < 5.0
    tb_mir_ok = (df["mirror_track_b_snr"].fillna(999.0) < 5.0) & ta_mir_ok
    r_ok = df["r_al_over_rsun"].fillna(0.0) > 10.0
    gate12_ok = df["gate12_veto_pass"].fillna(True).astype(bool) if "gate12_veto_pass" in df.columns else pd.Series(True, index=df.index)

    need_deep_ta = ok_mask & r_ok & ta_mir_ok & gate12_ok & (df["track_a_astrom_snr"] >= 5.0) & (df["track_a_emp_p"] <= 0.02)
    need_deep_tb = ok_mask & r_ok & tb_mir_ok & gate12_ok & (df["track_b_snr"] >= 5.0) & (df["track_b_emp_p"] <= 0.02)
    need_deep = need_deep_ta | need_deep_tb
    deep_df = df[need_deep].copy()
    print(
        f"[Scatterer] Stage 2 deep slides (K={args.deep_k:,} -> {args.deep_k_escalate:,}) on "
        f"{len(deep_df)} survivors (TA={int(need_deep_ta.sum())}, TB={int(need_deep_tb.sum())})",
        flush=True,
    )

    df["track_a_emp_p_final"] = df["track_a_emp_p"].astype(float)
    df["track_b_emp_p_final"] = df["track_b_emp_p"].astype(float)
    df["deep_ta_k"] = args.n_slides
    df["deep_tb_k"] = args.n_slides

    if len(deep_df) > 0:
        t_d = time.time()
        deep_cache_path = out_dir / ".deep_slides_cache.json"
        deep_map: Dict[int, Dict] = {}
        if deep_cache_path.exists():
            try:
                raw_c = json.loads(deep_cache_path.read_text(encoding="utf-8"))
                deep_map = {int(k): v for k, v in raw_c.items()}
            except Exception:
                deep_map = {}

        deep_tasks = []
        for bid, bgrp in deep_df.groupby("batch_id"):
            needed_sids = [int(s) for s in bgrp["source_id"].astype(int).tolist() if int(s) not in deep_map]
            if not needed_sids:
                continue
            pq_path = args.work_root / "batches" / str(bid) / "processed" / "transits_clean.parquet"
            df_tr = pd.read_parquet(pq_path)
            sids_set = set(needed_sids)
            df_tr = df_tr[df_tr["source_id"].isin(sids_set)]
            by_sid = {int(s): g.copy() for s, g in df_tr.groupby("source_id")}
            for _, row in bgrp.iterrows():
                sid = int(row["source_id"])
                if sid in by_sid and sid not in deep_map:
                    ta_s = float(row["track_a_astrom_snr"]) if (row["track_a_astrom_snr"] >= 5.0 and row["track_a_emp_p"] <= 0.02) else 0.0
                    tb_s = float(row["track_b_snr"]) if (row["track_b_snr"] >= 5.0 and row["track_b_emp_p"] <= 0.02) else 0.0
                    deep_tasks.append((sid, by_sid[sid], ta_s, tb_s, args.deep_k, args.deep_k_escalate))

        if deep_tasks:
            print(
                f"  [Stage 2] Running {len(deep_tasks)} uncached deep-slide stars "
                f"({len(deep_map)} already cached, workers={args.workers})",
                flush=True,
            )
            done_s2 = 0
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
                for r in pool.imap_unordered(_worker_deep_star, deep_tasks) if hasattr(pool, "imap_unordered") else (
                    fut.result() for fut in concurrent.futures.as_completed([pool.submit(_worker_deep_star, t) for t in deep_tasks])
                ):
                    deep_map[int(r["source_id"])] = r
                    done_s2 += 1
                    if done_s2 % 25 == 0 or done_s2 == len(deep_tasks):
                        deep_cache_path.write_text(
                            json.dumps({str(k): v for k, v in deep_map.items()}), encoding="utf-8"
                        )
                        print(
                            f"  [Stage 2] {done_s2}/{len(deep_tasks)} done ({time.time()-t_d:.1f}s)",
                            flush=True,
                        )

        for idx in df.index[need_deep]:
            sid = int(df.at[idx, "source_id"])
            if sid in deep_map:
                dr = deep_map[sid]
                if dr["deep_ta_k"] > 0:
                    df.at[idx, "track_a_emp_p_final"] = dr["deep_ta_p"]
                    df.at[idx, "deep_ta_k"] = dr["deep_ta_k"]
                if dr["deep_tb_k"] > 0:
                    df.at[idx, "track_b_emp_p_final"] = dr["deep_tb_p"]
                    df.at[idx, "deep_tb_k"] = dr["deep_tb_k"]
        print(f"[Scatterer] Stage 2 deep slides done in {time.time()-t_d:.1f}s", flush=True)

    # Global BH FDR across all ok stars using refined final empirical p-values
    df["global_ta_bh_q"] = 1.0
    df["global_ta_fdr_pass"] = False
    df["global_tb_bh_q"] = 1.0
    df["global_tb_fdr_pass"] = False
    if ok_mask.any():
        pa, qa = benjamini_hochberg_fdr(df.loc[ok_mask, "track_a_emp_p_final"].to_numpy(dtype=float), q=0.01)
        pb, qb = benjamini_hochberg_fdr(df.loc[ok_mask, "track_b_emp_p_final"].to_numpy(dtype=float), q=0.01)
        df.loc[ok_mask, "global_ta_bh_q"] = qa
        df.loc[ok_mask, "global_ta_fdr_pass"] = pa
        df.loc[ok_mask, "global_tb_bh_q"] = qb
        df.loc[ok_mask, "global_tb_fdr_pass"] = pb

    ta_strict = ok_mask & r_ok & ta_mir_ok & gate12_ok & (df["track_a_astrom_snr"] >= 5.0) & df["global_ta_fdr_pass"]
    tb_strict = ok_mask & r_ok & tb_mir_ok & gate12_ok & (df["track_b_snr"] >= 5.0) & df["global_tb_fdr_pass"]
    strict_pass = ta_strict | tb_strict

    # Intermediate v0.2.1 tier (per-star emp_p < 0.01 + mirror veto + Gate 12 veto + r_AL > 10 R_sun)
    ta_p01_pre_g12 = ok_mask & r_ok & ta_mir_ok & (df["track_a_astrom_snr"] >= 5.0) & (df["track_a_emp_p_final"] < 0.01)
    tb_p01_pre_g12 = ok_mask & r_ok & tb_mir_ok & (df["track_b_snr"] >= 5.0) & (df["track_b_emp_p_final"] < 0.01)
    v020_p01_pre_g12 = ta_p01_pre_g12 | tb_p01_pre_g12
    ta_p01 = ta_p01_pre_g12 & gate12_ok
    tb_p01 = tb_p01_pre_g12 & gate12_ok
    v020_p01 = ta_p01 | tb_p01

    # Coupled astrometric-photometric (pre-mirror, emp_p < 0.05) & unvetoed v0.1.1 baseline
    coupled_p05 = ok_mask & r_ok & (
        ((df["track_a_astrom_snr"] >= 5.0) & (df["track_a_emp_p_final"] < 0.05))
        | ((df["track_b_snr"] >= 5.0) & (df["track_b_emp_p_final"] < 0.05))
    )
    unvetoed_5sig = ok_mask & r_ok & ((df["track_a_astrom_snr"] >= 5.0) | (df["track_b_snr"] >= 5.0))

    df["significance"] = np.maximum(
        np.where(ta_mir_ok & gate12_ok, df["track_a_astrom_snr"].fillna(0.0), 0.0),
        np.where(tb_mir_ok & gate12_ok, df["track_b_snr"].fillna(0.0), 0.0),
    )
    df["p_value"] = np.minimum(df["track_a_emp_p_final"], df["track_b_emp_p_final"])
    df["bh_q"] = np.minimum(df["global_ta_bh_q"], df["global_tb_bh_q"])
    df["fdr_pass"] = strict_pass
    df["v020_p01_mirror_pass"] = v020_p01

    df.to_csv(out_dir / "scatterer_all.csv", index=False)

    cand_cols = [
        "source_id", "batch_id", "role", "significance", "p_value", "bh_q", "fdr_pass",
        "track_a_astrom_snr", "track_a_phot_snr", "track_a_f_ev", "track_a_delta_al_mas",
        "track_a_emp_p", "track_a_emp_p_final", "deep_ta_k", "global_ta_bh_q",
        "track_b_snr", "track_b_emp_p", "track_b_emp_p_final", "deep_tb_k", "global_tb_bh_q",
        "mirror_dim_astrom_snr", "mirror_track_b_snr",
        "gate12_boundary_regime", "gate12_artefact_flag", "gate12_veto_pass",
        "frac_mixed_gate_transits", "rho_wf_gate0", "max_frel_illum", "max_frel_gated",
        "r_al_au", "r_al_over_rsun", "min_cross_section_au2",
        "m2_fixed_chi2_gain", "m2_lens_chi2_gain", "polarity_flip_score",
        "al_rms_m1_mas", "g_mmag_rms", "harm_amp3_mas", "harm_amp5_mas",
    ]
    keep_cols = [c for c in cand_cols if c in df.columns]

    df_strict = df[strict_pass][keep_cols].sort_values(["bh_q", "significance"], ascending=[True, False]).reset_index(drop=True)
    df_strict.to_csv(out_dir / "scatterer_candidates.csv", index=False)

    df_p01 = df[v020_p01][keep_cols].sort_values(["p_value", "significance"], ascending=[True, False]).reset_index(drop=True)
    df_p01.to_csv(out_dir / "scatterer_v020_p01_mirror.csv", index=False)

    n_g12_regime = int((ok_mask & df["gate12_boundary_regime"].fillna(False).astype(bool)).sum()) if "gate12_boundary_regime" in df.columns else 0
    n_g12_flagged = int((ok_mask & (~gate12_ok)).sum())

    summary = {
        "method": "scatterer",
        "pipeline_version": PIPELINE_VERSION,
        "n_stars_total": int(len(df)),
        "n_stars_ok": n_ok,
        "n_stage1_slides": args.n_slides,
        "n_stage2_survivors_deep_checked": int(len(deep_df)),
        "deep_k": args.deep_k,
        "deep_k_escalate": args.deep_k_escalate,
        "counts": {
            "unvetoed_5sig_ral10": int(unvetoed_5sig.sum()),
            "coupled_emp_p05_pre_mirror": int(coupled_p05.sum()),
            "v020_emp_p01_mirror_pre_gate12": int(v020_p01_pre_g12.sum()),
            "v021_gate12_vetoed_from_p01": int((v020_p01_pre_g12 & (~gate12_ok)).sum()),
            "v020_emp_p01_plus_mirror_veto": int(v020_p01.sum()),
            "v020_emp_p01_mirror_ta": int(ta_p01.sum()),
            "v020_emp_p01_mirror_tb": int(tb_p01.sum()),
            "strict_5sig_global_bh_q01_mirror": int(strict_pass.sum()),
            "strict_ta": int(ta_strict.sum()),
            "strict_tb": int(tb_strict.sum()),
            "n_gate12_boundary_regime_ok": n_g12_regime,
            "n_gate12_artefact_flagged_ok": n_g12_flagged,
        },
        "calibration_ok_medians": {
            "al_rms_m1_mas": round(float(df.loc[ok_mask, "al_rms_m1_mas"].median()), 4),
            "g_mmag_rms": round(float(df.loc[ok_mask, "g_mmag_rms"].median()), 3),
            "rho_wf_star": round(float(df.loc[ok_mask, "rho_wf_star"].median()), 4),
        },
        "by_role_strict": df_strict["role"].value_counts().to_dict() if len(df_strict) else {},
        "by_role_v020_p01_mirror": df_p01["role"].value_counts().to_dict() if len(df_p01) else {},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (out_dir / "scatterer_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
