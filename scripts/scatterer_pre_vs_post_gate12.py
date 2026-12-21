"""Compute pre- vs. post-Gate-12 strict scatterer counts (v0.2.0 vs v0.2.1-gate12-veto).

Uses the exact same Stage 1 scatterer outputs (scatterer_all.csv) and deep time-slide
function (_deep_slides_single_star) from scripts/run_scatterer_interim.py so that the
global Benjamini-Hochberg FDR q < 0.01 bar is evaluated both WITHOUT Gate 12 veto (v0.2.0)
and WITH Gate 12 veto (v0.2.1).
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

from pipeline.models import benjamini_hochberg_fdr
from scripts.run_scatterer_interim import _deep_slides_single_star


def _worker(task: Tuple) -> Dict:
    sid, df_star, ta_snr, tb_snr, k_slides, k_esc = task
    r = _deep_slides_single_star(df_star, ta_snr, tb_snr, k_slides=k_slides, k_escalate=k_esc)
    r["source_id"] = sid
    return r


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--deep-k", type=int, default=50000)
    ap.add_argument("--deep-k-escalate", type=int, default=200000)
    args = ap.parse_args()

    t0 = time.time()
    df = pd.read_csv(args.out_dir / "scatterer_all.csv")
    df["source_id"] = df["source_id"].astype(np.int64)
    ok_mask = df["status"] == "ok"
    r_ok = df["r_al_over_rsun"].fillna(0.0) > 10.0
    ta_mir_ok = df["mirror_dim_astrom_snr"].fillna(999.0) < 5.0
    tb_mir_ok = (df["mirror_track_b_snr"].fillna(999.0) < 5.0) & ta_mir_ok
    gate12_ok = df["gate12_veto_pass"].fillna(True).astype(bool)

    # Gate-12-killed stars that would have entered Stage 2 deep slides under v0.2.0
    g12_need_ta = ok_mask & r_ok & ta_mir_ok & (~gate12_ok) & (df["track_a_astrom_snr"] >= 5.0) & (df["track_a_emp_p"] <= 0.02)
    g12_need_tb = ok_mask & r_ok & tb_mir_ok & (~gate12_ok) & (df["track_b_snr"] >= 5.0) & (df["track_b_emp_p"] <= 0.02)
    g12_need = g12_need_ta | g12_need_tb
    g12_df = df[g12_need].copy()
    print(f"[Gate12 cmp] Running deep slides (K={args.deep_k:,}->{args.deep_k_escalate:,}) on {len(g12_df)} Gate-12-vetoed Stage-2 stars (TA={int(g12_need_ta.sum())}, TB={int(g12_need_tb.sum())})", flush=True)

    cache_path = args.out_dir / ".gate12_killed_deep_cache.json"
    deep_map: Dict[int, Dict] = {}
    if cache_path.exists():
        deep_map = {int(k): v for k, v in json.loads(cache_path.read_text(encoding="utf-8")).items()}

    tasks = []
    for bid, bgrp in g12_df.groupby("batch_id"):
        needed = [int(s) for s in bgrp["source_id"].astype(int).tolist() if int(s) not in deep_map]
        if not needed:
            continue
        df_tr = pd.read_parquet(args.work_root / "batches" / str(bid) / "processed" / "transits_clean.parquet")
        df_tr = df_tr[df_tr["source_id"].isin(set(needed))]
        by_sid = {int(s): g.copy() for s, g in df_tr.groupby("source_id")}
        for _, row in bgrp.iterrows():
            sid = int(row["source_id"])
            if sid in by_sid and sid not in deep_map:
                ta_s = float(row["track_a_astrom_snr"]) if (row["track_a_astrom_snr"] >= 5.0 and row["track_a_emp_p"] <= 0.02) else 0.0
                tb_s = float(row["track_b_snr"]) if (row["track_b_snr"] >= 5.0 and row["track_b_emp_p"] <= 0.02) else 0.0
                tasks.append((sid, by_sid[sid], ta_s, tb_s, args.deep_k, args.deep_k_escalate))

    if tasks:
        done = 0
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for r in pool.map(_worker, tasks):
                deep_map[int(r["source_id"])] = r
                done += 1
                if done % 50 == 0 or done == len(tasks):
                    cache_path.write_text(json.dumps({str(k): v for k, v in deep_map.items()}), encoding="utf-8")
                    print(f"  [Gate12 cmp] {done}/{len(tasks)} done ({time.time()-t0:.1f}s)", flush=True)

    # Build pre-Gate-12 empirical p-values
    ta_p_pre = df["track_a_emp_p_final"].to_numpy(dtype=float).copy()
    tb_p_pre = df["track_b_emp_p_final"].to_numpy(dtype=float).copy()
    zero_exc_200k = set()
    p_zero_thresh = 1.5 / (args.deep_k_escalate + 1.0)
    for idx in df.index[g12_need]:
        sid = int(df.at[idx, "source_id"])
        dr = deep_map.get(sid)
        if not dr:
            continue
        if dr["deep_ta_k"] > 0:
            ta_p_pre[idx] = dr["deep_ta_p"]
            if dr["deep_ta_k"] >= args.deep_k_escalate and dr["deep_ta_p"] <= p_zero_thresh:
                zero_exc_200k.add(sid)
        if dr["deep_tb_k"] > 0:
            tb_p_pre[idx] = dr["deep_tb_p"]
            if dr["deep_tb_k"] >= args.deep_k_escalate and dr["deep_tb_p"] <= p_zero_thresh:
                zero_exc_200k.add(sid)

    # Pre-Gate-12 BH FDR (using exact ok stars)
    pa_pre, qa_pre = benjamini_hochberg_fdr(ta_p_pre[ok_mask.to_numpy()], q=0.01)
    pb_pre, qb_pre = benjamini_hochberg_fdr(tb_p_pre[ok_mask.to_numpy()], q=0.01)
    ta_pass_pre = np.zeros(len(df), dtype=bool)
    tb_pass_pre = np.zeros(len(df), dtype=bool)
    ta_pass_pre[ok_mask.to_numpy()] = pa_pre
    tb_pass_pre[ok_mask.to_numpy()] = pb_pre

    ta_strict_pre = ok_mask & r_ok & ta_mir_ok & (df["track_a_astrom_snr"] >= 5.0) & ta_pass_pre
    tb_strict_pre = ok_mask & r_ok & tb_mir_ok & (df["track_b_snr"] >= 5.0) & tb_pass_pre
    strict_pre = ta_strict_pre | tb_strict_pre

    post_strict = df["fdr_pass"].astype(bool)
    killed_from_strict = strict_pre & (~gate12_ok)
    dropped_bh_rank = strict_pre & gate12_ok & (~post_strict)
    killed_sids = set(df.loc[killed_from_strict, "source_id"].astype(int).tolist())

    out = {
        "pre_gate12_strict_total": int(strict_pre.sum()),
        "pre_gate12_strict_ta": int(ta_strict_pre.sum()),
        "pre_gate12_strict_tb": int(tb_strict_pre.sum()),
        "gate12_killed_from_strict": int(killed_from_strict.sum()),
        "gate12_zero_exceed_at_200k": int(len(killed_sids & zero_exc_200k)),
        "non_gate12_dropped_bh_rank_after_veto": int(dropped_bh_rank.sum()),
        "post_gate12_strict_total": int(post_strict.sum()),
        "post_gate12_strict_ta": int((post_strict & df["global_ta_fdr_pass"].astype(bool) & r_ok & ta_mir_ok & (df["track_a_astrom_snr"] >= 5.0)).sum()),
        "post_gate12_strict_tb": int((post_strict & df["global_tb_fdr_pass"].astype(bool) & r_ok & tb_mir_ok & (df["track_b_snr"] >= 5.0)).sum()),
        "n_gate12_stage2_checked": int(len(g12_df)),
        "deep_k_gate12_cmp": args.deep_k,
        "deep_k_escalate_gate12_cmp": args.deep_k_escalate,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (args.out_dir / "scatterer_pre_vs_post_gate12.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
