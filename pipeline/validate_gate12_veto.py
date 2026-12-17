"""Validation suite for v0.2.1-gate12-veto (TDI Gate 12 / Gate 0 saturation-boundary veto).

Validates the live `pipeline.models.analyze_single_star` implementation across three pillars:
1. New-50k (`interim-83500`) scatterer hits: verifies 12/12 unexplained Gate 12 strict flags are
   killed, non-Gate-12 explained DR4 VARI/NSS stars are preserved, and quantifies the suppression
   of the G ~ 11.1-11.7 pileup across all 394 v0.2.0 p<0.01+mirror flags.
2. Frozen Phase II `pilot-5k` (`N = 4,728` ok stars, read-only): verifies zero degradation on
   `pos_microlens` (1/1), `pos_vim_*` (30/30 unvetoed), `neg_quiet_control` (0/267), and
   `inst_scanangle` (0/121), while collapsing `pilot_fgk_ms` Gate 12 false positives.
3. Synthetic real-signal scatterer injections (Track A & Track B, plus f=0 null) across both
   general quiet stars and stars inside the G in [11.2, 11.7] Gate 12 boundary.

Writes non-destructive output exclusively to `pilot-5k/validation/v0.2.1-gate12-veto-report.json`.
"""

from __future__ import annotations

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

from pipeline.config import (
    GATE12_MAX_GATED_FREL,
    GATE12_MAX_ILLUM_FREL,
    GATE12_MIN_MIXED_TRANSIT_FRAC,
    GATE12_MIN_UNIQUE_GATES,
    PIPELINE_VERSION,
)
from pipeline.models import analyze_single_star, benjamini_hochberg_fdr


def _eval_pilot_batch(args: Tuple[int, str, Dict[int, float], Dict[int, str], int, int]) -> List[Dict]:
    b, work_root_s, dist_map, role_map, n_slides, seed = args
    bid = f"batch-{b:03d}"
    rng = np.random.default_rng(seed + b * 1009)
    df_tr = pd.read_parquet(Path(work_root_s) / "batches" / bid / "processed" / "transits_clean.parquet")
    rows: List[Dict] = []
    for sid, grp in df_tr.groupby("source_id", sort=False):
        sid_i = int(sid)
        r = analyze_single_star(
            grp,
            distance_pc=float(dist_map.get(sid_i, 100.0)),
            rho_wf=0.0,
            n_time_slides=n_slides,
            rng=rng,
        )
        r["batch_id"] = bid
        r["role"] = role_map.get(sid_i, "unknown")
        rows.append(r)
    return rows


def validate_new50k_hits(interim_work: Path) -> Dict:
    """Re-run live analyze_single_star on all 24 strict hits and 394 v0.2.0 p<0.01+mirror hits."""
    audit24 = pd.read_csv(interim_work / "audit" / "scatterer_24_epoch_audit.csv")
    p01_394 = pd.read_csv(interim_work / "results" / "scatterer_v020_p01_mirror.csv")
    sample50 = pd.read_csv(interim_work / "00-sample" / "sample-new50k.csv")
    dist_map = dict(zip(sample50["source_id"].astype(int), sample50["distance_pc"].astype(float)))
    g_map = dict(zip(sample50["source_id"].astype(int), sample50["phot_g_mean_mag"].astype(float)))

    # 1. All 24 strict hits
    rows24: List[Dict] = []
    for bid, grp in audit24.groupby("batch_id"):
        df_tr = pd.read_parquet(interim_work / "batches" / str(bid) / "processed" / "transits_clean.parquet")
        for _, row in grp.iterrows():
            sid = int(row["source_id"])
            res = analyze_single_star(
                df_tr[df_tr["source_id"] == sid],
                distance_pc=float(dist_map.get(sid, 100.0)),
                rho_wf=0.0,
                n_time_slides=0,
            )
            res["verdict"] = str(row["verdict"])
            res["phot_g_mean_mag"] = float(row["phot_g_mean_mag"])
            res["known_classification"] = "" if pd.isna(row.get("known_classification")) else str(row["known_classification"])
            rows24.append(res)
    df24 = pd.DataFrame(rows24)
    unexp = df24[df24["verdict"] == "unexplained"]
    expl = df24[df24["verdict"] == "explained"]

    # 2. All 394 v0.2.0 p<0.01+mirror hits
    rows394: List[Dict] = []
    for bid, grp in p01_394.groupby("batch_id"):
        df_tr = pd.read_parquet(interim_work / "batches" / str(bid) / "processed" / "transits_clean.parquet")
        sids = set(grp["source_id"].astype(int))
        df_tr = df_tr[df_tr["source_id"].isin(sids)]
        for sid, sub in df_tr.groupby("source_id"):
            sid_i = int(sid)
            res = analyze_single_star(
                sub,
                distance_pc=float(dist_map.get(sid_i, 100.0)),
                rho_wf=0.0,
                n_time_slides=0,
            )
            res["phot_g_mean_mag"] = float(g_map.get(sid_i, np.nan))
            rows394.append(res)
    df394 = pd.DataFrame(rows394)
    in_g12_band = (df394["phot_g_mean_mag"] >= 11.1) & (df394["phot_g_mean_mag"] <= 11.75)

    return {
        "strict_24": {
            "total_before": int(len(df24)),
            "total_after": int(df24["gate12_veto_pass"].sum()),
            "unexplained_before": int(len(unexp)),
            "unexplained_killed": int((~unexp["gate12_veto_pass"]).sum()),
            "unexplained_after": int(unexp["gate12_veto_pass"].sum()),
            "explained_before": int(len(expl)),
            "explained_gate12_killed": int((~expl["gate12_veto_pass"]).sum()),
            "explained_after": int(expl["gate12_veto_pass"].sum()),
            "unexplained_stats": {
                "g_min": round(float(unexp["phot_g_mean_mag"].min()), 4),
                "g_max": round(float(unexp["phot_g_mean_mag"].max()), 4),
                "n_unique_gate_modes_min": int(unexp["n_unique_gate_modes"].min()),
                "frac_mixed_min": round(float(unexp["frac_mixed_gate_transits"].min()), 4),
                "frac_mixed_max": round(float(unexp["frac_mixed_gate_transits"].max()), 4),
                "rho_wf_gate0_min": round(float(unexp["rho_wf_gate0"].min()), 4),
                "rho_wf_gate0_max": round(float(unexp["rho_wf_gate0"].max()), 4),
                "gate0_flux_rms_ratio_min": round(float(unexp["gate0_flux_rms_ratio"].min()), 2),
                "gate0_flux_rms_ratio_max": round(float(unexp["gate0_flux_rms_ratio"].max()), 2),
                "max_frel_illum_max": round(float(unexp["max_frel_illum"].max()), 4),
                "max_frel_gated_max": round(float(unexp["max_frel_gated"].max()), 4),
            },
            "surviving_strict_source_ids": [int(s) for s in df24.loc[df24["gate12_veto_pass"], "source_id"].tolist()],
        },
        "v020_p01_394": {
            "total_before": int(len(df394)),
            "total_killed": int((~df394["gate12_veto_pass"]).sum()),
            "total_after": int(df394["gate12_veto_pass"].sum()),
            "g_11p1_to_11p75_before": int(in_g12_band.sum()),
            "g_11p1_to_11p75_killed": int((in_g12_band & (~df394["gate12_veto_pass"])).sum()),
            "g_11p1_to_11p75_after": int((in_g12_band & df394["gate12_veto_pass"]).sum()),
        },
    }


def validate_pilot5k(pilot_work: Path, n_slides: int = 200, seed: int = 20261209) -> Dict:
    """Validate all 4,728 ok stars in frozen pilot-5k with live v0.2.1-gate12-veto."""
    sample = pd.read_csv(pilot_work / "00-sample" / "sample-5k.csv")
    dist_map = dict(zip(sample["source_id"].astype(int), sample["distance_pc"].astype(float)))
    role_map = dict(zip(sample["source_id"].astype(int), sample["role"].astype(str)))

    tasks = [(b, str(pilot_work), dist_map, role_map, n_slides, seed) for b in range(1, 11)]
    rows: List[Dict] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:
        for batch_rows in ex.map(_eval_pilot_batch, tasks):
            rows.extend(batch_rows)

    df = pd.DataFrame(rows)
    df_ok = df[df["status"] == "ok"].copy().reset_index(drop=True)
    n_ok = int(len(df_ok))

    pass_a, q_a = benjamini_hochberg_fdr(df_ok["track_a_emp_p"].to_numpy(), q=0.01)
    pass_b, q_b = benjamini_hochberg_fdr(df_ok["track_b_emp_p"].to_numpy(), q=0.01)
    df_ok["global_ta_fdr_pass"] = pass_a
    df_ok["global_tb_fdr_pass"] = pass_b

    r_ok = df_ok["r_al_over_rsun"] > 10.0
    ta_mir = df_ok["mirror_dim_astrom_snr"] < 5.0
    tb_mir = (df_ok["mirror_track_b_snr"] < 5.0) & ta_mir
    g12_ok = df_ok["gate12_veto_pass"].astype(bool)

    tb_p01_v020 = r_ok & tb_mir & (df_ok["track_b_snr"] >= 5.0) & (df_ok["track_b_emp_p"] < 0.01)
    tb_p01_v021 = tb_p01_v020 & g12_ok
    tb_coupled_p05 = r_ok & (df_ok["track_b_snr"] >= 5.0) & (df_ok["track_b_emp_p"] < 0.05)
    tb_coupled_p05_v021 = tb_coupled_p05 & g12_ok

    def _by_role(mask: pd.Series) -> Dict[str, int]:
        if not mask.any():
            return {}
        return {str(k): int(v) for k, v in df_ok[mask].groupby("role").size().items()}

    pos_vim = df_ok["role"].str.startswith("pos_vim_")
    return {
        "n_stars_ok": n_ok,
        "n_gate12_boundary_regime": int(df_ok["gate12_boundary_regime"].sum()),
        "n_gate12_artefact_flagged": int(df_ok["gate12_artefact_flag"].sum()),
        "v020_tb_p01_mirror_total": int(tb_p01_v020.sum()),
        "v020_tb_p01_mirror_by_role": _by_role(tb_p01_v020),
        "v021_tb_p01_mirror_gate12_total": int(tb_p01_v021.sum()),
        "v021_tb_p01_mirror_gate12_by_role": _by_role(tb_p01_v021),
        "controls": {
            "neg_quiet_control_n": int((df_ok["role"] == "neg_quiet_control").sum()),
            "neg_quiet_control_v021_p01": int((tb_p01_v021 & (df_ok["role"] == "neg_quiet_control")).sum()),
            "inst_scanangle_n": int((df_ok["role"] == "inst_scanangle").sum()),
            "inst_scanangle_v021_p01": int((tb_p01_v021 & (df_ok["role"] == "inst_scanangle")).sum()),
            "pos_microlens_n": int((df_ok["role"] == "pos_microlens").sum()),
            "pos_microlens_v020_p01": int((tb_p01_v020 & (df_ok["role"] == "pos_microlens")).sum()),
            "pos_microlens_v021_p01": int((tb_p01_v021 & (df_ok["role"] == "pos_microlens")).sum()),
            "pos_vim_n": int(pos_vim.sum()),
            "pos_vim_gate12_vetoed": int((pos_vim & (~g12_ok)).sum()),
            "pos_vim_coupled_p05_v020": int((tb_coupled_p05 & pos_vim).sum()),
            "pos_vim_coupled_p05_v021": int((tb_coupled_p05_v021 & pos_vim).sum()),
            "pilot_fgk_ms_v020_p01": int((tb_p01_v020 & (df_ok["role"] == "pilot_fgk_ms")).sum()),
            "pilot_fgk_ms_v021_p01": int((tb_p01_v021 & (df_ok["role"] == "pilot_fgk_ms")).sum()),
        },
        "v021_survivors": df_ok.loc[
            tb_p01_v021,
            ["source_id", "role", "track_b_snr", "track_b_emp_p", "max_frel_illum", "max_frel_gated", "gate12_boundary_regime"],
        ].to_dict(orient="records"),
    }


def validate_injections(pilot_work: Path, n_hosts: int = 50, seed: int = 20261217) -> Dict:
    """Run real-signal Track A & Track B injections on general quiet and Gate-12-boundary stars."""
    frames = [
        pd.read_parquet(pilot_work / "batches" / f"batch-{b:03d}" / "processed" / "transits_clean.parquet")
        for b in range(1, 5)
    ]
    df_tr = pd.concat(frames, ignore_index=True)
    sample = pd.read_csv(pilot_work / "00-sample" / "sample-5k.csv")
    dist_map = dict(zip(sample["source_id"].astype(int), sample["distance_pc"].astype(float)))
    avail = set(df_tr["source_id"].astype(int).unique())
    quiet = sample[(sample["ruwe"].fillna(99) < 1.25) & (sample["role"].isin(["neg_quiet_control", "pilot_fgk_ms"]))]

    general_hosts = [int(s) for s in quiet["source_id"] if int(s) in avail][:n_hosts]
    g12_hosts = [
        int(s)
        for s in quiet[(quiet["phot_g_mean_mag"] >= 11.2) & (quiet["phot_g_mean_mag"] <= 11.7)]["source_id"]
        if int(s) in avail
    ][:n_hosts]

    by_sid = {int(s): g.copy() for s, g in df_tr[df_tr["source_id"].isin(set(general_hosts) | set(g12_hosts))].groupby("source_id")}
    rng = np.random.default_rng(seed)

    scenarios = [
        ("null_f0", "B", 0.00, 0.0),
        ("trackA_1AU_f08", "A", 0.08, 1.0),
        ("trackA_2AU_f05", "A", 0.05, 2.0),
        ("trackA_5AU_f03", "A", 0.03, 5.0),
        ("trackB_2AU_f05", "B", 0.05, 2.0),
        ("trackB_5AU_f03", "B", 0.03, 5.0),
    ]

    out: Dict[str, Dict] = {}
    for pool_name, hosts in [("general_quiet", general_hosts), ("g12_boundary_11p2_11p7", g12_hosts)]:
        pool_res: Dict[str, Dict] = {}
        for sc_name, track, f_inj, a_au in scenarios:
            n_tested = 0
            det_v020 = 0
            det_v021 = 0
            for sid in hosts:
                g = by_sid[sid].copy()
                clean = g[g["hygiene_ok"]]
                if len(clean) < 25:
                    continue
                d_pc = float(dist_map.get(sid, 120.0))
                f0_est = float(np.median(clean["g_flux"]))

                if f_inj > 0:
                    r_mas = 1000.0 * a_au / d_pc
                    phi = float(rng.uniform(0.0, 2.0 * np.pi))
                    if track == "A":
                        pairs = [
                            pid
                            for pid in clean.loc[clean["in_two_fov_pair"], "pair_id"].unique()
                            if clean.loc[clean["pair_id"] == pid, "gate_mode"].nunique() == 1
                            and clean.loc[clean["pair_id"] == pid, "g_class"].nunique() == 1
                        ]
                        if not pairs:
                            continue
                        pid_inj = int(rng.choice(pairs))
                        mask = (g["pair_id"] == pid_inj) & g["hygiene_ok"]
                        psi_p = np.deg2rad(g.loc[mask, "psi_deg"].to_numpy(dtype=float))
                        if np.max(np.abs(np.cos(psi_p - phi))) < 0.35:
                            phi = float(psi_p[0])
                        delta_mas = (f_inj / (1.0 + f_inj)) * r_mas * np.cos(psi_p - phi)
                        g.loc[mask, "g_flux"] = g.loc[mask, "g_flux"] + f_inj * f0_est
                        g.loc[mask, "w_al_mas"] = g.loc[mask, "w_al_mas"] + delta_mas
                    else:
                        u_vis = clean["visit_id"].unique()
                        if len(u_vis) < 10:
                            continue
                        vis_inj = rng.choice(u_vis, size=5, replace=False)
                        mask = g["visit_id"].isin(vis_inj) & g["hygiene_ok"]
                        psi_p = np.deg2rad(g.loc[mask, "psi_deg"].to_numpy(dtype=float))
                        delta_mas = (f_inj / (1.0 + f_inj)) * r_mas * np.cos(psi_p - phi)
                        g.loc[mask, "g_flux"] = g.loc[mask, "g_flux"] + f_inj * f0_est
                        g.loc[mask, "w_al_mas"] = g.loc[mask, "w_al_mas"] + delta_mas

                res = analyze_single_star(g, distance_pc=d_pc, rho_wf=0.0, n_time_slides=100, rng=rng)
                if res["status"] != "ok":
                    continue
                n_tested += 1
                if track == "A":
                    d20 = (res["track_a_astrom_snr"] >= 5.0) and (res["track_a_emp_p"] < 0.05) and res["track_a_mirror_veto_pass"]
                    d21 = d20 and res["gate12_veto_pass"]
                else:
                    d20 = (res["track_b_snr"] >= 5.0) and (res["track_b_emp_p"] < 0.05) and res["track_b_mirror_veto_pass"]
                    d21 = d20 and res["gate12_veto_pass"]
                if d20:
                    det_v020 += 1
                if d21:
                    det_v021 += 1

            pool_res[sc_name] = {
                "n_tested": n_tested,
                "det_v020": det_v020,
                "det_v021": det_v021,
                "retention_pct": round(100.0 * det_v021 / det_v020, 1) if det_v020 > 0 else (100.0 if f_inj > 0 else 0.0),
            }
        out[pool_name] = pool_res
    return out


def main() -> None:
    t0 = time.time()
    interim_work = Path("/home/antigravity/interim-83500-work")
    pilot_work = Path("/home/antigravity/pilot-5k-work")

    print("[1/3] Validating new-50k strict (24) and v0.2.0 p<0.01+mirror (394) hits...", flush=True)
    res_50k = validate_new50k_hits(interim_work)
    print(f"      strict_24: unexp {res_50k['strict_24']['unexplained_before']} -> {res_50k['strict_24']['unexplained_after']} "
          f"(killed {res_50k['strict_24']['unexplained_killed']}/{res_50k['strict_24']['unexplained_before']}); "
          f"p01_394: {res_50k['v020_p01_394']['total_before']} -> {res_50k['v020_p01_394']['total_after']}", flush=True)

    print("[2/3] Validating full frozen pilot-5k (4,728 ok stars, K=200)...", flush=True)
    res_pilot = validate_pilot5k(pilot_work, n_slides=200)
    print(f"      pilot-5k: v020 p01={res_pilot['v020_tb_p01_mirror_total']} -> v021 p01={res_pilot['v021_tb_p01_mirror_gate12_total']} "
          f"| controls={res_pilot['controls']}", flush=True)

    print("[3/3] Validating Track A & Track B synthetic injections (general quiet + G=11.2-11.7 boundary)...", flush=True)
    res_inj = validate_injections(pilot_work, n_hosts=50)

    report = {
        "pipeline_version": PIPELINE_VERSION,
        "veto_rule": {
            "gate12_boundary_regime": (
                f"has_gate0_and_gate12 AND n_unique_gate_modes >= {GATE12_MIN_UNIQUE_GATES} "
                f"AND frac_mixed_gate_transits >= {GATE12_MIN_MIXED_TRANSIT_FRAC}"
            ),
            "gate12_artefact_flag": (
                f"gate12_boundary_regime AND max_frel_illum < {GATE12_MAX_ILLUM_FREL} "
                f"AND max_frel_gated < {GATE12_MAX_GATED_FREL}"
            ),
            "gate12_veto_pass": "NOT gate12_artefact_flag",
        },
        "new_50k_validation": res_50k,
        "pilot_5k_validation": res_pilot,
        "injection_validation": res_inj,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    out_path = REPO_ROOT / "pilot-5k" / "validation" / "v0.2.1-gate12-veto-report.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
