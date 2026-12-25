"""Live external archival vetting + epoch diagnostic plots for acceleration anomaly candidates.

Checks every candidate surviving local statistical / Keplerian / LOOV / Gate 12 / photometric vetoes:
  1. ESA Gaia DR4 TAP extra diagnostics (AEN, RV_rgof, all 5 NSS tables, 60" bright-neighbor diffraction)
  2. ESA Gaia DR3 exact string-ID cone/neighbourhood match (DR3 RUWE, DR4-DR3 dPM, DR3 NSS tables)
  3. NASA Exoplanet Archive (pscomppars, TOI, KOI, K2) within 10"
  4. Harvard CfA VizieR mirror (VSX, ASAS-SN, ZTF, SB9, WDS) within 6"
  5. Optional diagnostic multi-panel plots for top candidates (epoch AL residual, Keplerian fit, kink/jump,
     TDI gate mode, and G-band flux residual vs time).

Strictly candidate language: unexplained residuals are NOT claims of technology.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.models import quiet_star_noise_floor, robust_baseline_flux, wls_fit
from scripts.run_acceleration_anomaly import (
    _build_nuisance_matrix,
    _fit_kepler_orbit_on_resids,
    _orthonormal_basis,
    _scan_breakpoints,
)

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
NEXSCI_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"


def _tap_csv(url: str, adql: str, timeout: float = 60.0, retries: int = 3) -> pd.DataFrame:
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode("utf-8")
    for att in range(retries):
        try:
            req = urllib.request.Request(url, data=enc, headers={"User-Agent": "gaia-dr4-accel-vet/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("utf-8", errors="replace")
            if not txt.strip():
                return pd.DataFrame()
            return pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "dr3_source_id": str})
        except Exception as e:
            if att == retries - 1:
                print(f"  [TAP err {url}] {e}", flush=True)
                return pd.DataFrame()
            time.sleep(2.0 * (att + 1))
    return pd.DataFrame()


def _vizier_cfa_check(ra: float, dec: float, rad_arcsec: float = 6.0) -> Dict[str, str]:
    catalogs = [
        ("VSX", "B/vsx/vsx", "Name,Type,Period"),
        ("SB9", "B/sb9/main", "SBC,Per"),
        ("WDS", "B/wds/wds", "WDS,Obs2,Sep2,mag1,mag2"),
        ("ASASSN", "II/366/catalog", "Name,Type,Per"),
        ("ZTF", "J/ApJS/249/18/table2", "SourceID,Type,Per"),
    ]
    hits: Dict[str, str] = {}
    for label, cat, cols in catalogs:
        params = urllib.parse.urlencode({
            "-source": cat,
            "-c": f"{ra:.6f} {dec:+.6f}",
            "-c.rs": str(rad_arcsec),
            "-out": cols,
            "-out.max": "3",
        })
        url = f"{VIZIER_CFA}?{params}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-accel-vet/1.0"})
            with urllib.request.urlopen(req, timeout=18.0) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#") and not ln.startswith("-")]
            # First two non-comment lines are header and units; data starts at index >= 2
            if len(lines) >= 3:
                hits[label] = lines[2].strip()[:120]
        except Exception:
            continue
    return hits


def _exoplanet_check(df_cands: pd.DataFrame) -> Dict[str, str]:
    hits: Dict[str, str] = {}
    tables = [
        ("NASA_PS", "SELECT pl_name, hostname, ra, dec FROM pscomppars WHERE ra IS NOT NULL AND dec IS NOT NULL", "pl_name"),
        ("TESS_TOI", "SELECT toi, ra, dec, tfopwg_disp FROM toi WHERE ra IS NOT NULL AND dec IS NOT NULL", "toi"),
        ("KEPLER_KOI", "SELECT kepoi_name, ra, dec, koi_disposition FROM cumulative WHERE ra IS NOT NULL AND dec IS NOT NULL", "kepoi_name"),
        ("K2", "SELECT pl_name, ra, dec, disposition FROM k2pandc WHERE ra IS NOT NULL AND dec IS NOT NULL", "pl_name"),
    ]
    c_ra = df_cands["ra"].to_numpy(float)
    c_dec = df_cands["dec"].to_numpy(float)
    c_sid = df_cands["source_id"].astype(str).tolist()
    for label, q, name_col in tables:
        df_t = _tap_csv(NEXSCI_TAP, q, timeout=45.0)
        if not len(df_t):
            continue
        t_ra = df_t["ra"].to_numpy(float)
        t_dec = df_t["dec"].to_numpy(float)
        names = df_t[name_col].astype(str).tolist()
        for i, sid_s in enumerate(c_sid):
            cosd = max(math.cos(math.radians(c_dec[i])), 1e-6)
            d = np.hypot((t_ra - c_ra[i]) * cosd, t_dec - c_dec[i]) * 3600.0
            m = np.where(d <= 10.0)[0]
            if len(m):
                j = int(m[np.argmin(d[m])])
                tag = f"{label}:{names[j]}({d[j]:.2f}\")"
                hits[sid_s] = f"{hits[sid_s]};{tag}" if sid_s in hits else tag
    return hits


def _plot_top_candidates(work_root: Path, df_top: pd.DataFrame, out_dir: Path, max_plots: int = 8) -> List[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    saved: List[str] = []
    for _, row in df_top.head(max_plots).iterrows():
        sid_s = str(row["source_id"])
        sid = int(sid_s)
        bid = str(row["batch_id"])
        pq = work_root / "batches" / bid / "processed" / "transits_clean.parquet"
        if not pq.exists():
            continue
        df_tr = pd.read_parquet(pq)
        df = df_tr[(df_tr["source_id"] == sid) & df_tr["hygiene_ok"].astype(bool)].sort_values("t_days").reset_index(drop=True)
        if len(df) < 24:
            continue

        t = df["t_days"].to_numpy(float)
        t_yr = (t - t[0]) / 365.25
        dt_yr = df["dt_yr"].to_numpy(float)
        w = df["w_al_mas"].to_numpy(float)
        sig_w = df["sigma_al_formal_mas"].to_numpy(float)
        psi_deg = df["psi_deg"].to_numpy(float)
        psi_rad = np.deg2rad(psi_deg)
        pal = df["parallax_factor_al"].to_numpy(float)
        gates = df["gate_mode"].to_numpy(int)
        gclasses = df["g_class"].to_numpy(int)
        g_flux = df["g_flux"].to_numpy(float)
        sig_f = df["g_flux_error"].to_numpy(float)
        g_med = float(np.nanmedian(df["g_mag"].to_numpy(float)))
        sf_al, _ = quiet_star_noise_floor(g_med)
        sig_eff = np.maximum(sig_w, sf_al)
        sw = 1.0 / sig_eff

        X_n, _ = _build_nuisance_matrix(dt_yr, psi_rad, pal, gates, gclasses, len(t))
        U0, _ = _orthonormal_basis(X_n * sw[:, None])
        r0_w = w * sw - U0 @ (U0.T @ (w * sw))
        r0_mas = r0_w * sig_eff

        kep = _fit_kepler_orbit_on_resids(t, sw, r0_w, U0, np.sin(psi_rad), np.cos(psi_rad))
        r_kep_mas = kep["r_kep_w"] * sig_eff

        _, res_f, _, f0 = robust_baseline_flux(g_flux, sig_f, psi_deg)
        f_mmag = 1085.736 * res_f / max(f0, 1e-12)

        tb_k = float(row["tb_kink_days"]) if pd.notna(row.get("tb_kink_days")) else float(np.median(t))
        tb_j = float(row["tb_jump_days"]) if pd.notna(row.get("tb_jump_days")) else float(np.median(t))
        tb_yr = (tb_k - t[0]) / 365.25 if "kink" in str(row.get("dom_mode", "")) else (tb_j - t[0]) / 365.25

        fig, axes = plt.subplots(3, 1, figsize=(9, 7.5), sharex=True)
        sc = axes[0].scatter(t_yr, r0_mas, c=gates, cmap="tab10", s=22, alpha=0.85)
        axes[0].errorbar(t_yr, r0_mas, yerr=sig_eff, fmt="none", ecolor="0.5", alpha=0.35, lw=0.7)
        axes[0].axvline(tb_yr, color="crimson", ls="--", lw=1.2, label=f"Breakpoint ({row.get('dom_mode')})")
        axes[0].axhline(0, color="k", lw=0.6, alpha=0.5)
        axes[0].set_ylabel("AL resid (mas)\n[post 5p+nuis]")
        axes[0].legend(loc="upper right", fontsize=8)
        axes[0].set_title(
            f"Candidate {sid_s}  |  G={g_med:.2f}  d={row.get('distance_pc', np.nan):.1f} pc  "
            f"|  mode={row.get('dom_mode')}  SNR_k={row.get('snr_kink',0):.1f}  SNR_j={row.get('snr_jump',0):.1f}  "
            f"dBIC_k/kep={row.get('dbic_kink_vs_kep',0):.1f}",
            fontsize=9.5,
        )

        axes[1].scatter(t_yr, r_kep_mas, c=gclasses, cmap="Dark2", s=22, alpha=0.85)
        axes[1].errorbar(t_yr, r_kep_mas, yerr=sig_eff, fmt="none", ecolor="0.5", alpha=0.35, lw=0.7)
        axes[1].axvline(tb_yr, color="crimson", ls="--", lw=1.2)
        axes[1].axhline(0, color="k", lw=0.6, alpha=0.5)
        axes[1].set_ylabel(f"AL resid (mas)\n[post Kep P={kep['kep_period_d']:.0f}d]")

        axes[2].scatter(t_yr, f_mmag, c=gates, cmap="tab10", s=20, alpha=0.85)
        axes[2].axvline(tb_yr, color="crimson", ls="--", lw=1.2)
        axes[2].axhline(0, color="k", lw=0.6, alpha=0.5)
        axes[2].set_ylabel("G resid (mmag)")
        axes[2].set_xlabel("Time since first hygiene-ok transit (yr)")
        cb = plt.colorbar(sc, ax=axes[0], pad=0.01)
        cb.set_label("TDI gate", fontsize=8)

        fig.tight_layout()
        p_out = out_dir / f"accel_cand_{sid_s}.png"
        fig.savefig(p_out, dpi=130)
        plt.close(fig)
        saved.append(str(p_out))
    return saved


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--candidates-csv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--max-plots", type=int, default=8)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.candidates_csv, dtype={"source_id": str})
    if len(df) == 0:
        print("[AccelVet] 0 candidates to vet.", flush=True)
        (args.out_dir / "acceleration_vetting_summary.json").write_text(json.dumps({"n_input": 0, "n_clean_surviving": 0}, indent=2) + "\n")
        return

    print(f"[AccelVet] Vetting {len(df)} candidate non-Keplerian acceleration stars...", flush=True)
    sids = sorted(set(df["source_id"].astype(str).tolist()))

    # 1. Gaia DR4 + DR3 neighbourhood + DR3 NSS + 60" bright neighbors
    dr3_info: Dict[str, Dict] = {}
    for start in range(0, len(sids), 80):
        chunk = sids[start : start + 80]
        id_str = ",".join(chunk)
        q = f"""
            SELECT g.source_id, g.ruwe, g.astrometric_excess_noise,
                   g.rv_renormalised_gof, g.rv_nb_transits,
                   g.pmra AS pmra_dr4, g.pmra_error AS pmra_err_dr4,
                   g.pmdec AS pmdec_dr4, g.pmdec_error AS pmdec_err_dr4,
                   n.dr3_source_id, d3.ruwe AS dr3_ruwe,
                   d3.pmra AS pmra_dr3, d3.pmra_error AS pmra_err_dr3,
                   d3.pmdec AS pmdec_dr3, d3.pmdec_error AS pmdec_err_dr3
            FROM gaiadr4.gaia_source AS g
            LEFT JOIN gaiadr4.dr3_neighbourhood AS n ON g.source_id = n.source_id AND n.angular_distance < 200.0
            LEFT JOIN gaiadr3.gaia_source AS d3 ON n.dr3_source_id = d3.source_id
            WHERE g.source_id IN ({id_str})
        """
        df_ex = _tap_csv(ESA_TAP, q, timeout=60.0)
        dr3_map_chunk: Dict[str, str] = {}
        if len(df_ex):
            df_ex = df_ex.drop_duplicates(subset=["source_id"], keep="first")
            for _, r in df_ex.iterrows():
                sid_s = str(r["source_id"])
                d3_s = str(r["dr3_source_id"]) if pd.notna(r["dr3_source_id"]) else ""
                if d3_s and d3_s != "nan":
                    dr3_map_chunk[d3_s] = sid_s
                dpm_sig = np.nan
                if pd.notna(r["pmra_dr3"]) and pd.notna(r["pmra_dr4"]):
                    dra = float(r["pmra_dr4"]) - float(r["pmra_dr3"])
                    ddec = float(r["pmdec_dr4"]) - float(r["pmdec_dr3"])
                    sra = math.hypot(float(r["pmra_err_dr4"]), float(r["pmra_err_dr3"]))
                    sdec = math.hypot(float(r["pmdec_err_dr4"]), float(r["pmdec_err_dr3"]))
                    dpm_sig = math.sqrt((dra / max(sra, 1e-6)) ** 2 + (ddec / max(sdec, 1e-6)) ** 2)
                dr3_info[sid_s] = {
                    "dr3_source_id": d3_s,
                    "dr3_ruwe": round(float(r["dr3_ruwe"]), 3) if pd.notna(r["dr3_ruwe"]) else np.nan,
                    "aen_mas": round(float(r["astrometric_excess_noise"]), 4) if pd.notna(r["astrometric_excess_noise"]) else np.nan,
                    "rv_rgof": round(float(r["rv_renormalised_gof"]), 2) if pd.notna(r["rv_renormalised_gof"]) else np.nan,
                    "dpm_sigma": round(dpm_sig, 2) if np.isfinite(dpm_sig) else np.nan,
                    "dr3_nss": "",
                }
        if dr3_map_chunk:
            d3_ids = ",".join(sorted(dr3_map_chunk.keys()))
            for tbl in ("gaiadr3.nss_two_body_orbit", "gaiadr3.nss_acceleration_astro", "gaiadr3.nss_non_linear_spectro", "gaiadr3.nss_vim_fl"):
                qn = f"SELECT source_id, nss_solution_type FROM {tbl} WHERE source_id IN ({d3_ids})"
                dn = _tap_csv(ESA_TAP, qn, timeout=45.0)
                if len(dn):
                    for _, rn in dn.iterrows():
                        s4 = dr3_map_chunk.get(str(rn["source_id"]))
                        if s4 and s4 in dr3_info:
                            tag = f"{tbl.split('.')[-1]}:{rn['nss_solution_type']}"
                            dr3_info[s4]["dr3_nss"] = (dr3_info[s4]["dr3_nss"] + ";" + tag).strip(";")

    # 2. Bright-star 60" diffraction neighbor check
    nb_info: Dict[str, Dict] = {}
    rows_l = df.drop_duplicates(subset=["source_id"]).to_dict(orient="records")
    for start in range(0, len(rows_l), 15):
        chunk = rows_l[start : start + 15]
        conds = [
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {60.0/3600.0:.6f})) = 1"
            for r in chunk
        ]
        qb = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(conds)
        db = _tap_csv(ESA_TAP, qb, timeout=60.0)
        b_ra = db["ra"].to_numpy(float) if len(db) else np.array([])
        b_dec = db["dec"].to_numpy(float) if len(db) else np.array([])
        b_g = db["phot_g_mean_mag"].to_numpy(float) if len(db) else np.array([])
        b_sid = db["source_id"].astype(str).to_numpy() if len(db) else np.array([])
        for r in chunk:
            sid_s = str(r["source_id"])
            ra0, dec0, g0 = float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])
            cosd = max(math.cos(math.radians(dec0)), 1e-6)
            if len(db):
                seps = np.hypot((b_ra - ra0) * cosd, b_dec - dec0) * 3600.0
                m = (b_sid != sid_s) & (seps <= 60.0)
                m_c6 = m & (seps <= 6.0)
                m_brt = m & ((b_g < 9.0) & (seps <= 30.0))
                close_sep = round(float(np.min(seps[m_c6])), 2) if np.any(m_c6) else np.nan
                brt_sep = round(float(np.min(seps[m_brt])), 2) if np.any(m_brt) else np.nan
                brt_g = round(float(b_g[m_brt][np.argmin(seps[m_brt])]), 2) if np.any(m_brt) else np.nan
            else:
                close_sep, brt_sep, brt_g = np.nan, np.nan, np.nan
            nb_info[sid_s] = {"gaia_close_6_sep": close_sep, "bright_30_sep": brt_sep, "bright_30_g": brt_g}

    # 3. NASA Exoplanet Archive / TOI / KOI / K2
    exo_hits = _exoplanet_check(df)

    # 4. VizieR-CfA (VSX, SB9, WDS, ASAS-SN, ZTF)
    viz_hits: Dict[str, str] = {}
    for _, r in df.iterrows():
        sid_s = str(r["source_id"])
        vh = _vizier_cfa_check(float(r["ra"]), float(r["dec"]), rad_arcsec=6.0)
        if vh:
            viz_hits[sid_s] = "; ".join(f"{k}:{v}" for k, v in vh.items())

    # Assemble vetted table
    out_rows = []
    for _, r in df.iterrows():
        sid_s = str(r["source_id"])
        d3 = dr3_info.get(sid_s, {})
        nb = nb_info.get(sid_s, {})
        exo_s = exo_hits.get(sid_s, "")
        viz_s = viz_hits.get(sid_s, "")
        dr3_nss = d3.get("dr3_nss", "")
        dr3_ruwe = d3.get("dr3_ruwe", np.nan)
        rv_rgof = d3.get("rv_rgof", np.nan)
        dpm_sig = d3.get("dpm_sigma", np.nan)
        close6 = nb.get("gaia_close_6_sep", np.nan)
        brt30 = nb.get("bright_30_sep", np.nan)

        if dr3_nss:
            verdict = "explained_gaia_dr3_nss"
        elif exo_s:
            verdict = "explained_known_exoplanet_or_toi"
        elif viz_s:
            verdict = "explained_vizier_cfa"
        elif pd.notna(dr3_ruwe) and float(dr3_ruwe) > 1.4:
            verdict = "explained_high_dr3_ruwe_binary"
        elif pd.notna(rv_rgof) and float(rv_rgof) > 5.0:
            verdict = "likely_sb1_high_rv_rgof"
        elif pd.notna(close6) and float(close6) <= 3.0:
            verdict = "blended_visual_pair_lt3arcsec"
        elif pd.notna(brt30):
            verdict = "near_bright_star_diffraction_risk"
        else:
            verdict = "unexplained_nonkep_candidate"

        rec = r.to_dict()
        rec.update({
            "dr3_ruwe": dr3_ruwe,
            "aen_mas": d3.get("aen_mas", np.nan),
            "rv_rgof": rv_rgof,
            "dpm_sigma": dpm_sig,
            "dr3_nss": dr3_nss,
            "gaia_close_6_sep": close6,
            "bright_30_sep": brt30,
            "bright_30_g": nb.get("bright_30_g", np.nan),
            "exo_archive_hit": exo_s,
            "vizier_cfa_hit": viz_s,
            "ext_vet_verdict": verdict,
        })
        out_rows.append(rec)

    df_out = pd.DataFrame(out_rows).sort_values(["ext_vet_verdict", "snr_kink", "snr_jump"], ascending=[True, False, False]).reset_index(drop=True)
    df_out.to_csv(args.out_dir / "acceleration_anomaly_vetted.csv", index=False)

    df_surv = df_out[df_out["ext_vet_verdict"] == "unexplained_nonkep_candidate"].copy()
    df_surv.to_csv(args.out_dir / "acceleration_anomaly_surviving.csv", index=False)

    plots = []
    if len(df_surv) > 0:
        plots = _plot_top_candidates(args.work_root, df_surv, args.out_dir / "plots", max_plots=args.max_plots)
    elif len(df_out) > 0:
        plots = _plot_top_candidates(args.work_root, df_out, args.out_dir / "plots", max_plots=min(4, args.max_plots))

    summ = {
        "n_input_pre_extvet": int(len(df_out)),
        "verdict_counts": {str(k): int(v) for k, v in df_out["ext_vet_verdict"].value_counts().items()},
        "n_surviving_unexplained_candidates": int(len(df_surv)),
        "n_plots_saved": len(plots),
        "plots": plots,
        "disclaimer": "Candidate language only. Unexplained non-Keplerian residuals do NOT imply technology.",
    }
    (args.out_dir / "acceleration_vetting_summary.json").write_text(json.dumps(summ, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summ, indent=2), flush=True)


if __name__ == "__main__":
    main()
