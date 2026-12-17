"""Download and unpack batch-0068..batch-0167 (new 50,000 stars) from Google Drive
(1m/chunk-002), build sample-new50k.csv (via ESA Gaia DR4 TAP), and build wise-crossmatch.csv.

Resumable: skips any batch whose processed/transits_clean.parquet already exists,
and skips sample/wise TAP chunks already cached.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import io
import json
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.tap_selection import main_sequence_mg
from pipeline.unpack_hygiene import join_and_apply_hygiene

ESA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"


def _dedup_drive_files(files: List[Dict]) -> List[Dict]:
    """Deduplicate Drive files with identical names, keeping the largest (most complete) entry."""
    by_name: Dict[str, Dict] = {}
    for f in files:
        name = f["name"]
        if name not in by_name or int(f.get("size", 0)) > int(by_name[name].get("size", 0)):
            by_name[name] = f
    return sorted(by_name.values(), key=lambda x: x["name"])


def _download_one_file(f: Dict, out_dir: Path, retries: int = 4) -> Path:
    out_path = out_dir / f["name"]
    expected_sz = int(f.get("size", 0))
    if out_path.exists() and (expected_sz == 0 or out_path.stat().st_size == expected_sz):
        return out_path
    for attempt in range(1, retries + 1):
        try:
            subprocess.check_call(
                ["gdrive", "readonly", "download", f["id"], "--out", str(out_path)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
            if out_path.exists() and out_path.stat().st_size > 0:
                if expected_sz == 0 or out_path.stat().st_size == expected_sz:
                    return out_path
        except Exception as e:
            if attempt == retries:
                raise RuntimeError(f"Failed to download {f['name']} ({f['id']}): {e}") from e
            time.sleep(2.0 * attempt)
    if not out_path.exists() or out_path.stat().st_size == 0:
        raise RuntimeError(f"Empty download for {f['name']} ({f['id']})")
    return out_path


def _unpack_one_batch(batch_name: str, raw_dir: Path, proc_dir: Path) -> Dict:
    t0 = time.time()
    astro_files = sorted(
        list(raw_dir.glob("EPOCH_ASTROMETRY_*.parquet"))
        + list(raw_dir.glob("EPOCH_ASTROMETRY_*.zip"))
        + list(raw_dir.glob("flatiron_*.h5"))
    )
    phot_files = sorted(
        list(raw_dir.glob("EPOCH_PHOTOMETRY_aip_*.parquet"))
        + list(raw_dir.glob("EPOCH_PHOTOMETRY_c*.zip"))
        + list(raw_dir.glob("flatiron_*.h5"))
    )
    ccd_files = sorted(
        list(raw_dir.glob("EPOCH_PHOTOMETRY_CCD_*.parquet"))
        + list(raw_dir.glob("EPOCH_PHOTOMETRY_CCD_*.zip"))
    )
    df, stats = join_and_apply_hygiene(astro_files, phot_files, ccd_files, trim_early_127d=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    out_pq = proc_dir / "transits_clean.parquet"
    df.to_parquet(out_pq, index=False)
    stats["batch_id"] = batch_name
    stats["unpack_sec"] = round(time.time() - t0, 2)
    stats["parquet_mb"] = round(out_pq.stat().st_size / 1e6, 3)
    stats["n_h5_files"] = len(list(raw_dir.glob("flatiron_*.h5")))
    return stats


def _download_and_unpack_batch(
    batch_name: str,
    files: List[Dict],
    work_root: Path,
    keep_raw: bool = False,
) -> Dict:
    batch_dir = work_root / "batches" / batch_name
    raw_dir = batch_dir / "raw"
    proc_dir = batch_dir / "processed"
    out_pq = proc_dir / "transits_clean.parquet"
    stats_json = proc_dir / "unpack_stats.json"

    if out_pq.exists() and out_pq.stat().st_size > 10000 and stats_json.exists():
        st = json.loads(stats_json.read_text(encoding="utf-8"))
        st["skipped_cached"] = True
        return st

    raw_dir.mkdir(parents=True, exist_ok=True)
    deduped = _dedup_drive_files(files)
    t_dl = time.time()
    dl_workers = min(6, max(2, len(deduped)))
    with concurrent.futures.ThreadPoolExecutor(max_workers=dl_workers) as tex:
        futs = [tex.submit(_download_one_file, f, raw_dir) for f in deduped]
        for fut in futs:
            fut.result()
    dl_sec = round(time.time() - t_dl, 2)
    dl_mb = round(sum(int(f.get("size", 0)) for f in deduped) / 1e6, 2)

    stats = _unpack_one_batch(batch_name, raw_dir, proc_dir)
    stats["download_sec"] = dl_sec
    stats["download_mb"] = dl_mb
    stats["n_raw_files_deduped"] = len(deduped)
    stats["n_raw_files_drive"] = len(files)
    stats["skipped_cached"] = False
    stats_json.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")

    if not keep_raw:
        shutil.rmtree(raw_dir, ignore_errors=True)
    return stats


def _esa_tap_query_csv(adql: str, timeout: float = 120.0, retries: int = 5) -> pd.DataFrame:
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    ).encode("utf-8")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                ESA_TAP_SYNC,
                data=data,
                headers={"User-Agent": "gaia-dr4-scatterer-search-interim83500/1.0"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            if not txt.strip():
                return pd.DataFrame()
            return pd.read_csv(io.StringIO(txt))
        except Exception as e:
            if attempt == retries:
                raise RuntimeError(f"ESA TAP failed after {retries} tries: {e}") from e
            time.sleep(3.0 * attempt)
    return pd.DataFrame()


def _query_chunked(
    source_ids: List[int],
    query_template: str,
    cache_dir: Path,
    prefix: str,
    chunk_size: int = 1000,
    max_workers: int = 4,
) -> pd.DataFrame:
    cache_dir.mkdir(parents=True, exist_ok=True)
    chunks = [
        (idx, source_ids[start : start + chunk_size])
        for idx, start in enumerate(range(0, len(source_ids), chunk_size))
    ]

    def _run_one(item: Tuple[int, List[int]]) -> pd.DataFrame:
        idx, sids = item
        cp = cache_dir / f"{prefix}_c{idx:03d}.parquet"
        if cp.exists():
            return pd.read_parquet(cp)
        id_str = ",".join(str(int(s)) for s in sids)
        q = query_template.format(ids=id_str)
        df = _esa_tap_query_csv(q)
        df.to_parquet(cp, index=False)
        return df

    t0 = time.time()
    frames: List[pd.DataFrame] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {ex.submit(_run_one, ch): ch[0] for ch in chunks}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            df_c = fut.result()
            if len(df_c) > 0:
                frames.append(df_c)
            done += 1
            if done % 10 == 0 or done == len(chunks):
                print(f"  [TAP:{prefix}] {done}/{len(chunks)} chunks done ({time.time()-t0:.1f}s)", flush=True)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def build_sample_and_wise(
    work_root: Path,
    batch_ids: List[str],
    sample_filename: str = "sample-new50k.csv",
) -> Tuple[Path, Path]:
    sample_dir = work_root / "00-sample"
    cache_dir = sample_dir / ".tap_cache"
    sample_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    pairs = []
    for bid in batch_ids:
        pq_path = work_root / "batches" / bid / "processed" / "transits_clean.parquet"
        if not pq_path.exists():
            continue
        sids = pd.read_parquet(pq_path, columns=["source_id"])["source_id"].drop_duplicates().astype(np.int64)
        pairs.append(pd.DataFrame({"source_id": sids, "batch_id": bid}))
    df_ids = pd.concat(pairs, ignore_index=True).drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
    all_sids = df_ids["source_id"].astype(int).tolist()
    print(f"[Sample] Collected {len(all_sids):,} unique source_ids across {len(batch_ids)} batches", flush=True)

    q_main = """
        SELECT g.source_id, g.ra, g.dec, g.l, g.b,
               g.phot_g_mean_mag, g.bp_rp, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
               g.parallax, g.parallax_error, g.parallax_over_error,
               g.pmra, g.pmdec, g.ruwe, g.astrometric_params,
               g.radial_velocity, g.radial_velocity_error,
               g.rv_assumed_sb2, g.fraction_double_lined, g.external_apparent_grvs,
               g.ipd_gof_harmonic_amplitude, g.ipd_frac_multi_peak,
               g.phot_variable_flag, g.phot_variable_best_class,
               g.teff, g.logg, g.mh, g.ebpminrp, g.blended,
               g.unreliable_astrometry, g.unreliable_g_photometry,
               g.random_index,
               asf.non_single_star, asf.has_epoch_astrometry, asf.has_epoch_photometry,
               sp.astro_scanangle_sig35, sp.phot_g_scanangle_sig24,
               sp.astro_scanangle_ampl3, sp.astro_scanangle_ampl5
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.all_source_flags AS asf ON g.source_id = asf.source_id
        LEFT JOIN gaiadr4.spurious_signal AS sp ON g.source_id = sp.source_id
        WHERE g.source_id IN ({ids})
    """
    df_main = _query_chunked(all_sids, q_main, cache_dir, "gaia_main", chunk_size=1000, max_workers=4)
    df_main["source_id"] = df_main["source_id"].astype(np.int64)
    df_main = df_main.drop_duplicates(subset=["source_id"]).reset_index(drop=True)

    nss_queries = [
        ("nss_tbo", "SELECT source_id, solution_type, 'nss_two_body_orbit' AS nss_table FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})"),
        ("nss_acc", "SELECT source_id, solution_type, 'nss_acceleration_astro' AS nss_table FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids})"),
        ("nss_accsupp", "SELECT source_id, solution_type, 'nss_acceleration_astro_supp' AS nss_table FROM gaiadr4.nss_acceleration_astro_supp WHERE source_id IN ({ids})"),
        ("nss_vim", "SELECT source_id, solution_type, 'nss_vim_fl' AS nss_table FROM gaiadr4.nss_vim_fl WHERE source_id IN ({ids})"),
    ]
    nss_frames = []
    for tag, q_nss in nss_queries:
        try:
            df_n = _query_chunked(all_sids, q_nss, cache_dir, tag, chunk_size=2000, max_workers=4)
            if len(df_n) > 0:
                df_n["source_id"] = df_n["source_id"].astype(np.int64)
                nss_frames.append(df_n)
        except Exception as e:
            print(f"  [TAP:{tag}] warning: {e}", flush=True)

    if nss_frames:
        df_nss = pd.concat(nss_frames, ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")
        df_main = df_main.merge(df_nss, on="source_id", how="left")
    else:
        df_main["solution_type"] = np.nan
        df_main["nss_table"] = np.nan

    df_sample = df_ids.merge(df_main, on="source_id", how="left")
    plx = df_sample["parallax"].to_numpy(dtype=float)
    df_sample["distance_pc"] = np.where(np.isfinite(plx) & (plx > 0), 1000.0 / plx, np.nan)
    df_sample["m_g_abs"] = np.where(
        np.isfinite(plx) & (plx > 0),
        df_sample["phot_g_mean_mag"].to_numpy(dtype=float) + 5.0 * np.log10(np.maximum(plx, 1e-6)) - 10.0,
        np.nan,
    )
    df_sample["m_g_ms_expected"] = main_sequence_mg(df_sample["bp_rp"].to_numpy(dtype=float))
    df_sample["delta_mg_cmd"] = df_sample["m_g_abs"] - df_sample["m_g_ms_expected"]
    in_ms = (df_sample["delta_mg_cmd"] >= -0.35) & (df_sample["delta_mg_cmd"] <= 1.00)
    in_bin = (df_sample["delta_mg_cmd"] >= -1.10) & (df_sample["delta_mg_cmd"] < -0.35)
    df_sample["cmd_band"] = np.where(in_ms, "fgk_ms", np.where(in_bin, "binary_ridge_075", "other"))
    df_sample["role"] = np.where(
        df_sample["cmd_band"] == "binary_ridge_075",
        "chunk_binary_ridge",
        np.where(df_sample["cmd_band"] == "fgk_ms", "chunk_fgk_ms", "chunk_other"),
    )

    sample_csv = sample_dir / sample_filename
    df_sample.to_csv(sample_csv, index=False)
    print(
        f"[Sample] Saved {sample_csv} ({len(df_sample):,} rows, "
        f"roles={df_sample['role'].value_counts().to_dict()})",
        flush=True,
    )

    q_wise = """
        SELECT n.source_id AS source_id,
               abn.original_ext_source_id AS allwise_designation,
               abn.angular_distance AS wise_sep_arcsec,
               aw.w1mpro, aw.w1mpro_error,
               aw.w2mpro, aw.w2mpro_error,
               aw.w3mpro, aw.w3mpro_error,
               aw.w4mpro, aw.w4mpro_error,
               aw.ph_qual, aw.cc_flags
        FROM gaiadr4.dr3_neighbourhood AS n
        JOIN gaiadr3.allwise_best_neighbour AS abn ON n.dr3_source_id = abn.source_id
        JOIN gaiadr1.allwise_original_valid AS aw ON abn.allwise_oid = aw.allwise_oid
        WHERE n.source_id IN ({ids})
          AND n.angular_distance < 200.0
    """
    df_wise = _query_chunked(all_sids, q_wise, cache_dir, "allwise", chunk_size=1000, max_workers=4)
    if len(df_wise) > 0:
        df_wise["source_id"] = df_wise["source_id"].astype(np.int64)
        df_wise = df_wise.sort_values("wise_sep_arcsec").drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    wise_csv = sample_dir / "wise-crossmatch.csv"
    df_wise.to_csv(wise_csv, index=False)
    print(f"[AllWISE] Saved {wise_csv} ({len(df_wise):,} / {len(all_sids):,} matched)", flush=True)
    return sample_csv, wise_csv


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=Path("/tmp/chunk002_68_167_manifest.json"))
    ap.add_argument("--work-root", type=Path, default=Path("/home/antigravity/interim-83500-work"))
    ap.add_argument("--min-batch", type=str, default="batch-0068")
    ap.add_argument("--max-batch", type=str, default="batch-0167")
    ap.add_argument("--sample-name", type=str, default="sample-new50k.csv")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-unpack", action="store_true")
    ap.add_argument("--skip-tap", action="store_true")
    args = ap.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    batch_ids = sorted([b for b in manifest.keys() if args.min_batch <= b <= args.max_batch])
    print(f"[Prep] Target batches: {len(batch_ids)} ({batch_ids[0]} .. {batch_ids[-1]})", flush=True)

    if not args.skip_unpack:
        t0 = time.time()
        all_stats: List[Dict] = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {
                pool.submit(_download_and_unpack_batch, bid, manifest[bid]["files"], args.work_root, False): bid
                for bid in batch_ids
            }
            done = 0
            for fut in concurrent.futures.as_completed(futs):
                bid = futs[fut]
                st = fut.result()
                all_stats.append(st)
                done += 1
                tag = "CACHED" if st.get("skipped_cached") else f"dl={st.get('download_sec',0):.1f}s unp={st.get('unpack_sec',0):.1f}s"
                if done <= 5 or done % 10 == 0 or done == len(batch_ids) or st.get("n_h5_files", 0) > 0:
                    print(
                        f"  [{done:3d}/{len(batch_ids)}] {bid}: {st['n_sources_joined']} stars, "
                        f"{st['n_joined_transits']:,} transits ({st['n_hygiene_ok']:,} ok), "
                        f"{st['parquet_mb']:.2f} MB ({tag})",
                        flush=True,
                    )
        all_stats.sort(key=lambda x: x["batch_id"])
        summary = {
            "batch_range": f"{batch_ids[0]}..{batch_ids[-1]}",
            "n_batches": len(all_stats),
            "total_stars_joined": int(sum(s["n_sources_joined"] for s in all_stats)),
            "total_transits_joined": int(sum(s["n_joined_transits"] for s in all_stats)),
            "total_hygiene_ok": int(sum(s["n_hygiene_ok"] for s in all_stats)),
            "total_parquet_mb": round(sum(s["parquet_mb"] for s in all_stats), 2),
            "elapsed_sec": round(time.time() - t0, 1),
            "batches": all_stats,
        }
        args.work_root.mkdir(parents=True, exist_ok=True)
        (args.work_root / "prep_unpack_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(
            f"[Prep:Unpack DONE] {summary['total_stars_joined']:,} stars, "
            f"{summary['total_transits_joined']:,} transits, {summary['total_parquet_mb']:.1f} MB "
            f"in {summary['elapsed_sec']:.1f}s",
            flush=True,
        )

    if not args.skip_tap:
        build_sample_and_wise(args.work_root, batch_ids, sample_filename=args.sample_name)


if __name__ == "__main__":
    main()
