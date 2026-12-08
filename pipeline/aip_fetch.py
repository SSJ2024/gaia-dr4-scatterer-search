"""Thread-safe, concurrent Gaia@AIP DR4 Data Delivery Parquet downloader with SHA-256 & two-strike rule.

Implements the approved Phase II mirror exception for batches 002-010 (9 Dec 2026 ACDT):
- ESAC Gaia DR4 DataLink suffered sustained outages (ReadTimeout / RemoteDisconnected) and enters
  planned maintenance Wed 9 Dec 17:30-03:30 ACDT.
- Gaia@AIP (https://gaia.aip.de) hosts the complete, identical Gaia DR4 epoch products via
  Daiquiri REST Data Delivery (`/query/api/jobs/` -> `/download/data-delivery/`), supporting
  up to 1,000 source_ids per query job in native lossless Apache Parquet (`response_format=parquet`).
- Seamlessly coexists with cached ESAC `.fits.zip` files (e.g., batch-002's 32/300 cached FITS),
  requesting ONLY source_ids not already present in existing ESAC FITS archives.
- Enforces:
  - 120 s HTTP timeouts on every call
  - Bounded worker pool (default `max_workers=4`, safely under AIP's 10-active-job anonymous limit)
  - Strict two-strike stop rule (`MAX_CONSECUTIVE_FAILURES=2` total attempts per chunk)
  - Atomic `.part` writes, Parquet integrity validation (`pyarrow.parquet.read_metadata`), and SHA-256
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import threading
import time
import uuid
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import pyarrow.parquet as pq
import requests

from .config import (
    AIP_CHUNK_SIZE,
    AIP_MAX_WORKERS,
    AIP_TIMEOUT_SEC,
    DATALINK_PRODUCTS,
    MAX_CONSECUTIVE_FAILURES,
)
from .datalink_fetch import sha256_file
from .unpack_hygiene import _iter_fits_tables

AIP_BASE_URL = "https://gaia.aip.de"
AIP_PRODUCT_TABLE_MAP: Dict[str, str] = {
    "EPOCH_ASTROMETRY": "epoch_astrometry",
    "EPOCH_PHOTOMETRY": "epoch_photometry",
    "EPOCH_PHOTOMETRY_CCD": "epoch_photometry_ccd",
}

_thread_local = threading.local()


def _get_aip_session(timeout_sec: int = AIP_TIMEOUT_SEC) -> Tuple[requests.Session, Dict[str, str]]:
    """Return a per-thread authenticated-cookie anonymous Gaia@AIP session + CSRF headers."""
    sess = getattr(_thread_local, "session", None)
    hdrs = getattr(_thread_local, "headers", None)
    if sess is not None and hdrs is not None and sess.cookies.get("csrftoken"):
        return sess, hdrs

    sess = requests.Session()
    sess.headers["User-Agent"] = "gaia-dr4-scatterer-search/0.1.2-aip"
    r0 = sess.get(f"{AIP_BASE_URL}/query/", timeout=timeout_sec)
    r0.raise_for_status()
    csrf = sess.cookies.get("csrftoken", "")
    if not csrf:
        raise RuntimeError("Gaia@AIP did not return csrftoken cookie from /query/")
    hdrs = {"X-CSRFToken": csrf, "Referer": f"{AIP_BASE_URL}/query/"}
    _thread_local.session = sess
    _thread_local.headers = hdrs
    return sess, hdrs


def _reset_aip_session() -> None:
    _thread_local.session = None
    _thread_local.headers = None


def is_valid_parquet(path: Path) -> bool:
    """Verify file exists, has Parquet magic bytes, and readable footer metadata."""
    if not path.exists() or path.stat().st_size < 16:
        return False
    try:
        with open(path, "rb") as f:
            if f.read(4) != b"PAR1":
                return False
        pq.read_metadata(path)
        return True
    except Exception:
        return False


def _scan_existing_esac_fits(raw_dir: Path, products: Tuple[str, ...]) -> Tuple[Dict[str, Set[int]], List[Dict]]:
    """Inspect cached ESAC .fits.zip files to determine covered source_ids and build manifest records."""
    covered: Dict[str, Set[int]] = {p: set() for p in products}
    records: List[Dict] = []

    prod_globs = {
        "EPOCH_ASTROMETRY": "EPOCH_ASTROMETRY_*.zip",
        "EPOCH_PHOTOMETRY": "EPOCH_PHOTOMETRY_c*.zip",
        "EPOCH_PHOTOMETRY_CCD": "EPOCH_PHOTOMETRY_CCD_*.zip",
    }
    for prod in products:
        pat = prod_globs.get(prod, f"{prod}_*.zip")
        for zp in sorted(raw_dir.glob(pat)):
            if zp.stat().st_size <= 100 or not zipfile.is_zipfile(zp):
                continue
            sids_in_zip: Set[int] = set()
            for tbl in _iter_fits_tables([zp]):
                if "source_id" in tbl.names:
                    sids_in_zip.update(int(x) for x in set(tbl["source_id"]))
            covered[prod].update(sids_in_zip)
            # Extract chunk label e.g. c001
            parts = zp.stem.split("_")
            clabel = next((x for x in parts if x.startswith("c") and x[1:].isdigit()), zp.stem)
            records.append(
                {
                    "file": zp.name,
                    "product": prod,
                    "chunk": f"esac_{clabel}",
                    "mirror": "esac",
                    "format": "fits.zip",
                    "n_requested": len(sids_in_zip),
                    "bytes": zp.stat().st_size,
                    "elapsed_sec": 0.0,
                    "sha256": sha256_file(zp),
                    "cached": True,
                }
            )
    return covered, records


def _submit_and_wait_tap_job(
    sess: requests.Session,
    hdrs: Dict[str, str],
    source_ids: List[int],
    table_label: str,
    timeout_sec: int = AIP_TIMEOUT_SEC,
) -> str:
    """Submit a lightweight Gaia@AIP query job selecting source_ids and wait for COMPLETED."""
    id_str = ",".join(str(int(s)) for s in source_ids)
    queue = "5m" if len(source_ids) > 200 else "30s"
    r1 = None
    for sub_try in range(2):
        r1 = sess.post(
            f"{AIP_BASE_URL}/query/api/jobs/",
            json={
                "query": f"SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})",
                "query_language": "adql-2.0",
                "queue": queue,
                "table_name": table_label[:60],
            },
            headers=hdrs,
            timeout=timeout_sec,
        )
        if r1.status_code in (200, 201):
            break
        if r1.status_code in (502, 503, 504) and sub_try == 0:
            time.sleep(15.0)
            continue
        raise RuntimeError(f"AIP TAP submit HTTP {r1.status_code}: {r1.text[:200]}")
    jid = r1.json()["id"]

    t0 = time.time()
    poll_glitches = 0
    while True:
        try:
            rj = sess.get(f"{AIP_BASE_URL}/query/api/jobs/{jid}/", timeout=timeout_sec)
        except requests.RequestException:
            poll_glitches += 1
            if poll_glitches >= 3:
                raise
            time.sleep(5.0)
            continue
        if rj.status_code in (502, 503, 504):
            poll_glitches += 1
            if poll_glitches >= 3:
                raise RuntimeError(f"AIP TAP poll HTTP {rj.status_code} x{poll_glitches}")
            time.sleep(5.0)
            continue
        if rj.status_code != 200:
            raise RuntimeError(f"AIP TAP poll HTTP {rj.status_code}: {rj.text[:160]}")
        poll_glitches = 0
        data = rj.json()
        phase = data.get("phase")
        if phase == "COMPLETED":
            return jid
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(f"AIP TAP job {jid} ended in {phase}: {data.get('error_summary', '')[:200]}")
        if (time.time() - t0) > timeout_sec:
            raise TimeoutError(f"AIP TAP job {jid} stayed {phase} > {timeout_sec}s")
        time.sleep(3.0)


def _fetch_one_delivery_parquet(
    sess: requests.Session,
    hdrs: Dict[str, str],
    tap_job_id: str,
    product: str,
    dest_path: Path,
    timeout_sec: int = AIP_TIMEOUT_SEC,
) -> float:
    """Create, poll, stream, validate, and atomically save one Data Delivery Parquet file."""
    aip_table = AIP_PRODUCT_TABLE_MAP[product]
    t0 = time.time()
    rp = None
    for create_try in range(2):
        rp = sess.post(
            f"{AIP_BASE_URL}/query/api/jobs/{tap_job_id}/download/data-delivery/",
            json={"table_name": aip_table, "response_format": "parquet"},
            headers=hdrs,
            timeout=timeout_sec,
        )
        if rp.status_code in (200, 201):
            break
        if rp.status_code in (502, 503, 504) and create_try == 0:
            print(f"  [AIP] transient {rp.status_code} on DD create {aip_table}; backing off 15s once", flush=True)
            time.sleep(15.0)
            continue
        raise RuntimeError(f"AIP DD create {aip_table} HTTP {rp.status_code}: {rp.text[:200]}")
    djid = rp.json()["id"]

    poll_glitches = 0
    while True:
        try:
            rd = sess.get(
                f"{AIP_BASE_URL}/query/api/jobs/{tap_job_id}/download/data-delivery/{djid}/",
                timeout=timeout_sec,
            )
        except requests.RequestException:
            poll_glitches += 1
            if poll_glitches >= 3:
                raise
            time.sleep(5.0)
            continue
        if rd.status_code in (502, 503, 504):
            poll_glitches += 1
            if poll_glitches >= 3:
                raise RuntimeError(f"AIP DD poll {aip_table} HTTP {rd.status_code} x{poll_glitches}")
            time.sleep(5.0)
            continue
        if rd.status_code != 200:
            raise RuntimeError(f"AIP DD poll {aip_table} HTTP {rd.status_code}: {rd.text[:160]}")
        poll_glitches = 0
        ddata = rd.json()
        phase = ddata.get("phase")
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(f"AIP DD {aip_table} ended in {phase}: {ddata.get('error_summary', '')[:200]}")
        poll_cap = max(timeout_sec * 4, 480)
        elapsed_dd = time.time() - t0
        if elapsed_dd > poll_cap:
            raise TimeoutError(f"AIP DD {aip_table} stayed {phase} > {poll_cap}s")
        time.sleep(6.0 if elapsed_dd > 60.0 else 3.0)

    tmp_path = dest_path.with_suffix(dest_path.suffix + ".part")
    for stream_try in range(2):
        try:
            with sess.get(
                f"{AIP_BASE_URL}/query/api/jobs/{tap_job_id}/download/data-delivery/{djid}/?download=true",
                stream=True,
                timeout=timeout_sec,
            ) as resp:
                if resp.status_code in (502, 503, 504) and stream_try == 0:
                    print(f"  [AIP] transient {resp.status_code} on DD stream {aip_table}; backing off 15s once", flush=True)
                    time.sleep(15.0)
                    continue
                if resp.status_code != 200:
                    raise RuntimeError(f"AIP DD stream {aip_table} HTTP {resp.status_code}: {resp.text[:160]}")
                with open(tmp_path, "wb") as f:
                    for block in resp.iter_content(chunk_size=65536):
                        if block:
                            f.write(block)
            if not is_valid_parquet(tmp_path):
                sz = tmp_path.stat().st_size if tmp_path.exists() else 0
                raise RuntimeError(f"Invalid Parquet received for {aip_table} ({sz} bytes)")
            tmp_path.replace(dest_path)
            break
        except Exception:
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            raise

    return time.time() - t0


def fetch_aip_chunk(
    source_ids: List[int],
    products: List[str],
    raw_dir: Path,
    chunk_label: str,
    timeout_sec: int = AIP_TIMEOUT_SEC,
) -> List[Dict]:
    """Fetch all pending Parquet products for one chunk via a single shared Gaia@AIP TAP job.

    Enforces strict two-strike stop rule (at most MAX_CONSECUTIVE_FAILURES total attempts).
    """
    raw_dir.mkdir(parents=True, exist_ok=True)
    # Check which products are still pending
    done_records: List[Dict] = []
    pending_prods: List[str] = []
    for prod in products:
        dest = raw_dir / f"{prod}_aip_{chunk_label}.parquet"
        if is_valid_parquet(dest):
            done_records.append(
                {
                    "file": dest.name,
                    "product": prod,
                    "chunk": f"aip_{chunk_label}",
                    "mirror": "gaia.aip.de",
                    "format": "parquet",
                    "n_requested": len(source_ids),
                    "bytes": dest.stat().st_size,
                    "elapsed_sec": 0.0,
                    "sha256": sha256_file(dest),
                    "cached": True,
                }
            )
        else:
            pending_prods.append(prod)

    if not pending_prods:
        return done_records

    attempts = 0
    while True:
        attempts += 1
        t_try = time.time()
        try:
            sess, hdrs = _get_aip_session(timeout_sec=timeout_sec)
            t_label = f"pilot_{chunk_label}_{uuid.uuid4().hex[:8]}"
            tap_jid = _submit_and_wait_tap_job(sess, hdrs, source_ids, t_label, timeout_sec=timeout_sec)
            still_pending = list(pending_prods)
            for prod in still_pending:
                dest = raw_dir / f"{prod}_aip_{chunk_label}.parquet"
                if is_valid_parquet(dest):
                    pending_prods.remove(prod)
                    continue
                dt = _fetch_one_delivery_parquet(sess, hdrs, tap_jid, prod, dest, timeout_sec=timeout_sec)
                sha = sha256_file(dest)
                sz = dest.stat().st_size
                print(
                    f"  [AIP:{chunk_label}] {dest.name} ({sz / 1e6:.2f} MB) in {dt:.1f}s | sha256={sha[:12]}",
                    flush=True,
                )
                done_records.append(
                    {
                        "file": dest.name,
                        "product": prod,
                        "chunk": f"aip_{chunk_label}",
                        "mirror": "gaia.aip.de",
                        "format": "parquet",
                        "n_requested": len(source_ids),
                        "bytes": sz,
                        "elapsed_sec": round(dt, 2),
                        "sha256": sha,
                        "cached": False,
                    }
                )
                pending_prods.remove(prod)
            return done_records
        except Exception as e:
            _reset_aip_session()
            err_sig = f"{type(e).__name__}: {str(e)[:160]}"
            print(
                f"  [AIP:{chunk_label}] failure ({attempts}/{MAX_CONSECUTIVE_FAILURES}) "
                f"after {time.time() - t_try:.1f}s: {err_sig}",
                flush=True,
            )
            if attempts >= MAX_CONSECUTIVE_FAILURES:
                raise RuntimeError(f"Two-strike stop on Gaia@AIP {chunk_label}: {err_sig}") from e
            time.sleep(10.0)


def fetch_batch_aip_parquet(
    source_ids: List[int],
    raw_dir: Path,
    chunk_size: int = AIP_CHUNK_SIZE,
    products: Tuple[str, ...] = DATALINK_PRODUCTS,
    max_workers: int = AIP_MAX_WORKERS,
    max_wall_sec: Optional[float] = None,
    timeout_sec: int = AIP_TIMEOUT_SEC,
) -> Dict:
    """Download all missing DR4 epoch products for a batch from Gaia@AIP as lossless Parquet.

    Preserves any already-cached ESAC `.fits.zip` files in `raw_dir` (e.g., batch-002's 32 ZIPs)
    and only fetches the missing `(source_id, product)` pairs from Gaia@AIP.
    """
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    sorted_ids = sorted(int(s) for s in source_ids)

    # 1. Inventory any cached ESAC FITS ZIPs so they are seamlessly preserved
    esac_covered, esac_records = _scan_existing_esac_fits(raw_dir, products)

    # Partition remaining source_ids deterministically:
    # - partial_ids: stars missing only a subset of products (e.g. batch-002 c011 missing CCD only)
    # - full_ids: stars missing all requested products
    missing_map: Dict[int, List[str]] = {}
    for sid in sorted_ids:
        miss = [p for p in products if sid not in esac_covered[p]]
        if miss:
            missing_map[sid] = miss

    chunk_specs: List[Tuple[str, List[int], List[str]]] = []
    # Group partial stars by exact tuple of missing products
    partial_groups: Dict[Tuple[str, ...], List[int]] = {}
    full_ids: List[int] = []
    all_prods_tuple = tuple(products)
    for sid in sorted_ids:
        miss = missing_map.get(sid)
        if not miss:
            continue
        mt = tuple(miss)
        if mt == all_prods_tuple:
            full_ids.append(sid)
        else:
            partial_groups.setdefault(mt, []).append(sid)

    p_idx = 0
    for mt, sids in sorted(partial_groups.items()):
        for start in range(0, len(sids), chunk_size):
            clabel = f"p{p_idx:02d}"
            p_idx += 1
            chunk_specs.append((clabel, sids[start : start + chunk_size], list(mt)))

    n_full_chunks = (len(full_ids) + chunk_size - 1) // chunk_size
    for cidx in range(n_full_chunks):
        cids = full_ids[cidx * chunk_size : (cidx + 1) * chunk_size]
        clabel = f"c{cidx + 1:03d}"
        chunk_specs.append((clabel, cids, list(products)))

    t_batch0 = time.time()
    records: List[Dict] = list(esac_records)
    pending_chunks: List[Tuple[str, List[int], List[str]]] = []
    for clabel, cids, prods in chunk_specs:
        all_cached = True
        for prod in prods:
            dest = raw_dir / f"{prod}_aip_{clabel}.parquet"
            if is_valid_parquet(dest):
                records.append(
                    {
                        "file": dest.name,
                        "product": prod,
                        "chunk": f"aip_{clabel}",
                        "mirror": "gaia.aip.de",
                        "format": "parquet",
                        "n_requested": len(cids),
                        "bytes": dest.stat().st_size,
                        "elapsed_sec": 0.0,
                        "sha256": sha256_file(dest),
                        "cached": True,
                    }
                )
            else:
                all_cached = False
        if not all_cached:
            # Re-fetch only the non-cached products for this chunk
            still = [p for p in prods if not is_valid_parquet(raw_dir / f"{p}_aip_{clabel}.parquet")]
            pending_chunks.append((clabel, cids, still))

    total_aip_files = sum(len(prods) for _, _, prods in chunk_specs)
    total_files_expected = len(esac_records) + total_aip_files
    done_files = len(records)
    print(
        f"  [AIP] {len(esac_records)} ESAC FITS cached + "
        f"{done_files - len(esac_records)}/{total_aip_files} AIP Parquet cached; "
        f"{len(pending_chunks)} AIP chunks to fetch "
        f"(chunk_size={chunk_size}, workers={max_workers}, timeout={timeout_sec}s, max_wall_sec={max_wall_sec})",
        flush=True,
    )

    idx = 0
    stopped_early = False
    while idx < len(pending_chunks):
        if max_wall_sec is not None and (time.time() - t_batch0) >= max_wall_sec:
            stopped_early = True
            break
        wave = pending_chunks[idx : idx + max_workers]
        idx += len(wave)
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(wave)) as ex:
            fut_map = {
                ex.submit(fetch_aip_chunk, cids, prods, raw_dir, clabel, timeout_sec): clabel
                for (clabel, cids, prods) in wave
            }
            for fut in concurrent.futures.as_completed(fut_map):
                chunk_recs = fut.result()
                # Avoid duplicate entries if some prods in chunk were already counted
                existing_names = {r["file"] for r in records}
                for r in chunk_recs:
                    if r["file"] not in existing_names:
                        records.append(r)
                        existing_names.add(r["file"])
                        done_files += 1
        elapsed_wall = time.time() - t_batch0
        mb_so_far = sum(r["bytes"] for r in records) / 1e6
        print(
            f"  [AIP wave] {done_files:3d}/{total_files_expected} files complete | "
            f"cum={mb_so_far:6.2f} MB | wall={elapsed_wall:6.1f}s",
            flush=True,
        )

    records.sort(key=lambda r: (r["chunk"], r["product"]))
    total_bytes = sum(r["bytes"] for r in records)
    wall_sec = time.time() - t_batch0
    sum_req_sec = sum(r["elapsed_sec"] for r in records)
    gb_per_hr = (total_bytes / 1e9) / max(wall_sec / 3600.0, 1e-6) if wall_sec > 0 else 0.0
    n_remaining = max(total_files_expected - done_files, 0)
    raw_format = "mixed_fits_parquet" if esac_records and total_aip_files > 0 else ("parquet" if total_aip_files > 0 else "fits.zip")
    return {
        "mirror": "gaia.aip.de",
        "raw_format": raw_format,
        "n_sources_requested": len(sorted_ids),
        "chunk_size": chunk_size,
        "max_workers": max_workers,
        "n_chunks": len(chunk_specs),
        "total_jobs": total_files_expected,
        "done_jobs": done_files,
        "n_remaining": n_remaining,
        "partial": stopped_early or (n_remaining > 0),
        "total_bytes": int(total_bytes),
        "total_mb": round(total_bytes / 1e6, 3),
        "kb_per_star": round((total_bytes / 1024.0) / max(len(sorted_ids), 1), 2),
        "wall_sec": round(wall_sec, 2),
        "download_sec": round(wall_sec, 2),
        "sum_request_sec": round(sum_req_sec, 2),
        "throughput_gb_per_hr": round(gb_per_hr, 4),
        "files": records,
    }
