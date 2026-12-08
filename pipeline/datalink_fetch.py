"""Chunked FITS-only Gaia DR4 DataLink downloader with SHA-256 checksums and two-strike stop rule.

Enforces hard rules:
- FITS ONLY (format='fits', data_structure='DATAMODEL_GAIA')
- Anonymous ESA quota: <= 50 source_ids per DataLink call (10 sequential chunks per 500-star batch)
- Two-strike stop rule: if any chunk fails twice the same way, stop and record diagnostics
- Computes exact byte size, elapsed time, GB/hr throughput, and SHA-256 checksums for manifest.json
"""

from __future__ import annotations

import hashlib
import os
import shutil
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from astroquery.gaia import Gaia

from .config import (
    ANON_DATALINK_CHUNK_SIZE,
    DATALINK_DATA_STRUCTURE,
    DATALINK_FORMAT,
    DATALINK_PRODUCTS,
    MAX_CONSECUTIVE_FAILURES,
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch_chunk_product(
    source_ids: List[int],
    retrieval_type: str,
    dest_path: Path,
    chunk_label: str,
) -> Dict:
    """Download a single FITS DataLink product for <=50 source_ids into dest_path."""
    if dest_path.exists() and dest_path.stat().st_size > 100:
        return {
            "file": dest_path.name,
            "product": retrieval_type,
            "chunk": chunk_label,
            "n_requested": len(source_ids),
            "bytes": dest_path.stat().st_size,
            "elapsed_sec": 0.0,
            "sha256": sha256_file(dest_path),
            "cached": True,
        }

    dest_path.parent.mkdir(parents=True, exist_ok=True)
    # Run astroquery inside a private temp working dir so auto-named zip files never collide
    tmp_dir = dest_path.parent / f".tmp_{chunk_label}_{retrieval_type}"
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True, exist_ok=True)

    orig_cwd = os.getcwd()
    last_err_sig: Optional[str] = None
    consecutive_same = 0
    t0 = time.time()

    try:
        os.chdir(tmp_dir)
        while True:
            try:
                t_try = time.time()
                Gaia.load_data(
                    ids=[int(s) for s in source_ids],
                    data_release="Gaia DR4",
                    retrieval_type=retrieval_type,
                    data_structure=DATALINK_DATA_STRUCTURE,
                    format=DATALINK_FORMAT,
                    dump_to_file=True,
                    verbose=False,
                )
                # Find downloaded .zip / .fits file in tmp_dir
                candidates = sorted(
                    [p for p in tmp_dir.iterdir() if p.is_file() and p.stat().st_size > 0],
                    key=lambda p: p.stat().st_mtime,
                )
                if not candidates:
                    raise RuntimeError(f"DataLink returned no file for {retrieval_type} {chunk_label}")
                downloaded = candidates[-1]
                shutil.move(str(downloaded), str(dest_path))
                dt = time.time() - t_try
                return {
                    "file": dest_path.name,
                    "product": retrieval_type,
                    "chunk": chunk_label,
                    "n_requested": len(source_ids),
                    "bytes": dest_path.stat().st_size,
                    "elapsed_sec": round(dt, 2),
                    "sha256": sha256_file(dest_path),
                    "cached": False,
                }
            except Exception as e:
                err_sig = f"{type(e).__name__}: {str(e)[:120]}"
                if err_sig == last_err_sig:
                    consecutive_same += 1
                else:
                    last_err_sig = err_sig
                    consecutive_same = 1
                print(f"[DataLink:{chunk_label}:{retrieval_type}] attempt error ({consecutive_same}/{MAX_CONSECUTIVE_FAILURES}): {err_sig}")
                if consecutive_same >= MAX_CONSECUTIVE_FAILURES:
                    raise RuntimeError(
                        f"Two-strike stop on {chunk_label}/{retrieval_type}: {err_sig}"
                    ) from e
                time.sleep(5.0)
    finally:
        os.chdir(orig_cwd)
        if tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)


def fetch_batch_fits(
    source_ids: List[int],
    raw_dir: Path,
    chunk_size: int = ANON_DATALINK_CHUNK_SIZE,
    products: Tuple[str, ...] = DATALINK_PRODUCTS,
) -> Dict:
    """Download all required FITS DataLink products for a batch of source_ids in <=50-star chunks."""
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    records: List[Dict] = []
    t_batch0 = time.time()

    n_chunks = (len(source_ids) + chunk_size - 1) // chunk_size
    for cidx in range(n_chunks):
        chunk_ids = source_ids[cidx * chunk_size : (cidx + 1) * chunk_size]
        clabel = f"c{cidx + 1:02d}"
        for prod in products:
            dest = raw_dir / f"{prod}_{clabel}_DATAMODEL_GAIA.fits.zip"
            rec = fetch_chunk_product(chunk_ids, prod, dest, clabel)
            records.append(rec)
            print(
                f"  [DL {clabel}/{n_chunks:02d}] {prod:21s} | "
                f"{rec['bytes']/1e6:6.2f} MB | {rec['elapsed_sec']:5.1f}s | cached={rec['cached']}"
            )

    total_bytes = sum(r["bytes"] for r in records)
    total_sec = time.time() - t_batch0
    dl_sec = sum(r["elapsed_sec"] for r in records)
    gb_per_hr = (total_bytes / 1e9) / max(dl_sec / 3600.0, 1e-6) if dl_sec > 0 else 0.0
    return {
        "n_sources_requested": len(source_ids),
        "chunk_size": chunk_size,
        "n_chunks": n_chunks,
        "total_bytes": int(total_bytes),
        "total_mb": round(total_bytes / 1e6, 3),
        "kb_per_star": round((total_bytes / 1024.0) / max(len(source_ids), 1), 2),
        "wall_sec": round(total_sec, 2),
        "download_sec": round(dl_sec, 2),
        "throughput_gb_per_hr": round(gb_per_hr, 4),
        "files": records,
    }
