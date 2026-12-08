"""Google Drive folder management and file sync via the authenticated `gdrive` CLI.

Keeps all bulk data (FITS raw downloads, unpacked parquet tables, per-batch diagnostics/logs,
and authoritative manifests) inside `Gaia DR4 Scatterer Search/pilot-5k/` (folder ID
1U7tCG70cnBEoGq8UeW4fIMWKxNofylPi).
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Dict, Optional


def _run_gdrive(args: list[str]) -> str:
    cmd = ["gdrive"] + args
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"gdrive {' '.join(args)} failed ({proc.returncode}): {proc.stderr.strip() or proc.stdout.strip()}")
    return proc.stdout.strip()


def list_folder(folder_id: str) -> list[dict]:
    out = _run_gdrive(["readonly", "ls", folder_id, "--json"])
    if not out:
        return []
    return json.loads(out)


def ensure_folder(name: str, parent_id: str, cache: Optional[Dict[str, str]] = None) -> str:
    """Return existing Drive folder ID or create it under parent_id."""
    key = f"{parent_id}/{name}"
    if cache is not None and key in cache:
        return cache[key]

    items = list_folder(parent_id)
    for item in items:
        if item.get("name") == name and item.get("mimeType") == "application/vnd.google-apps.folder":
            fid = item["id"]
            if cache is not None:
                cache[key] = fid
            return fid

    out = _run_gdrive(["mutate", "mkdir", name, "--parent", parent_id, "--json"])
    try:
        fid = json.loads(out)["id"]
    except Exception:
        # Fallback: re-list parent to find newly created folder ID
        items = list_folder(parent_id)
        fid = next(
            it["id"]
            for it in items
            if it.get("name") == name and it.get("mimeType") == "application/vnd.google-apps.folder"
        )
    if cache is not None:
        cache[key] = fid
    return fid


def upload_or_update_file(
    local_path: Path,
    parent_id: str,
    mime_type: Optional[str] = None,
    existing_map: Optional[Dict[str, str]] = None,
) -> str:
    """Upload a local file to parent_id, or update in place if same filename already exists."""
    local_path = Path(local_path)
    if existing_map is None:
        items = list_folder(parent_id)
        existing_map = {it["name"]: it["id"] for it in items if it.get("mimeType") != "application/vnd.google-apps.folder"}

    if local_path.name in existing_map:
        fid = existing_map[local_path.name]
        args = ["mutate", "update", fid, str(local_path)]
        if mime_type:
            args += ["--mime-type", mime_type]
        _run_gdrive(args)
        return fid

    args = ["mutate", "upload", str(local_path), "--parent", parent_id]
    if mime_type:
        args += ["--mime-type", mime_type]
    _run_gdrive(args)
    # Refresh ID
    items = list_folder(parent_id)
    for it in items:
        if it.get("name") == local_path.name:
            existing_map[local_path.name] = it["id"]
            return it["id"]
    return ""


def sync_dir_to_drive(
    local_dir: Path,
    parent_folder_id: str,
    skip_existing: bool = False,
    max_workers: int = 6,
) -> Dict[str, str]:
    """Upload or update every file inside local_dir into Drive folder parent_folder_id."""
    import concurrent.futures

    local_dir = Path(local_dir)
    if not local_dir.exists():
        return {}
    items = list_folder(parent_folder_id)
    existing = {it["name"]: it["id"] for it in items if it.get("mimeType") != "application/vnd.google-apps.folder"}
    files = [p for p in sorted(local_dir.iterdir()) if p.is_file() and not p.name.startswith(".")]
    uploaded: Dict[str, str] = {}

    def _one(p: Path) -> tuple[str, str]:
        if skip_existing and p.name in existing:
            return p.name, existing[p.name]
        if p.name in existing:
            fid = existing[p.name]
            _run_gdrive(["mutate", "update", fid, str(p)])
            return p.name, fid
        _run_gdrive(["mutate", "upload", str(p), "--parent", parent_folder_id])
        return p.name, "uploaded"

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for name, fid in ex.map(_one, files):
            uploaded[name] = fid
    return uploaded


def ensure_batch_drive_tree(pilot_folder_id: str, batch_name: str, cache: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """Create the exact 6-entry batch directory tree in Drive:
    batches/<batch_name>/{raw,processed,analysis,diagnostics,logs} (+ manifest.json at batch root).
    """
    batches_id = ensure_folder("batches", pilot_folder_id, cache=cache)
    batch_id = ensure_folder(batch_name, batches_id, cache=cache)
    ids = {"batch_root": batch_id}
    for sub in ("raw", "processed", "analysis", "diagnostics", "logs"):
        ids[sub] = ensure_folder(sub, batch_id, cache=cache)
    return ids
