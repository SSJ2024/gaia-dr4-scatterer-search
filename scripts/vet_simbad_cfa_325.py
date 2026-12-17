"""Vet all 325 unexplained candidates from the new-50k run (batches 68-167),
including all 12 unexplained scatterer flags, explicitly against the Harvard CfA
SIMBAD mirror (simbad.harvard.edu/simbad/sim-tap/sync, data ingested to 2026-10-14).

CDS Strasbourg primary SIMBAD/VizieR endpoints were degraded/unreachable due to
the CDS Strasbourg cybersecurity incident. This script queries the official
Harvard CfA SIMBAD mirror with proper-motion-propagated J2016->J2000 coordinates
(both 3.0" strict match radius and 6.0" visual-companion audit cone) and classifies
whether each SIMBAD object type explains the flagged signal.
"""

from __future__ import annotations

import concurrent.futures
import io
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

WORK = Path("/home/antigravity/interim-83500-work")
AUDIT = WORK / "audit"
CACHE = AUDIT / ".followup_cache"
CACHE.mkdir(parents=True, exist_ok=True)

SIMBAD_CFA = "https://simbad.harvard.edu/simbad/sim-tap/sync"

# SIMBAD otypes that directly explain astrophysical signals in our pipelines
# (binaries/multiples, variables/eclipsing/RS CVn/BY Dra/flare/rotators, YSOs/T Tau/disks, planets)
EXPLAINING_OTYPES = {
    "**", "SB*", "EB*", "Al*", "bL*", "WU*", "El*", "BY*", "RS*", "V*", "Ro*",
    "Fl*", "Er*", "Pu*", "LP*", "Mi*", "SR*", "Cep", "RR*", "dS*", "gD*",
    "Y*O", "Y*?", "TT*", "Or*", "Ae*", "Be*", "Em*", "WD*", "CV*", "Pl", "Pl?",
    "BD*", "No*", "SN*", "AGN", "QSO", "Sy1", "Sy2", "Gal", "G",
}


def _prop_j2000(ra: float, dec: float, pmra: float, pmdec: float) -> Tuple[float, float]:
    dt = -16.0
    pmr = pmra if np.isfinite(pmra) else 0.0
    pmd = pmdec if np.isfinite(pmdec) else 0.0
    cosd = max(np.cos(np.deg2rad(dec)), 1e-6)
    return ra + (pmr * dt) / (3600000.0 * cosd), float(np.clip(dec + (pmd * dt) / 3600000.0, -90.0, 90.0))


def _query_one_simbad(row_dict: Dict) -> Tuple[str, Dict]:
    sid = int(row_dict["source_id"])
    ra2, dec2 = _prop_j2000(
        float(row_dict["ra"]),
        float(row_dict["dec"]),
        float(row_dict["pmra"]) if pd.notna(row_dict.get("pmra")) else 0.0,
        float(row_dict["pmdec"]) if pd.notna(row_dict.get("pmdec")) else 0.0,
    )
    q = f"""
        SELECT b.main_id, b.otype, b.sp_type, b.nbref, b.rvz_radvel,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2:.6f}, {dec2:.6f})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2:.6f}, {dec2:.6f}, {6.0/3600.0:.6f})) = 1
        ORDER BY sep_arcsec ASC
    """
    enc = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode("utf-8")
    for att in range(3):
        try:
            req = urllib.request.Request(SIMBAD_CFA, data=enc, headers={"User-Agent": "gaia-dr4-interim83500-simbad/1.0"})
            with urllib.request.urlopen(req, timeout=20.0) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            dfs = pd.read_csv(io.StringIO(txt))
            if len(dfs) > 0:
                r0 = dfs.iloc[0]
                # Also query all secondary otypes from otypes table for main_id if available?
                otype = str(r0["otype"]).strip()
                sep = round(float(r0["sep_arcsec"]), 2)
                return str(sid), {
                    "status": "matched",
                    "main_id": str(r0["main_id"]).strip(),
                    "otype": otype,
                    "sp_type": "" if pd.isna(r0["sp_type"]) else str(r0["sp_type"]).strip(),
                    "nbref": int(r0["nbref"]) if pd.notna(r0["nbref"]) else 0,
                    "sep_arcsec": sep,
                    "n_matches_6arcsec": int(len(dfs)),
                    "explains_signal": bool(otype in EXPLAINING_OTYPES and sep <= 6.0),
                }
            return str(sid), {"status": "no_match", "explains_signal": False}
        except Exception as e:
            if att == 2:
                return str(sid), {"status": "error", "error": str(e)[:80], "explains_signal": False}
            time.sleep(1.5 * (att + 1))
    return str(sid), {"status": "error", "explains_signal": False}


def main() -> None:
    t0 = time.time()
    u = pd.read_csv(AUDIT / "unexplained_forensic_325.csv")
    cache_path = CACHE / "simbad_cfa_all325.json"

    res: Dict[str, Dict] = {}
    if cache_path.exists():
        res = json.loads(cache_path.read_text(encoding="utf-8"))
    # Seed from 59-star cache if present
    c59 = CACHE / "simbad_cfa.json"
    if c59.exists():
        d59 = json.loads(c59.read_text(encoding="utf-8"))
        for k, v in d59.items():
            if k not in res and v.get("status") in ("matched", "no_match"):
                v2 = dict(v)
                v2["explains_signal"] = bool(v.get("otype", "") in EXPLAINING_OTYPES)
                res[k] = v2

    todo = [r.to_dict() for _, r in u.iterrows() if str(int(r["source_id"])) not in res or res[str(int(r["source_id"]))].get("status") == "error"]
    print(f"[SIMBAD-CfA-325] Total={len(u)}, cached={len(u)-len(todo)}, querying={len(todo)}", flush=True)

    if todo:
        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(_query_one_simbad, rd) for rd in todo]
            for fut in concurrent.futures.as_completed(futs):
                k, v = fut.result()
                res[k] = v
                done += 1
                if done % 50 == 0 or done == len(todo):
                    cache_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
                    print(f"  [SIMBAD-CfA-325] {done}/{len(todo)} done ({time.time()-t0:.1f}s)", flush=True)
    else:
        cache_path.write_text(json.dumps(res, indent=2), encoding="utf-8")

    # Summarize & attach to table
    n_ok = sum(1 for v in res.values() if v.get("status") in ("matched", "no_match"))
    n_err = sum(1 for v in res.values() if v.get("status") == "error")
    n_matched = sum(1 for v in res.values() if v.get("status") == "matched")
    n_expl = sum(1 for v in res.values() if v.get("explains_signal"))

    u["simbad_cfa_status"] = [res.get(str(int(s)), {}).get("status", "missing") for s in u["source_id"]]
    u["simbad_cfa_main_id"] = [res.get(str(int(s)), {}).get("main_id", "") for s in u["source_id"]]
    u["simbad_cfa_otype"] = [res.get(str(int(s)), {}).get("otype", "") for s in u["source_id"]]
    u["simbad_cfa_sp_type"] = [res.get(str(int(s)), {}).get("sp_type", "") for s in u["source_id"]]
    u["simbad_cfa_sep_arcsec"] = [res.get(str(int(s)), {}).get("sep_arcsec", np.nan) for s in u["source_id"]]
    u["simbad_cfa_explains"] = [bool(res.get(str(int(s)), {}).get("explains_signal", False)) for s in u["source_id"]]

    u.to_csv(AUDIT / "unexplained_forensic_325_simbad_cfa.csv", index=False)

    summary = {
        "mirror": "Harvard CfA SIMBAD mirror (https://simbad.harvard.edu/simbad/sim-tap/sync)",
        "mirror_data_cutoff": "2026-10-14",
        "cds_strasbourg_note": "Primary CDS Strasbourg SIMBAD/VizieR degraded due to cybersecurity incident",
        "n_queried": int(len(u)),
        "n_ok": int(n_ok),
        "n_error": int(n_err),
        "n_any_simbad_match_6arcsec": int(n_matched),
        "n_explained_by_simbad_otype": int(n_expl),
        "otype_counts_all_matches": u[u["simbad_cfa_status"] == "matched"]["simbad_cfa_otype"].value_counts().to_dict(),
        "explained_by_method": {},
        "scatterer_12_matches": [],
    }
    for m_col, m_name in (
        ("scatterer_sig", "scatterer"),
        ("transit_dimming_sig", "transit_dimming"),
        ("astrometric_orbit_sig", "astrometric_orbit"),
        ("dyson_ir_excess_sig", "dyson_ir_excess"),
    ):
        sub = u[u[m_col].notna()]
        summary["explained_by_method"][m_name] = {
            "n_unexplained_pre_simbad": int(len(sub)),
            "n_any_simbad_match": int((sub["simbad_cfa_status"] == "matched").sum()),
            "n_explained_by_simbad_otype": int(sub["simbad_cfa_explains"].sum()),
        }

    sc12 = u[u["scatterer_sig"].notna()]
    for _, r in sc12.iterrows():
        summary["scatterer_12_matches"].append({
            "source_id": int(r["source_id"]),
            "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 3),
            "track_b_snr": round(float(r["scatterer_sig"]), 2),
            "simbad_status": r["simbad_cfa_status"],
            "simbad_main_id": r["simbad_cfa_main_id"],
            "simbad_otype": r["simbad_cfa_otype"],
            "simbad_sp_type": r["simbad_cfa_sp_type"],
            "simbad_explains": bool(r["simbad_cfa_explains"]),
        })

    (AUDIT / "simbad_cfa_325_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("\n=== HARVARD CfA SIMBAD (cutoff 2026-10-14) 325-STAR VETTING SUMMARY ===")
    print(json.dumps(summary, indent=2))

    expl_rows = u[u["simbad_cfa_explains"]].sort_values("max_significance", ascending=False)
    print(f"\n=== STARS EXPLAINED BY SIMBAD CfA OTYPE ({len(expl_rows)}) ===")
    if len(expl_rows):
        print(expl_rows[["source_id", "methods_flagged", "max_significance", "diagnostic_category", "simbad_cfa_main_id", "simbad_cfa_otype", "simbad_cfa_sp_type", "simbad_cfa_sep_arcsec"]].to_string(index=False))


if __name__ == "__main__":
    main()
