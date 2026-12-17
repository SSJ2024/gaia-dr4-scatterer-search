# TDI Gate 12 / Ungated (Gate 0) Saturation-Boundary Veto (`v0.2.1-gate12-veto`)

**Date:** 17 December 2026  
**Scope:** Gaia DR4 scatterer pipeline (`pipeline/config.py`, `pipeline/models.py`, `scripts/run_scatterer_interim.py`)  
**Validation report:** [`pilot-5k/validation/v0.2.1-gate12-veto-report.json`](../pilot-5k/validation/v0.2.1-gate12-veto-report.json)

---

## 1. Artefact Characterisation

In the `interim-83500` new-50,000-star run (`batch-0068`–`batch-0167`, `47,395` `ok` stars), all **12 / 12 unexplained strict scatterer flags** (plus 8 / 12 explained strict flags and 253 / 266 `v0.2.0` `p < 0.01 + mirror` flags in `G = 11.1–11.75`) were traced to an instrumental Gaia TDI Gate 12 / ungated (Gate 0) saturation-boundary artefact:

- **Magnitude window:** Sharp peak in `G ∈ [11.1, 11.75]`, centered at `G ≈ 11.45`. Across the 47,395 new-50k stars, the `v0.2.0` `p < 0.01 + mirror` flag rate jumps **~35×** from a baseline of `~0.2%` (`G < 11.1` and `G > 11.75`) to **`8.43%`** in `G ∈ (11.4, 11.5]`. All 12/12 unexplained strict flags lie strictly in **`G ∈ [11.28, 11.64]`** (median `11.48`).
- **TDI gate values & intra-transit mixing:** Every unexplained hit (`12 / 12`) switches across **`4` TDI gate modes** (`{0, 10, 11, 12}`), with **`28%–45%`** ungated (`gate_mode == 0`), **`8.5%–22.9%`** Gate 12 (`gate_mode == 12`), and **`62.6%–79.6%`** of individual 40-second FoV transits mixing two or three different TDI gates across AF1–AF9 (`n_unique_gates_transit >= 2`).
- **Per-gate signal mechanism (why `v0.2.0` missed it):**
  - On these boundary stars, gated transits (`gate_mode ∈ {10, 11, 12}`) are cleanly unsaturated (`~0.5–1.0 mmag` photometric scatter, `~0.03–0.04 mas` AL astrometric scatter, maximum brightening residual `<= 0.90%`).
  - By contrast, ungated (`gate_mode == 0`) transits sit right at the saturation / Gate 12 activation knee: their flux scatter jumps by **`2.1×–9.5×`** (`3.2–8.5 mmag`), their AL astrometric scatter jumps by **`1.4×–2.8×`** (`~0.09–0.11 mas`), and they exhibit a **one-sided positive brightening tail (`+0.8%` to `+2.23%`, zero dimming outliers)** tightly correlated with AL centroid shifts (**`rho_wf_gate0 = +0.24` to `+0.78`**).
  - Because the spurious spikes are one-sided positive, they defeat the `v0.2.0` dimming-mirror veto (`mirror < 5σ`); because the flux–centroid correlation is genuine epoch-by-epoch instrumental coupling inside `gate_mode == 0`, they defeat the epoch-permutation time-slide null (`emp_p < 10⁻⁵`).
  - Simply subtracting a constant per-gate mean offset (`X_gate`) or dropping `gate_mode == 12` rows does **not** remove the artefact, because the excess positive tail and positive `rho_wf` reside primarily inside the ungated (`gate_mode == 0`) transits (11/12 hits had `100%` of illuminated epochs in `gate_mode == 0`; 1/12 had `81.8%`).

---

## 2. Veto Rule (`v0.2.1-gate12-veto`)

Implemented directly in `pipeline/models.py` (`analyze_single_star`) with named constants in `pipeline/config.py` and enforced in `scripts/run_scatterer_interim.py`:

1. **Boundary regime flag (`gate12_boundary_regime`):**
   ```text
   has_gate0_and_gate12 == True
   AND n_unique_gate_modes >= 3
   AND frac_mixed_gate_transits >= 0.40
   ```
2. **Signal-aware Gate 12 artefact flag (`gate12_artefact_flag`) & pass boolean (`gate12_veto_pass = NOT gate12_artefact_flag`):**
   ```text
   gate12_boundary_regime
   AND max_frel_illum < 0.030   # Peak illuminated brightening < +3.0% (artefact ceiling ~2.6%)
   AND max_frel_gated < 0.020   # Unsaturated gated transits (gate_mode != 0) remain < +2.0%
   ```

This design removes the low-amplitude Gate 12/0 saturation-knee tail while allowing genuine scatterer brightenings (`>= 3%` peak, or `>= 2%` on clean unsaturated gated transits) to survive even on stars inside `G ∈ [11.1, 11.75]`. All diagnostic columns (`n_unique_gate_modes`, `has_gate0_and_gate12`, `frac_mixed_gate_transits`, `gate0_flux_rms_ratio`, `gate0_al_rms_ratio`, `rho_wf_gate0`, `max_frel_illum`, `max_frel_gated`, `frac_illum_gate0`, `gate12_boundary_regime`, `gate12_artefact_flag`, `gate12_veto_pass`) are recorded per star.

---

## 3. Validation Results

Run via `python3 pipeline/validate_gate12_veto.py` (full JSON in `pilot-5k/validation/v0.2.1-gate12-veto-report.json`):

### A. Interim-83500 New-50,000-Star Scatterer Flags
| Tier / Subset | Before (`v0.2.0`) | Killed by Gate 12 Veto | After (`v0.2.1`) |
|---|---:|---:|---:|
| Strict preregistered — **Unexplained** | **12** | **12 (100.0%)** | **0** |
| Strict preregistered — Explained (Gate 12 band) | 8 | 8 | 0 |
| Strict preregistered — Explained (non-Gate 12 DR4 `VARI`/`NSS`, `G = 13.3–14.9`) | 4 | 0 | **4 (100.0% preserved)** |
| **Strict preregistered — Total** | **24** | **20** | **4** |
| `v0.2.0` `p < 0.01 + mirror` — Total | 394 | 261 | 133 |
| `v0.2.0` `p < 0.01 + mirror` — `G ∈ [11.1, 11.75]` pileup | 266 | 253 (95.1%) | 13 |

### B. Frozen Phase II `pilot-5k` Controls (`N = 4,728` `ok` stars, `K = 200` slides, non-destructive)
| Control / Stratum | `N` | `v0.2.0` | `v0.2.1` | Verdict |
|---|---:|---:|---:|---|
| `neg_quiet_control` (`p < 0.01 + mirror`) | 267 | 0 | **0** | 100% clean |
| `inst_scanangle` (`p < 0.01 + mirror`) | 121 | 0 | **0** | 100% clean |
| `pos_microlens` (`p < 0.01 + mirror`) | 1 | 1 | **1** | **1/1 preserved** |
| `pos_vim_*` (`coupled p < 0.05` pre-mirror) | 30 | 18 | **18** (`0/30` vetoed) | **100% preserved** |
| `pilot_fgk_ms` (`p < 0.01 + mirror`) | 3,495 | 14 | **1** (`-92.9%`) | 13/13 Gate 12 FPs killed; real 6% variable kept |
| `pilot_binary_ridge` (`p < 0.01 + mirror`) | 874 | 2 | **2** | 2/2 preserved |

### C. Synthetic Real-Signal Scatterer Injections (`>= 5σ`, `emp_p < 0.05`, mirror pass)
| Injection Scenario | General Quiet (`N = 49` hosts): `v0.2.1 / v0.2.0` | Inside `G ∈ [11.2, 11.7]` (`N = 50` hosts): `v0.2.1 / v0.2.0` |
|---|---:|---:|
| `null_f0` (false positives) | `0 / 0` | `1 / 6` (**−83.3% FPs**) |
| Track A: `1 AU, f = 0.08` | `9 / 9` (**100.0%**) | `5 / 5` (**100.0%**) |
| Track A: `2 AU, f = 0.05` | `7 / 7` (**100.0%**) | `7 / 7` (**100.0%**) |
| Track A: `5 AU, f = 0.03` | `6 / 7` (**85.7%**) | `5 / 6` (**83.3%**) |
| Track B: `2 AU, f = 0.05` (5 visits) | `16 / 16` (**100.0%**) | `4 / 4` (**100.0%**) |
| Track B: `5 AU, f = 0.03` (5 visits) | `14 / 14` (**100.0%**) | `10 / 10` (**100.0%**) |
| **All real-signal injections combined** | **`52 / 53` (98.1%)** | **`31 / 32` (96.9%)** |

*(No technosignature claim is made; this note documents an instrumental calibration veto only.)*
