"""Core constants and configuration for Gaia DR4 Scatterer Search Phase II Pilot.

All physical constants, Gaia DR4 epochs, and hygiene defaults match:
- manuscript.pdf (Siam Siraji, 8 Dec 2026) — Source of Truth
- Live Gaia DR4 data model & ESA Known Issues (verified 8 Dec 2026)
"""

from dataclasses import dataclass, field
from typing import Tuple

PIPELINE_VERSION: str = "0.2.1-gate12-veto"

# --- Gaia DR4 Time & Mission Constants ---
GAIA_EPOCH_ZERO_JD: float = 2455197.5        # J2010.0 TCB (JD)
GAIA_DR4_REF_EPOCH_YR: float = 2017.5        # Reference epoch J2017.5
JULIAN_YEAR_DAYS: float = 365.25
GAIA_DR4_REF_DAYS: float = (GAIA_DR4_REF_EPOCH_YR - 2010.0) * JULIAN_YEAR_DAYS  # 2739.375 d

# Early mission noisy window: 25 July 2014 (t ~ 1666 d) to 29 Nov 2014 (~127 d, JD 2456990.5)
EARLY_MISSION_TRIM_DAYS: float = 1793.0      # Days since J2010.0 TCB (2014-11-29T00:00 TCB)

# Dual-telescope cadence (Section 3.2)
TWO_FOV_INTERVAL_MIN: float = 106.5
TWO_FOV_PAIR_MAX_DAYS: float = 0.10          # ~2.4 hr window capturing 106.5-min preceding/following pair
REVISIT_CLUSTER_GAP_DAYS: float = 2.0        # Separation defining independent revisit clusters (Nv ~ 45)

# Gaia LSF / Optical Parameters (Section 4.1)
GAIA_AL_LSF_FWHM_MAS: float = 110.0          # Effective AL LSF FWHM ~100-120 mas
GAIA_AL_PIXEL_MAS: float = 58.9              # Along-scan pixel scale (mas/pix)
GAIA_RVS_SLITLESS_KAPPA: float = 0.145       # km s^-1 mas^-1 (Section 4.6)

# Hygiene Defaults (Table 1, Appendix B, ESA DR4 arXiv:2612.02820v1)
ALLOWED_CCD_PROC_FLAGS: Tuple[int, ...] = (0, 8192)
MIN_AF_CCDS_VALID: int = 6                   # Allow 8 AF on row 4 (and >=6 after cosmic/flag rejection)
AF_COHERENCE_SIGMA_CLIP: float = 4.0         # Reject single-CCD cosmic/hot-column spikes inside a transit
AF_MIN_COHERENT_FRAC: float = 0.75           # Require >=75% of valid AF CCDs coherent with transit median

# TDI Gate 12 / ungated (Gate 0) saturation-boundary artefact veto (v0.2.1-gate12-veto)
# Around G ~ 11.1-11.7, stars straddle the ungated/Gate 12 transition, causing frequent intra-transit
# gate mixing (gates {0, 10, 11, 12}) and a one-sided positive brightening tail (+0.8%-2.6%) in
# ungated (gate_mode == 0) transits correlated with AL centroid shifts (rho_wf ~ +0.25 to +0.78).
GATE12_MIN_UNIQUE_GATES: int = 3             # Require >=3 distinct TDI gate modes (incl. 0 and 12)
GATE12_MIN_MIXED_TRANSIT_FRAC: float = 0.40  # >=40% of FoV transits mix gates across AF1-AF9
GATE12_MAX_ILLUM_FREL: float = 0.030         # Artefact brightening tail stays below +3.0%
GATE12_MAX_GATED_FREL: float = 0.020         # Unsaturated gated transits (gate_mode != 0) stay below +2.0%

# DataLink Retrieval Config (FITS ONLY, verified 8 Dec 2026)
DATALINK_PRODUCTS: Tuple[str, ...] = (
    "EPOCH_ASTROMETRY",
    "EPOCH_PHOTOMETRY",
    "EPOCH_PHOTOMETRY_CCD",
)
DATALINK_DATA_STRUCTURE: str = "DATAMODEL_GAIA"
DATALINK_FORMAT: str = "fits"
ANON_DATALINK_CHUNK_SIZE: int = 5            # Measured ~25s/star on ESAC DR4; 5 stars (~125s) stays safely under 300s proxy timeout
DATALINK_MAX_WORKERS: int = 4                # Gentle concurrency default
AUTH_DATALINK_CHUNK_SIZE: int = 10           # Safe chunk size under 300s proxy timeout
AIP_CHUNK_SIZE: int = 25                     # Gaia@AIP Data Delivery supports up to 1,000 IDs/job; 25 stars balances throughput & timeout margin
AIP_MAX_WORKERS: int = 2                     # Gentle concurrency to avoid Gaia@AIP proxy 504s under DR4 high traffic
AIP_TIMEOUT_SEC: int = 120                   # Generous HTTP timeout for Gaia@AIP high-traffic periods
DEFAULT_MIRROR: str = "aip"                  # Approved mirror exception for batches 002-010 (lossless Parquet)
MAX_CONSECUTIVE_FAILURES: int = 2            # Hard rule: stop after 2 failures (two-strike rule)

# Physical Constants
R_SUN_AU: float = 0.00465047                 # Solar radius in AU (alpha_star at 1 AU = 0.2665 deg)
R_JUP_AU: float = 0.000477895
H_PLANCK: float = 6.62607015e-34
C_LIGHT: float = 2.99792458e8
K_BOLTZ: float = 1.380649e-23


@dataclass
class PilotConfig:
    """Runtime configuration for a Phase II pilot / smoke / scale run."""
    g_min: float = 9.0
    g_max: float = 15.0
    parallax_min_mas: float = 5.0            # D < 200 pc
    parallax_snr_min: float = 10.0           # varpi / sigma_varpi > 10
    bp_rp_min: float = 0.50                  # Late F to late K dwarfs
    bp_rp_max: float = 1.65
    trim_early_127d: bool = True
    n_time_slides: int = 200                 # Empirical-null permutations per star
    fdr_q: float = 0.01                      # Benjamini-Hochberg q < 0.01
    fwer_p: float = 0.01                     # Strict FWER p < 0.01
    seed: int = 20261208
    g_bins: Tuple[float, ...] = (9.0, 10.5, 12.0, 13.0, 14.0, 15.0)
    bprp_bins: Tuple[float, ...] = (0.50, 0.80, 1.15, 1.65)
    abs_b_bins: Tuple[float, ...] = (0.0, 15.0, 35.0, 90.0)
    dist_bins_pc: Tuple[float, ...] = (0.0, 75.0, 135.0, 200.0)
    drive_root_folder_id: str = "1U7tCG70cnBEoGq8UeW4fIMWKxNofylPi"
    repo_name: str = "SSJ2024/gaia-dr4-scatterer-search"
    extra_notes: dict = field(default_factory=dict)
