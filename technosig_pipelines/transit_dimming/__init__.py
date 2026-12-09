"""Periodic (BLS; Kovacs et al. 2002) and aperiodic (Boyajian et al. 2016) transit/dimming pipeline."""

from .detector import run_transit_dimming_pipeline

__all__ = ["run_transit_dimming_pipeline"]
