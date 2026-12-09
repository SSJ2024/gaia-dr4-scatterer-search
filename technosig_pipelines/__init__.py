"""Established technosignature analysis pipelines for Gaia DR4 + AllWISE.

Three independent pipelines operating on the same Gaia DR4 epoch astrometry,
epoch photometry, and AllWISE cross-match products as the Phase II/III scatterer
search, without modifying any part of the existing scatterer pipeline:

1. ``transit_dimming``: Periodic (BLS; Kovacs et al. 2002) and aperiodic
   (Boyajian et al. 2016) megastructure/transit dimming search.
2. ``astrometric_orbit``: Gaia 1D AL Keplerian two-body astrometric orbit
   fitting via Thiele-Innes variable projection (Halbwachs et al. 2023;
   Holl et al. 2023).
3. ``dyson_ir_excess``: AllWISE mid-infrared waste-heat / Dyson sphere excess
   search (Wright et al. 2014; Griffith et al. 2015; Suazo et al. 2024).
"""

__all__ = [
    "common",
    "transit_dimming",
    "astrometric_orbit",
    "dyson_ir_excess",
]
