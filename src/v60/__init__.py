"""V6.0 physics-coupled synthetic HVAC noise data generator (candidate).

All outputs are ``physics_hybrid_synthetic``.  The package keeps V5.1-S
untouched and replaces its single-point / scalar-feedback acoustic chain with a
unified geometry graph, circumferential collector / radial passage model,
distributed finite dipoles, multi-port cavity Green matrices, modal duct
networks, differential core impedance and two-way panel coupling.

No code in this package constitutes a calibrated measurement or high-fidelity
CFD/FEA surrogate for arbitrary production HVAC units.
"""
from __future__ import annotations

__version__ = "6.0-candidate"
MODEL_VERSION = "V6.0"
DATA_ORIGIN = "physics_hybrid_synthetic"
FIDELITY = "L_rom_candidate"
SOLVER_STATUS = "coupled_reduced_order_closure"
CALIBRATION_STATUS = "uncalibrated_closure_priors"
EXTERNAL_VALIDATION_STATUS = "not_externally_validated"
