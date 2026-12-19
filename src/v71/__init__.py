"""V7.1 physics-coupled synthetic HVAC noise data generator (candidate).

V7.1 is the V7.0 follow-up for the remaining P2-02 convergence defect: the
cavity modal Green function now includes an Ewald/static singularity
subtraction (see ``acoustics/cavity_ewald.py``), the modal eigenfunction
normalization broadcasting bug in ``Room.phi`` is fixed, and port/panel/source
modal projections are evaluated analytically instead of by aliasing Gauss
nodes.  V7.0 code/data/release and V6.0/V5.1 remain frozen and unchanged.

V7.0 kept the frozen V5.1 data and the released V6.0 candidate untouched and
implements the corrective actions of the independent V6 review:

* P0-01  corrected broadband CSD conjugation (p=H^T q, S_pp=H^T S H*),
* P0-02  momentum-conserving attached Gaussian wake instead of the fixed-Cd
         deficit guard that rejected high-exit-angle designs,
* P0-03  explicit boundary-layer regime routing (Goody only for turbulent ZPG),
* P0-04  explicit, non-overlapping acoustic/mechanical energy ledger with
         UNKNOWN handling (never a fake PASS),
* P1-02  sector-resolved local flow and occupation-weighted sector sources,
* P1-03  finite-area coherent patch CSD for tongue/LE/TE loads,
* P1-04  modal-overlap/SEA band classification helper and explicit HF policy,
* P1-05/P2-02 paired mechanism ablations and stratified convergence audits,
* P0-05  fair grouped baseline / PCA-oracle tooling (diagnostic only),
* P1-01  CAD-constrained topology contract and explicit reference-prior labels
         (no closed CAD fluid domain is claimed),
* P2-03  independent measurement random substreams and uncertainty layering.

All outputs remain ``physics_hybrid_synthetic`` candidate data with
``calibration_status=uncalibrated_closure_priors`` and
``external_validation_status=not_externally_validated``.  No code here is a
calibrated measurement or a validated CFD/FEA surrogate.
"""
from __future__ import annotations

__version__ = "7.1-candidate"
MODEL_VERSION = "V7.1"
PARENT_MODEL_VERSION = "V7.0"
PARENT_GIT_COMMIT = "91b547ddd7b04ac765bbac9acd687de07d2d7870"
PARENT_RELEASE_TAG = "dataset-v7.0-candidate"
RELEASE_ID = "v71.0_candidate"
DATA_ORIGIN = "physics_hybrid_synthetic"
FIDELITY = "L_rom_candidate"
SOLVER_STATUS = "coupled_reduced_order_closure_v71"
CALIBRATION_STATUS = "uncalibrated_closure_priors"
EXTERNAL_VALIDATION_STATUS = "not_externally_validated"
CSD_CONVENTION = "p=H^T q; S_pp=H^T S_qq H* (RMS phasors, one-sided PSD)"
ENERGY_LEDGER_VERSION = "v70-energy-1.0"
CAVITY_GREEN_VERSION = "v71-static-ewald-1.0"
ANCESTOR_MODEL_VERSION = "V6.0"
ANCESTOR_RELEASE_TAG = "dataset-v6.0-candidate"
