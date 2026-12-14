"""Four-level fidelity vocabulary and policy/stage definitions for V5.1-S."""
from __future__ import annotations

# Four-level per-frequency fidelity mask (V5.1-S section 13)
UNRESOLVED = 0
CLOSURE = 1
INTERPOLATED_FROM_VERIFIED_SOLVER = 2
DIRECT_SOLVER_RESOLVED = 3

FIDELITY_LABELS = {
    UNRESOLVED: "unresolved",
    CLOSURE: "closure",
    INTERPOLATED_FROM_VERIFIED_SOLVER: "interpolated_from_verified_solver",
    DIRECT_SOLVER_RESOLVED: "direct_solver_resolved",
}

# V5.1 metadata (never claims measured / CFD / FEA)
V51_META = dict(
    data_origin="physics_hybrid_synthetic",
    model_version="5.1-S",
    fidelity="L_rom",
    solver_status="stochastic_reduced_order_closure",
    calibration_status="uncalibrated_closure_priors",
)

MODULE_FIDELITY_DEFAULT = dict(
    aero="1D_meanline_closure",
    tone="wake_transport_sears_like_order_closure",
    broadband="semiempirical_independent_budget_closure",
    transfer="analytic_cavity_modal_tmm_closure",
    structure="modal_plate_rayleigh_closure",
    motor="lumped_thermal_closure",
    measurement="virtual_time_series_welch",
    stochastic="hierarchical_prior_assumption",
)

STAGES = {
    "M0": dict(
        note="V5.0-L baseline path; only used through src/v50 for exact reproduction",
        geometry_policy="legacy_v50",
        source_policy="legacy_fixed_fraction",
        flow_state_policy="legacy",
        tone_policy="legacy_cluster",
        transfer_policy="legacy_diffuse_1200",
        structure_policy="legacy_plate_transfer",
        csd_policy="none",
        latent_policy="none",
        measurement_policy="legacy_expected",
        sensor_policy="none",
    ),
    "M1": dict(
        note="A1 fixed-reference source conversion coefficients (no per-condition renormalization)",
        geometry_policy="legacy_v50",
        source_policy="reference_scaled_a1",
        flow_state_policy="legacy",
        tone_policy="legacy_cluster",
        transfer_policy="legacy_diffuse_1200",
        structure_policy="legacy_plate_transfer",
        csd_policy="none",
        latent_policy="none",
        measurement_policy="legacy_expected",
        sensor_policy="none",
    ),
    "M2": dict(
        note="Independent component energy budgets for core/vortex/motor; TE/LE keep A1 reference scale",
        geometry_policy="legacy_v50",
        source_policy="independent_budget",
        flow_state_policy="legacy",
        tone_policy="legacy_cluster",
        transfer_policy="legacy_diffuse_1200",
        structure_policy="legacy_plate_transfer",
        csd_policy="none",
        latent_policy="none",
        measurement_policy="legacy_expected",
        sensor_policy="none",
    ),
    "M3": dict(
        note="Fixed-platform shared geometry, blade-order/loading model, modal transfer, Rayleigh plate, Corcos CSD, unified RMS units",
        geometry_policy="fixed_platform_crossed",
        source_policy="independent_budget",
        flow_state_policy="blade_orders",
        tone_policy="order_synchronous",
        transfer_policy="modal_hybrid_v51",
        structure_policy="rayleigh_modal_v51",
        csd_policy="corcos_te_patches",
        latent_policy="none",
        measurement_policy="legacy_expected",
        sensor_policy="none",
    ),
    "M4": dict(
        note="M3 plus hierarchical component/assembly/session stochastic priors propagated through geometry/aero/sources/transfer",
        geometry_policy="fixed_platform_crossed",
        source_policy="independent_budget",
        flow_state_policy="blade_orders",
        tone_policy="order_synchronous",
        transfer_policy="modal_hybrid_v51",
        structure_policy="rayleigh_modal_v51",
        csd_policy="corcos_te_patches",
        latent_policy="hierarchical_priors",
        measurement_policy="legacy_expected",
        sensor_policy="none",
    ),
    "M5": dict(
        note="M4 plus dynamic phase, virtual time-series synthesis, Welch realization, sensor observation and four spectral layers",
        geometry_policy="fixed_platform_crossed",
        source_policy="independent_budget",
        flow_state_policy="blade_orders",
        tone_policy="order_synchronous",
        transfer_policy="modal_hybrid_v51",
        structure_policy="rayleigh_modal_v51",
        csd_policy="corcos_te_patches",
        latent_policy="hierarchical_priors",
        measurement_policy="time_series_welch",
        sensor_policy="observation_model",
    ),
}


def flags_for_stage(stage: str, overrides: dict | None = None) -> dict:
    if stage not in STAGES:
        raise ValueError(f"unknown stage {stage}; choose from {sorted(STAGES)}")
    flags = dict(STAGES[stage])
    if overrides:
        flags.update({k: v for k, v in overrides.items() if v is not None})
    flags["stage"] = stage
    return flags


def fidelity_mask(freqs_hz, resolved_above_hz: float = 10000.0,
                  direct_above_hz: float | None = None,
                  interpolated_above_hz: float | None = None):
    """Return uint8 mask: 1 closure <=10 kHz, 0 unresolved >10 kHz.

    Levels 2 and 3 are reserved for verified solver/interpolation evidence and
    are not set in this CPU-only release.
    """
    import numpy as np
    f = np.asarray(freqs_hz, float)
    out = np.full(f.shape, CLOSURE, dtype=np.uint8)
    out[f > resolved_above_hz] = UNRESOLVED
    if interpolated_above_hz is not None:
        out[(f > resolved_above_hz) & (f <= interpolated_above_hz)] = INTERPOLATED_FROM_VERIFIED_SOLVER
    if direct_above_hz is not None:
        out[f <= direct_above_hz] = DIRECT_SOLVER_RESOLVED
    return out
