"""HVAC V5.1-S stochastic multi-physics reduced-order data generator.

This package implements the V5.1-S specification: fixed-reference and
independent broadband source amplitudes, shared fixed-platform geometry,
blade-order/loading coupling, Corcos source CSD, modal cavity/plate transfer,
hierarchical manufacturing/assembly/session priors and time-series virtual
measurement with Welch estimation.

It remains reduced-order synthesis (`physics_hybrid_synthetic`, `L_rom`,
`stochastic_reduced_order_closure`).  It is NOT measured data and NOT a
CFD/FEA solution; V5-M/V5-H external anchors were not executed.
"""
__version__ = "5.1-S"
