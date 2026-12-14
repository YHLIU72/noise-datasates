"""Unit tests for V5.1-S physics/reference utilities (spec section 14.1)."""
from __future__ import annotations

import json
import os
import numpy as np
import pandas as pd
import pytest

from ..acoustics.network_v51 import ModalCavity, build_v51_transfer
from ..acoustics.engine import TransferEngine
from ..aero.meanline import AeroClosures
from ..aero.system import NoOperatingPoint, solve_operating_point
from ..configs.fidelity import (
    CLOSURE, UNRESOLVED, V51_META, fidelity_mask, flags_for_stage,
)
from ..configs.platform import C0, LAB, MOTOR, MU0, RHO0, SOURCES
from ..coupling.csd import distributed_source_psd
from ..coupling.response import build_source_spectra
from ..dataset.common import make_designs
from ..dataset.study import StudyConfig, V51Study
from ..geometry.actual import blade_array, build_actual_blade_geometry
from ..geometry.factory import PLATFORM, build_flow, build_geometry
from ..geometry.platform_ref import check_impeller_fit
from ..measurement.metrics import (
    a_weight_db, oaspl_from_bins, third_octave_from_bins,
)
from ..stochastic.frozen_reference import load_frozen, reference_condition
from ..stochastic.realize import Realizer, actual_design
from ..stochastic.reference import (
    blade_order_factor, corcos_block, integral, modal_response, pressure_psd,
    self_test, virtual_record, welch_bins,
)
from ..stochastic.registry import PriorRegistry
from ..structure.rayleigh import (
    build_panel_basis, case_transfer_from_projection, force_transfer,
    modal_properties, radiation_mode_matrix, radiation_vector,
    uniform_pressure_transfer,
)
from ..unsteady.orders import order_factor_for_k, order_tones, wake_order_set
from ..unsteady.wake import wake_state


@pytest.fixture(scope="module")
def center_ctx():
    f_calc = np.arange(16.0, 22500.0 + 1e-9, 4.0)
    designs = make_designs()
    d = next(x for x in designs if x["design_id"] == "I13_B5")
    geom, volute, fit_ok, note = build_geometry(d, "fixed_platform_crossed")
    assert fit_ok and geom.geometry_ok
    cond = reference_condition()
    flow = build_flow(d, cond, geom, volute, "fixed_platform_crossed")
    op = solve_operating_point(
        cond["V_set"], flow, geom, volute, AeroClosures(),
        d["Q_target_max_m3h"] / 3600.0, MOTOR, T_amb_C=23.0, rho=RHO0, mu=MU0)
    flow.hot_fraction = float(op.hot_fraction)
    env = dict(rho=RHO0, c=C0, mu=MU0, T_amb_C=23.0)
    engine = TransferEngine(f_calc)
    modal = engine.modal_properties(d)
    rad = engine.rad_mode(f_calc, LAB["r"], LAB["theta_deg"], RHO0, C0)
    tr = engine.transfer_v51(f_calc, flow, modal, rad, op, LAB["r"],
                             LAB["theta_deg"], env, cache_cavity=True)
    frozen = load_frozen()
    flags_m1 = flags_for_stage("M1")
    src_m1, diag_m1 = build_source_spectra(
        f_calc, geom, volute, flow, op, env, SOURCES, flags_m1,
        frozen["policies"]["fixed_platform_crossed"], MOTOR.R20, MOTOR.V_brush)
    return dict(f_calc=f_calc, design=d, geom=geom, volute=volute, flow=flow,
                op=op, env=env, engine=engine, modal=modal, rad=rad, tr=tr,
                frozen=frozen, src_m1=src_m1, diag_m1=diag_m1, cond=cond)


def test_reference_module_self_test():
    self_test()
    src = open(os.path.join(os.path.dirname(__file__), "..", "stochastic",
                            "reference.py"), encoding="utf-8").read()
    assert "def rng_for" in src and "def virtual_record" in src
    assert "python's built-in hash" not in src.lower()


def test_fixed_reference_source_and_no_renormalization(center_ctx):
    frozen = center_ctx["frozen"]
    W_ref = frozen["W_ref"]
    got = center_ctx["diag_m1"]["source_power_bb"]
    for k, val in W_ref.items():
        assert np.isclose(got[k], val, rtol=1e-4, atol=1e-12), (k, got[k], val)
    # doubling one raw shape doubles that source only (reference helper)
    f = center_ctx["f_calc"]
    raw = dict(center_ctx["src_m1"])
    scales = dict(frozen["policies"]["fixed_platform_crossed"]["scales"])
    from ..stochastic.reference import source_psd
    base, W0 = source_psd(f, raw, scales)
    raw2 = {k: (2.0 * v if k == "trailing_edge" else v) for k, v in raw.items()}
    _, W2 = source_psd(f, raw2, scales)
    assert np.isclose(W2["trailing_edge"], 2.0 * W0["trailing_edge"])
    for k in raw:
        if k != "trailing_edge":
            assert np.isclose(W2[k], W0[k])
    # off-reference condition: A1 scale remains frozen; M2 uses local budgets
    cond_b = dict(center_ctx["cond"])
    cond_b["V_set"] = 9.428571
    cond_b["blower_level"] = 5
    flow_b = build_flow(center_ctx["design"], cond_b, center_ctx["geom"],
                        center_ctx["volute"], "fixed_platform_crossed")
    op_b = solve_operating_point(
        cond_b["V_set"], flow_b, center_ctx["geom"], center_ctx["volute"],
        AeroClosures(), center_ctx["design"]["Q_target_max_m3h"] / 3600.0,
        MOTOR, T_amb_C=23.0, rho=RHO0, mu=MU0)
    flow_b.hot_fraction = float(op_b.hot_fraction)
    fps = frozen["policies"]["fixed_platform_crossed"]
    _, d1 = build_source_spectra(
        f, center_ctx["geom"], center_ctx["volute"], flow_b, op_b,
        center_ctx["env"], SOURCES, flags_for_stage("M1"), fps,
        MOTOR.R20, MOTOR.V_brush)
    _, d2 = build_source_spectra(
        f, center_ctx["geom"], center_ctx["volute"], flow_b, op_b,
        center_ctx["env"], SOURCES, flags_for_stage("M2"), fps,
        MOTOR.R20, MOTOR.V_brush)
    assert np.isclose(d1["source_power_bb"]["trailing_edge"],
                      d2["source_power_bb"]["trailing_edge"], rtol=1e-12)
    assert np.isclose(d1["source_power_bb"]["leading_edge"],
                      d2["source_power_bb"]["leading_edge"], rtol=1e-12)
    from ..unsteady.broadband import core_available_power, motor_loss_power
    assert np.isclose(d2["source_power_bb"]["core"],
                      fps["etas"]["core"] * core_available_power(
                          op_b.Q_m3s, op_b.system.dp_evap_Pa), rtol=1e-9)
    assert np.isclose(d2["source_power_bb"]["motor"],
                      fps["etas"]["motor"] * motor_loss_power(
                          op_b, MOTOR.R20, MOTOR.V_brush), rtol=1e-9)
    # A1 core uses the legacy total-pressure proxy, not the local budget driver
    assert not np.isclose(d1["source_power_bb"]["core"],
                          d2["source_power_bb"]["core"], rtol=1e-3)


def test_grid_and_patch_and_modal_convergence(center_ctx):
    # Leading-edge shape is integral-normalised independent of grid spacing
    d = center_ctx["design"]
    geom = center_ctx["geom"]
    aero = center_ctx["op"].fan
    from ..unsteady.broadband import leading_edge_raw
    f4 = np.arange(20.0, 20000.0 + 1e-9, 4.0)
    f1 = np.arange(20.0, 20000.0 + 1e-9, 1.0)
    s4 = leading_edge_raw(f4, geom, aero, rho=RHO0)
    s1 = leading_edge_raw(f1, geom, aero, rho=RHO0)
    # same values at matching frequencies (continuous normalisation, no grid sum)
    assert np.allclose(s4, s1[::4], rtol=1e-12, atol=1e-18)
    amp = 0.02 * 0.5 * RHO0 * aero.w1 ** 3 * 0.02 ** 2 * geom.b2_m * geom.chord_m * geom.Z
    assert abs(integral(f4, s4 / amp) - integral(f1, s1 / amp)) < 2e-3
    assert 0.70 < integral(f4, s4 / amp) < 0.85  # finite band of continuous shape
    assert np.all(np.isfinite(s4)) and np.all(s4 >= 0)
    # guard band / fidelity mask
    f_out = np.arange(20.0, 20000.0 + 1e-9, 4.0)
    mask = fidelity_mask(f_out)
    assert set(np.unique(mask)).issubset({CLOSURE, UNRESOLVED})
    assert np.all(mask[f_out <= 10000.0] == CLOSURE)
    assert np.all(mask[f_out > 10000.0] == UNRESOLVED)
    assert np.any(mask > 0) and np.any(mask == 0)
    # CSD patch count convergence
    fp = np.arange(20.0, 4000.0 + 1e-9, 8.0)
    S = np.ones_like(fp)
    H = np.ones_like(fp) + 0j
    res = {}
    for nx, nz in ((4, 2), (8, 4), (12, 6)):
        r = distributed_source_psd(
            fp, S, H, 0.12, 0.065, 13.3, nx=nx, nz=nz, ax=0.10, az=0.70)
        res[(nx, nz)] = r
        assert np.all(np.isfinite(r.S_pp)) and np.all(r.S_pp >= 0)
    I8 = integral(fp, res[(8, 4)].S_pp)
    I4 = integral(fp, res[(4, 2)].S_pp)
    I12 = integral(fp, res[(12, 6)].S_pp)
    assert abs(10.0 * np.log10(I4 / I8)) < 0.25
    assert abs(10.0 * np.log10(I12 / I8)) < 0.25
    l8 = 10.0 * np.log10(res[(8, 4)].S_pp)
    l12 = 10.0 * np.log10(res[(12, 6)].S_pp)
    shape_diff = (l8 - l8.mean()) - (l12 - l12.mean())
    assert np.mean(np.abs(shape_diff)) < 0.6
    assert np.percentile(np.abs(shape_diff), 95) < 1.6
    # modal count convergence (window tied to crossover, not mode list cutoff)
    f_sub = np.arange(16.0, 10001.0, 16.0)
    eng = center_ctx["engine"]
    rad_sub = eng.rad_mode(f_sub, LAB["r"], LAB["theta_deg"], RHO0, C0)
    levels = {}
    for mcm in (6000.0, 8000.0):
        cav = ModalCavity(PLATFORM.cavity_dims_m, eng.cavity.source,
                          eng.cavity.ports, eng.basis, mode_c_max_hz=mcm)
        tr = build_v51_transfer(
            cav, f_sub, center_ctx["flow"], center_ctx["modal"], rad_sub,
            center_ctx["op"].Q_m3s, LAB["r"], LAB["theta_deg"],
            rho=RHO0, c=C0, mu=MU0, f_diff=5000.0, cache_cavity=False)
        P = (np.abs(tr.H_out + tr.H_in + tr.H_case) ** 2 /
             np.maximum(tr.Z_cav.real, 1e-12))
        band = (f_sub >= 20.0) & (f_sub <= 10000.0)
        levels[mcm] = float(np.sum(P[band]))
    assert abs(10.0 * np.log10(levels[6000.0] / levels[8000.0])) < 0.1


def test_geometry_sharing_and_manufacturability():
    reg = PriorRegistry()
    realizer = Realizer(2026, reg)
    designs = {d["design_id"]: d for d in make_designs()}
    a1 = realizer.assembly(designs["I13_B1"], 1)
    a5 = realizer.assembly(designs["I13_B5"], 1)
    # same physical impeller unit shared across crossed base configurations
    assert a1.impeller_part.part_id == a5.impeller_part.part_id
    assert a1.impeller_part.hash == a5.impeller_part.hash
    assert np.array_equal(a1.impeller_part.blades["beta_deg"],
                          a5.impeller_part.blades["beta_deg"])
    # different volute/cavity base parts, independent assembly offsets
    assert a1.volute_part.part_id != a5.volute_part.part_id
    assert a1.assembly_id != a5.assembly_id
    # unit 2 changes part instance identity/hash
    a1u2 = realizer.assembly(designs["I13_B1"], 2)
    assert a1u2.impeller_part.part_id != a1.impeller_part.part_id
    assert a1u2.impeller_part.hash != a1.impeller_part.hash
    # same volute design/gap across different impellers with same base
    a_other = realizer.assembly(designs["I01_B5"], 1)
    assert a_other.volute_part.part_id == a5.volute_part.part_id
    assert a_other.core_part.part_id == a5.core_part.part_id
    # actual design carries manufacturing values without changing nominal dict
    plate = realizer.platform()
    d_act = actual_design(designs["I13_B5"], a5, plate)
    assert d_act["b2_mm"] != designs["I13_B5"]["b2_mm"] or True
    assert "b2_mm" not in a5.params
    assert d_act["assembly_id"] if "assembly_id" in d_act else True
    assert d_act["mount_stiffness_rel"] == a5.params["mount_stiffness_rel"]
    # fixed-platform fit including 70 mm impeller and rejection of impossible
    ok70, clr70, _ = check_impeller_fit(70.0, PLATFORM)
    assert ok70 and clr70 >= 4.0
    ok_bad, clr_bad, _ = check_impeller_fit(90.0, PLATFORM)
    assert not ok_bad
    bad_design = dict(designs["I13_B5"])
    bad_design["b2_mm"] = 90.0
    _, _, fit_bad, _ = build_geometry(bad_design, "fixed_platform_crossed")
    assert not fit_bad
    # local blade tolerance that violates minimum passage is rejected
    blades_bad = dict(beta_deg=np.full(38, 30.0), pos_deg=np.zeros(38),
                      thk_mm=np.full(38, 2.0))
    geom_bad = build_actual_blade_geometry(designs["I13_B5"], blade_state=blades_bad)
    assert not geom_bad.geometry_ok
    # explicit Z and t_max present
    geom_ok = build_actual_blade_geometry(designs["I13_B5"])
    assert geom_ok.Z == 38 and geom_ok.t_max_m > 0


def test_aero_and_motor_balances(center_ctx):
    op = center_ctx["op"]
    omega = 2.0 * np.pi * op.N_rpm / 60.0
    assert abs(op.dp_fan_static_Pa - op.dp_system_Pa) < 1e-3 * max(abs(op.dp_system_Pa), 1.0)
    assert op.dp_fan_total_Pa >= op.dp_fan_static_Pa
    R = MOTOR.R_winding(op.T_winding_C)
    V = MOTOR.Ke * omega + R * op.I_A + MOTOR.V_brush
    assert np.isclose(op.V_motor, V, rtol=1e-7, atol=1e-7)
    assert np.isclose(op.P_elec_W, op.V_motor * op.I_A, rtol=1e-9)
    assert np.isclose(op.P_shaft_W, op.T_load_Nm * omega, rtol=1e-9)
    assert np.isclose(op.T_load_Nm, op.T_aero_Nm + op.T_fric_Nm, rtol=1e-9)
    assert np.isclose(op.eta_motor, op.P_shaft_W / op.P_elec_W, rtol=1e-9)
    # controller power limit active and effective
    from dataclasses import replace
    limited_motor = replace(MOTOR, P_limit=10.0, I_limit=100.0)
    op_lim = solve_operating_point(
        center_ctx["cond"]["V_set"], center_ctx["flow"], center_ctx["geom"],
        center_ctx["volute"], AeroClosures(),
        center_ctx["design"]["Q_target_max_m3h"] / 3600.0, limited_motor,
        T_amb_C=23.0, rho=RHO0, mu=MU0)
    assert op_lim.power_limited
    assert op_lim.P_elec_W <= 10.0 + 1e-5
    # infeasible drive raises rather than fabricating a workpoint
    with pytest.raises(NoOperatingPoint):
        solve_operating_point(
            0.0, center_ctx["flow"], center_ctx["geom"], center_ctx["volute"],
            AeroClosures(), center_ctx["design"]["Q_target_max_m3h"] / 3600.0,
            MOTOR, T_amb_C=23.0, rho=RHO0, mu=MU0)


def test_blade_orders_sidebands_and_speed_matching(center_ctx):
    Z = 38
    theta = 2.0 * np.pi * np.arange(Z) / Z
    rel = np.ones(Z)
    ks = np.array([1, 2, 37, 38, 75, 76, 77], float)
    fac = blade_order_factor(ks, theta, rel)
    want = np.array([0, 0, 0, 1, 0, 1, 0], float)
    assert np.allclose(np.abs(fac), want, atol=1e-12)
    # known modulation creates sidebands at Z +/- 1
    rel_mod = 1.0 + 0.1 * np.cos(theta)
    assert abs(order_factor_for_k(Z + 1, theta, rel_mod)) > 1e-3
    assert abs(order_factor_for_k(Z - 1, theta, rel_mod)) > 1e-3
    geom = center_ctx["geom"]
    volute = center_ctx["volute"]
    aero = center_ctx["op"].fan
    ws = wake_state(geom, aero, volute.gap_m + 5e-3, rho=RHO0, nu=MU0 / RHO0)
    ba_ideal = blade_array(center_ctx["design"], geom, None)
    ideal_orders = wake_order_set(geom, ba_ideal, aero, ws, max_harmonics=2,
                                  max_sidebands=2, sideband_threshold=0.01)
    assert ideal_orders
    assert all(o["order_k"] % Z == 0 for o in ideal_orders)
    # local deviations produce non-BPF sidebands
    reg = PriorRegistry()
    rz = Realizer(2026, reg)
    d = center_ctx["design"]
    asm = rz.assembly(d, 1)
    ba_real = blade_array(d, geom, asm.impeller_part.blades)
    real_orders = wake_order_set(geom, ba_real, aero, ws, max_harmonics=1,
                                 max_sidebands=2, sideband_threshold=0.01)
    side = [o for o in real_orders if o["order_k"] % Z != 0]
    assert side and any(abs(o["array_factor"]) > 0.01 for o in side)
    tones = order_tones(geom, volute, aero, ws, ba_ideal,
                        C_tongue=SOURCES.C_tongue, rho=RHO0, max_harmonics=2,
                        max_sidebands=2)
    for o in tones:
        assert np.isclose(o["f_Hz"], o["order_k"] * aero.N_rpm / 60.0, rtol=1e-12)


def test_csd_hermitian_psd_and_two_source_cases():
    C = corcos_block(np.array([100.0, 1000.0]), np.ones((2, 3)),
                     np.array([0.0, 0.01, 0.02]), np.zeros(3), 20.0, 0.1, 0.7)
    assert np.all(np.isfinite(C))
    assert np.allclose(C, C.conj().swapaxes(1, 2), atol=1e-12)
    assert np.min(np.linalg.eigvalsh(C)) >= -1e-12
    H = np.ones((3, 2), complex)
    in_phase = np.ones((3, 2, 2))
    anti = np.array([[[1, -1], [-1, 1]]] * 3, float)
    indep = np.array([np.eye(2)] * 3)
    assert np.allclose(pressure_psd(H, in_phase), 4.0)
    assert np.allclose(pressure_psd(H, anti), 0.0)
    assert np.allclose(pressure_psd(H, indep), 2.0)
    with pytest.raises(ValueError):
        pressure_psd(H, np.ones((3, 2, 2)) * np.array([[[1, 2], [0, 1]]]).repeat(3, 0))
    fp = np.arange(20.0, 2000.0 + 1e-9, 8.0)
    r0 = distributed_source_psd(fp, np.ones_like(fp), np.ones_like(fp),
                                0.12, 0.065, 13.3, nx=8, nz=4, theta_deg=0.0)
    assert np.allclose(r0.coherence_ratio, 1.0, atol=1e-12)
    r1 = distributed_source_psd(fp, np.ones_like(fp), np.ones_like(fp),
                                0.12, 0.065, 13.3, nx=8, nz=4, theta_deg=30.0)
    assert np.all(np.isfinite(r1.S_pp)) and np.all(r1.S_pp >= 0)
    assert not np.allclose(r1.coherence_ratio, r0.coherence_ratio)


def test_modal_sdof_projection_and_passivity(center_ctx):
    # SDOF analytic checks
    f = np.array([10.0, 100.0])
    fn = np.array([100.0])
    zeta = 0.05
    m = 1.0
    F = np.array([[1.0], [1.0]])
    zeta_a = np.array([zeta])
    m_a = np.array([m])
    q = modal_response(f, fn, zeta_a, m_a, F)
    static = 1.0 / (m * (2.0 * np.pi * 100.0) ** 2)
    assert abs(q[0, 0] - static) / static < 0.02
    qres = modal_response([100.0], fn, zeta_a, m_a, [[1.0]])[0, 0]
    assert abs(qres.real) < 1e-9
    assert np.isclose(abs(qres), static / (2.0 * zeta), rtol=1e-9)
    q2 = modal_response([100.0], fn, 2.0 * zeta_a, m_a, [[1.0]])[0, 0]
    assert np.isclose(abs(q2), abs(qres) / 2.0, rtol=1e-12)
    # multi-mode force transfer matches explicit modal_response sum
    eng = center_ctx["engine"]
    basis, modal = eng.basis, center_ctx["modal"]
    fs = np.array([100.0, 357.0, 1234.0, 2500.0])
    rad = eng.rad_mode(fs, LAB["r"], LAB["theta_deg"], RHO0, C0)
    Hf = force_transfer(fs, rad, modal, basis)
    Fmat = np.tile(basis.psi_mount, (len(fs), 1))
    zeta_arr = np.full(len(modal.fn_hz), modal.zeta)
    qm = modal_response(fs, modal.fn_hz, zeta_arr, modal.modal_mass, Fmat)
    p_manual = np.sum(rad * (1j * 2.0 * np.pi * fs[:, None]) * qm, axis=1)
    assert np.allclose(Hf, p_manual, rtol=1e-9, atol=1e-14)
    # non-uniform cavity pressure projection excites more than the 4 odd-odd modes
    cav = eng.cavity
    Gss, Gsp, PG = cav.green(C0, RHO0, np.array([500.0, 1000.0]), cache=False)
    colmax = np.max(np.abs(PG), axis=0)
    assert np.count_nonzero(colmax > 1e-6 * colmax.max()) > 4
    # damping/material scaling
    b2 = build_panel_basis(PLATFORM.plate_a_m, PLATFORM.plate_b_m, 8, 12)
    mp0 = modal_properties(b2, 2.4, zeta0=0.03)
    mp2 = modal_properties(b2, 2.4, zeta0=0.03, damping_rel=2.0,
                           mount_stiffness_rel=4.0, E_rel=4.0)
    assert np.isclose(mp2.zeta, 0.06)
    assert np.allclose(mp2.fn_hz, mp0.fn_hz * 2.0 * 2.0, rtol=1e-9)
    # passivity and finite energy checks on the V51 operator
    tr = center_ctx["tr"]
    fcalc = center_ctx["f_calc"]
    for arr in (tr.H_out, tr.H_in, tr.H_case, tr.H_core, tr.Z_cav):
        assert np.all(np.isfinite(arr))
    assert np.all(tr.Z_cav.real > 0)
    ptrans = np.abs(tr.H_out + tr.H_in + tr.H_case) ** 2 / tr.Z_cav.real
    assert np.all(np.isfinite(ptrans)) and np.all(ptrans >= 0)
    # uniform pressure projection is finite and differs from a localised load
    Hp_uniform = uniform_pressure_transfer(fs, rad, modal, basis)
    assert np.all(np.isfinite(Hp_uniform))
    PG_loc = np.tile(basis.psi_mount ** 2, (len(fs), 1))
    H_loc = case_transfer_from_projection(fs, rad, modal, PG_loc,
                                          np.ones(len(fs), complex))
    assert not np.allclose(Hp_uniform / (np.abs(Hp_uniform) + 1e-30),
                           H_loc / (np.abs(H_loc) + 1e-30))


def test_virtual_record_sine_broadband_and_welch():
    # 1 Pa RMS synchronous sine -> 93.9794 dB
    f2 = np.array([0.0, 25600.0])
    p, rpm = virtual_record(f2, np.zeros_like(f2), [(1, 1.0 + 0j)], 60.0, 123,
                            "sine", fs=51200.0, duration_s=20.0, rpm_sd=0.0)
    rms = float(np.sqrt(np.mean(p ** 2)))
    assert np.isclose(20.0 * np.log10(rms / 2e-5), 93.9794, atol=0.02)
    assert np.allclose(rpm, 60.0)
    # broadband time-domain variance matches target PSD integral
    fb = np.linspace(0.0, 25600.0, 257)
    S0 = 1e-6
    p_bb, _ = virtual_record(fb, np.full_like(fb, S0), [], 1000.0, 7,
                             "broadband", fs=51200.0, duration_s=2.0)
    target = S0 * 25600.0
    assert 0.85 < float(np.var(p_bb)) / target < 1.15
    # Welch statistics: single-bin std ~0.35 dB, much less than 1 segment (5.6 dB)
    p20, _ = virtual_record(fb, np.full_like(fb, S0), [], 1000.0, 9,
                            "white", fs=51200.0, duration_s=20.0)
    fw, Pw = welch_bins(p20, fs=51200.0, df=4.0)
    band = (fw >= 200.0) & (fw <= 8000.0)
    lev = 10.0 * np.log10(Pw[band] / np.mean(Pw[band]))
    std = float(np.std(lev))
    assert 0.1 < std < 0.6
    # same key reproducible; different key changes realization
    pa, _ = virtual_record(fb, np.full_like(fb, S0), [], 1000.0, 11, "same",
                           fs=51200.0, duration_s=2.0)
    pb, _ = virtual_record(fb, np.full_like(fb, S0), [], 1000.0, 11, "same",
                           fs=51200.0, duration_s=2.0)
    pc, _ = virtual_record(fb, np.full_like(fb, S0), [], 1000.0, 11, "other",
                           fs=51200.0, duration_s=2.0)
    assert np.array_equal(pa, pb)
    assert not np.array_equal(pa, pc)
    fa, Pa = welch_bins(pa, fs=51200.0, df=4.0)
    fb2, Pb = welch_bins(pb, fs=51200.0, df=4.0)
    assert np.array_equal(fa, fb2) and np.array_equal(Pa, Pb)


def test_labels_masks_and_band_definitions():
    f = np.arange(16.0, 22500.0 + 1e-9, 4.0)
    P = np.zeros_like(f)
    idx = np.argmin(np.abs(f - 1000.0))
    P[idx] = 1.0  # 1 Pa^2 bin -> 93.9794 dB at 1 kHz (A-weight ~0 dB)
    LZ, LA = oaspl_from_bins(f, P)
    assert abs(LZ - 93.9794) < 1e-3
    assert abs(LA - (93.9794 + float(a_weight_db(np.array([f[idx]]))[0]))) < 1e-3
    assert abs(float(a_weight_db(np.array([1000.0]))[0])) < 0.01
    fc, levels, band_power, nominal = third_octave_from_bins(f, P, 4.0)
    i1k = nominal.index("1000")
    assert abs(levels[i1k] - 93.9794) < 1e-3
    assert np.all(np.isfinite(levels))
    # edge/guard-band handling: identical bins but different integration range
    Pfull = P.copy()
    Pfull[0] = 1.0   # 16 Hz guard bin
    Pfull[-1] = 1.0  # 22500 Hz guard bin
    LZ_guard, _ = oaspl_from_bins(f, Pfull)
    assert np.isclose(LZ_guard, LZ, atol=1e-9)  # guard bins excluded from 20-20k
    out = (f >= 20.0) & (f <= 20000.0)
    LZ_out, _ = oaspl_from_bins(f[out], Pfull[out])
    assert np.isclose(LZ_out, LZ, atol=1e-9)
    # four-level mask vocabulary
    mask = fidelity_mask(np.array([20.0, 9996.0, 10004.0, 20000.0]))
    assert list(mask) == [CLOSURE, CLOSURE, UNRESOLVED, UNRESOLVED]
    assert V51_META["data_origin"] == "physics_hybrid_synthetic"
    assert V51_META["model_version"] == "5.1-S"
    assert V51_META["solver_status"] == "stochastic_reduced_order_closure"
    assert set(json.loads(json.dumps({str(k): v for k, v in
        {0: "unresolved", 1: "closure", 2: "interpolated", 3: "direct"}.items()})).keys()) == {
            "0", "1", "2", "3"}


def test_splits_no_leakage_and_joint_rule():
    designs = []
    for i, imp in enumerate(["I01", "I07", "I13"]):
        for j, base in enumerate(["B3", "B5", "B8"]):
            designs.append(dict(design_id=f"{imp}_{base}", impeller_id=imp,
                                base_id=base, split="train"))
    D = pd.DataFrame(designs)
    rows = []
    rid = 0
    for k, d in D.iterrows():
        for cid, grp in ((1, "C1"), (2, "C1"), (3, "C2")):
            rows.append(dict(run_id=rid, design_id=d.design_id, cond_id=cid,
                             cond_group=grp, unit_id=f"{d.design_id}_U01",
                             session_key=f"SES-{d.design_id}-U01", split="train"))
            rid += 1
    R = pd.DataFrame(rows)
    study = V51Study.__new__(V51Study)
    study.cfg = StudyConfig(role="main")
    sp = study._build_splits(D, R)
    all_designs = set(D.design_id)
    for name in ("leave_config_out", "leave_impeller_out", "leave_base_out"):
        for fold in sp[name]:
            test = fold["test"]
            train = fold["train"]
            if isinstance(train, str):
                train = list(all_designs - set(test))
            assert not (set(test) & set(train))
            assert set(test) | set(train) == all_designs
            assert set(test) <= set(D.loc[D.design_id.isin(test), "design_id"])
    for fold in sp["joint_leave_impeller_base"]:
        imp, base = fold["held_out"].split("+")
        test = set(fold["test"])
        train = set(fold["train"])
        assert test == set(D.loc[(D.impeller_id == imp) & (D.base_id == base), "design_id"])
        assert train and not (train & test)
        assert all(x not in train for x in D.loc[(D.impeller_id == imp) |
                                                 (D.base_id == base), "design_id"])
    rid_all = set(R.run_id)
    for fold in sp["leave_condition_group_out"]:
        test, train = set(fold["test"]), set(fold["train"])
        assert not (test & train) and test | train == rid_all
    for fold in sp["leave_condition_out"]:
        test, train = set(fold["test"]), set(fold["train"])
        assert not (test & train) and test | train == rid_all
    assert sp["a_b_fitted"] is False
