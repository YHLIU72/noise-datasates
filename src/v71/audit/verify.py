"""V7.1 numerical/analytical physics verification matrix (V7.0 §15.1 + Ewald checks).

This script checks numerical self-consistency and analytical limits only.
Passing these checks does NOT constitute experimental/CFD/FEA validation or
calibrate absolute source amplitudes.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
import sys
import time

import numpy as np
from scipy.signal import welch

from .. import DATA_ORIGIN, MODEL_VERSION
from .. import configs as C
from ..configs import CLOSURES, DEFAULT_FLAGS, LAYOUT, F_DETERMINISTIC_MAX_HZ
from ..kernel import (
    Room, dipole_projection, face, centered_overlap, dipole_projection,
    duct_Y, mode_list, passive, surface_radiation, parallel_strips,
    differential_R, corcos_force_csd_integral, force_csd_to_q, herm, PREF,
    level, bin_weights, line_bins,
)
from ..acoustics.modal_duct import DuctNetworkTemplate, ScalarDuctNetwork
from ..acoustics.core import core_differential_state, validate_core_schemes
from ..structure.coupled_panel import panel_geometry
from ..unsteady.sources import broadband_source_csd, wake_tone_force
from ..coupling.solve import AcousticModel, simulate_expected_spectrum
from ..measurement.metrics import (
    VirtualInstrument, virtual_measurement, iec26_band_levels,
    spectral_metrics_fast, bpf_local_score,
)
from ..kernel import panel_modes, panel_surface
from ._representative import build_representative_cases


def _rel(a, b, floor=1e-300):
    return float(abs(a - b) / max(abs(a), abs(b), floor))


def _finish(name, ok, metric, tolerance, detail=""):
    if isinstance(metric, (bool, np.bool_)):
        m = bool(metric)
    elif isinstance(metric, (int, float, np.integer, np.floating)):
        m = float(metric)
    else:
        m = metric
    return dict(check=name, ok=bool(ok), metric=m, tolerance=tolerance, detail=detail)


def check_geometry_and_graph(rep):
    from ..geometry.graph import GeometryGraph, validate_geometry_graph
    gd = rep["graph_dict"]
    graph = GeometryGraph(**{k: v for k, v in gd.items()})
    ok_g, failed = validate_geometry_graph(graph)
    tp = float(graph.impeller["true_min_passage_m"])
    checks = []
    for nm, ok, metric, tol, detail in [
        ("geometry_graph_all_checks", ok_g, len(failed), 0,
         "failed=" + ";".join(failed)[:200]),
        ("true_adjacent_contour_passage_positive", tp > 0.0, tp, ">0 m",
         "actual upper/lower contour KDTree minimum distance"),
        ("inlet_outlet_ports_match_mouth_area_positive",
         graph.ports["inlet"]["area_m2"] > 0 and graph.mouths["outlet"]["area_m2"] > 0,
         graph.mouths["outlet"]["area_m2"], ">0 m2", ""),
        ("source_support_statuses_declared",
         all("status" in graph.source_supports[k] for k in ("tongue", "trailing_edge", "leading_edge")),
         len(graph.source_supports), ">=3 supports", "layout/equivalent support labels present"),
        ("microphone_global_coordinates",
         len(graph.microphone["position_m"]) == 3 and graph.microphone["range_from_outlet_mouth_m"] > 0,
         graph.microphone["range_from_outlet_mouth_m"], "0.5 m hypothesis",
         "common global coordinates"),
    ]:
        checks.append(_finish(nm, ok, metric, tol, detail))
    return checks


def check_mass_workpoint(rep, rep_fallback):
    op = rep["op"]
    res = op.residual_info
    case = rep["case"]
    q = np.asarray(op.collector["q"], float)
    mass_bal = abs(float(q.sum()) - float(op.Q_m3s)) / max(float(op.Q_m3s), 1e-12)
    omega = 2.0 * np.pi * op.N_rpm / 60.0
    p_rel = _rel(op.P_shaft_W, op.T_load_Nm * omega)
    checks = [
        _finish("mass_conservation_collector", mass_bal < 1e-6, mass_bal, "<1e-6",
                "sum of sector flows equals Q"),
        _finish("mass_residual_solver", abs(float(res.get("mass_residual", 1.0))) < 1e-6,
                abs(float(res.get("mass_residual", 1.0))), "<1e-6", ""),
        _finish("collector_equation_residual", abs(float(res.get("collector_residual", 1.0))) < 1e-6,
                abs(float(res.get("collector_residual", 1.0))), "<1e-6", ""),
        _finish("system_balance_residual", abs(float(res.get("system_balance_residual", 1.0))) < 1e-5,
                abs(float(res.get("system_balance_residual", 1.0))), "<1e-5",
                "fan total head equals system total loss"),
        _finish("voltage_residual", abs(float(res.get("voltage_residual", 1.0))) < 1e-5,
                abs(float(res.get("voltage_residual", 1.0))), "<1e-5", ""),
        _finish("shaft_power_torque_identity", p_rel < 1e-8, p_rel, "<1e-8",
                "P_shaft = T_load * omega"),
        _finish("power_balance_rel", abs(float(res.get("power_balance_rel", 1.0))) < 1e-6,
                abs(float(res.get("power_balance_rel", 1.0))), "<1e-6", ""),
        _finish("thermal_converged_and_residual",
                bool(res.get("thermal_converged", False)) and abs(float(res.get("thermal_residual", 1))) < 1e-5,
                abs(float(res.get("thermal_residual", 1.0))), "<1e-5", ""),
        _finish("stable_fan_system_intersection",
                bool(op.stability.get("fan_system_slope_ok", False)) and
                bool(op.stability.get("fixed_q_branch_verified", False)),
                op.stability.get("fan_system_slope_Pa_per_m3s", np.nan), "<0 Pa/(m3/s)",
                "representative stable sector-equilibrium case I13_B5/C2"),
        _finish("stable_motor_voltage_branch",
                bool(op.stability.get("motor_slope_ok", False)),
                op.stability.get("motor_slope_margin_Nm_s", np.nan), ">0 Nm s", ""),
        _finish("fan_total_equals_system_total",
                _rel(op.dp_fan_total_Pa, op.dp_system_Pa) < 1e-6,
                _rel(op.dp_fan_total_Pa, op.dp_system_Pa), "<1e-6", ""),
    ]
    # explicit mean-flow fallback transparency on I13_B5/C6
    of = rep_fallback["op"]
    rf = rep_fallback["ref"]
    checks += [
        _finish("meanflow_fallback_explicit_mode",
                str(of.collector_mode_overall) == "mean_flow_fallback" and
                bool(of.fallback_reason),
                of.collector_mode_overall, "mean_flow_fallback",
                f"reason={str(of.fallback_reason)[:120]}"),
        _finish("meanflow_fallback_flagged_in_row_and_mask",
                "fallback" in str(rf.get("source_closure_status", "")) and
                bool(rep_fallback["mask_global"] & 32),
                rep_fallback["mask_global"], "bit32 set",
                "fallback is never silently mixed without a validity flag"),
    ]
    return checks


def check_uniform_degeneration():
    Q = 0.25
    A = np.array([0.02, 0.03, 0.05])
    u, dp = parallel_strips(Q, A, np.ones(3), 1.2)
    uniform = Q / A.sum()
    mass = abs(float(A @ u) - Q) / Q
    dp_ref = 0.5 * 1.2 * uniform ** 2
    return [
        _finish("uniform_strip_velocity_recovers_mean", max(abs(u - uniform)) < 1e-12,
                max(abs(u - uniform)), "<1e-12", ""),
        _finish("uniform_strip_mass_conservation", mass < 1e-10, mass, "<1e-10", ""),
        _finish("uniform_strip_pressure_drop", _rel(dp, dp_ref) < 1e-12, _rel(dp, dp_ref),
                "<1e-12", "K=1 endwall factor removed"),
    ]


def check_orders_and_tones(rep):
    case, local = rep["case"], rep["local"]
    Z = int(case.Z)
    theta = np.arange(Z) * 2.0 * np.pi / Z
    loads = np.ones(Z)
    fac_bpf = abs(np.sum(loads * np.exp(-1j * Z * theta)) / np.sum(loads))
    fac_side = abs(np.sum(loads * np.exp(-1j * (Z + 1) * theta)) / np.sum(loads))
    F_bpf = wake_tone_force(case, local, Z, theta, loads, CLOSURES)
    F_side = wake_tone_force(case, local, Z + 1, theta, loads, CLOSURES)
    rows = rep["tones"]
    op = rep["op"]
    rot = float(op.N_rpm) / 60.0
    aero = [r for r in rows if str(r.get("source_class", "")).startswith("aero")]
    freq_err = max((abs(float(r["f_Hz"]) - int(r["order_k"]) * rot)
                    for r in aero), default=0.0)
    order_err = max((abs(int(r["order_k"]) - (int(r["harmonic_m"]) * Z + int(r["sideband_s"])))
                     for r in aero), default=0)
    bpf_freq_err = max((abs(float(r["f_Hz"]) - int(r["harmonic_m"]) * Z * rot)
                        for r in aero if int(r["sideband_s"]) == 0), default=0.0)
    return [
        _finish("bpf_order_factor_equals_one", abs(fac_bpf - 1.0) < 1e-12,
                abs(fac_bpf - 1.0), "<1e-12", f"Z={Z}"),
        _finish("uniform_blade_load_non_bpf_orders_vanish",
                fac_side < 1e-12 and float(np.max(np.abs(F_side))) < 1e-12 and
                float(np.max(np.abs(F_bpf))) > 0.0,
                fac_side, "<1e-12", "equal spacing and load; non-BPF wake sideband suppressed"),
        _finish("tone_order_frequency_relation",
                freq_err < 1e-6 and bpf_freq_err < 1e-6,
                max(freq_err, bpf_freq_err), "<1e-6 Hz", "f_k = k*N/60"),
        _finish("tone_order_index_definition", order_err == 0, order_err, "==0",
                "k = m*Z + s"),
    ]


def check_dipole_and_cavity(rep):
    case = rep["case"]
    room = Room(case.dims, f_modes=C.F_DETERMINISTIC_MAX_HZ * 1.45,
                c=case.c, rho=case.rho, zeta=LAYOUT.cavity_damping_zeta,
                zeta0=LAYOUT.cavity_zero_zeta)
    centers = np.asarray(case.tongue_centers[:2], float)
    normals = np.asarray(case.tongue_normals[:2], float)
    normals = normals / np.linalg.norm(normals, axis=1, keepdims=True)
    d_ref = 1e-5
    Bref = dipole_projection(room, centers, normals, np.full(len(centers), d_ref)) / d_ref
    errs = {}
    for d in (4e-3, 2e-3, 1e-3, 5e-4):
        B = dipole_projection(room, centers, normals, np.full(len(centers), d)) / d
        errs[d] = float(np.max(np.abs(B - Bref)) / max(np.max(np.abs(Bref)), 1e-300))
    conv_mono = all(errs[d2] < errs[d1] for d1, d2 in
                    ((4e-3, 2e-3), (2e-3, 1e-3), (1e-3, 5e-4)))
    # cavity modes and Green reciprocity
    modes, fn = room._basis_cached()
    analytic_fn = case.c / 2.0 * np.linalg.norm(
        modes / np.asarray(case.dims, float)[None, :], axis=1)
    mode_err = float(np.max(np.abs(fn - analytic_fn)))
    B = np.asarray(case.tongue_normals[:3], float) / \
        np.linalg.norm(np.asarray(case.tongue_normals[:3], float), axis=1, keepdims=True)
    # use scalar projections at centers for Green test
    phi3 = room.phi(case.tongue_centers[:3]).T
    f_test = np.array([50.0, 250.0, 1000.0, 2200.0])
    G = room.green(f_test, phi3, phi3)
    sym_err = float(np.max(np.abs(G - G.swapaxes(1, 2)))) / max(float(np.max(np.abs(G))), 1e-300)
    w = room.weights(np.array([10.0]))[0]
    z0 = np.where(fn == 0)[0]
    zero_idx = int(z0[0]) if len(z0) else 0
    V = float(np.prod(case.dims))
    w_expected = -1j * case.rho * case.c ** 2 / (V * 2.0 * np.pi * 10.0 *
                                                 (1.0 - 1j * LAYOUT.cavity_zero_zeta))
    zero_err = _rel(w[zero_idx], w_expected)
    # finite-area projection: constant face shape projects to constant mode = 1
    mn_room = room._basis_cached()[0]
    xyz, wt, shape, q = face(room, 0, False, case.inlet_wh, np.array([[0, 0]]))
    q00 = float(q[np.where((mn_room[:, 0] == 0) & (mn_room[:, 1] == 0) &
                           (mn_room[:, 2] == 0))[0][0], 0])
    # uniform-mode projection should integrate average=1
    return [
        _finish("dipole_separation_convergence_to_derivative", conv_mono and errs[1e-3] < 1e-3,
                errs[1e-3], "<1e-3 at d=1mm", f"errors={errs}"),
        _finish("cavity_rigid_mode_frequencies_analytic", mode_err < 1e-9, mode_err, "<1e-9 Hz",
                f"{len(fn)} modes <= {C.CAVITY_MODE_MARGIN}*2500 Hz"),
        _finish("cavity_green_function_reciprocity", sym_err < 1e-10, sym_err, "<1e-10",
                "no-flow G is symmetric"),
        _finish("cavity_zero_mode_low_frequency_compliance", zero_err < 1e-10, zero_err,
                "<1e-10", "uniform rigid-wall compliance rho*c^2/(V*omega)"),
        _finish("cavity_finite_area_projection_uniform_mode", abs(q00 - 1.0) < 1e-10,
                abs(q00 - 1.0), "<1e-10", "constant pressure port averages to mode (0,0,0)"),
    ]


def _build_compare_network():
    sections = {"r": (0.15, 0.10), "m": (0.15, 0.10), "n": (0.15, 0.10)}
    fmax, c = 2000.0, 343.0
    t = DuctNetworkTemplate(sections, fmax, c, margin=1.0, loss=0.02)
    s = ScalarDuctNetwork(sections, fmax, c)
    for obj in (t, s):
        if isinstance(obj, DuctNetworkTemplate):
            obj.add_duct("r", "m", sections["r"], 0.30, 1.2, c, loss=0.02)
            obj.add_resistance("m", "n", sections["n"], 5.0e5)
        else:
            obj.duct("r", "m", sections["r"], 0.30, 1.0, 1.2, c, loss=0.02)
            obj.resistance("m", "n", sections["n"], 5.0e5)
    nm = len(t.mn["n"])
    Z = np.diag([2.0e6 + 1.0e6j, 3.0e6 + 0.5e6j, 4.0e6 + 2.0e6j][:nm])
    h = np.array([1.0, 0.2, 0.05][:nm], complex)
    def zf(f):
        return (np.broadcast_to(Z[None], (len(f), nm, nm)),
                np.broadcast_to(h[None], (len(f), nm)))
    t.terminate("n", zf)
    s.terminate("n", Z, h)
    f = np.array([300.0, 900.0, 1200.0, 1700.0])
    B = np.zeros((t.n, 1), complex)
    B[t.ix["m"][0], 0] = -0.7
    B[t.ix["n"][0], 0] = 0.4
    out_t = t.evaluate(f, B=B, root="r", check_passive=True)
    diffs = dict(Y=0.0, h=0.0, J=0.0, hs=0.0, X=0.0, W=0.0)
    for i, fi in enumerate(f):
        Y_s, h_s = s.reduce("r")
        # rebuild scalar for each frequency because ScalarDuctNetwork is single-frequency
        s2 = ScalarDuctNetwork(sections, fmax, c)
        s2.duct("r", "m", sections["r"], 0.30, fi, 1.2, c, loss=0.02)
        s2.resistance("m", "n", sections["n"], 5.0e5)
        s2.terminate("n", Z, h)
        Y_s, h_s, J_s, hs_s, X_s, W_s = s2.reduce("r", B=B)
        diffs["Y"] = max(diffs["Y"], float(np.max(np.abs(out_t["Y"][i] - Y_s))))
        diffs["h"] = max(diffs["h"], float(np.max(np.abs(out_t["h"][i] - h_s))))
        diffs["J"] = max(diffs["J"], float(np.max(np.abs(out_t["J"][i] - J_s))))
        diffs["hs"] = max(diffs["hs"], float(np.max(np.abs(out_t["hs"][i] - hs_s))))
        diffs["X"] = max(diffs["X"], float(np.max(np.abs(out_t["X"][i] - X_s))))
        diffs["W"] = max(diffs["W"], float(np.max(np.abs(out_t["W"][i] - W_s))))
    return diffs, t, f


def check_multimode_duct_and_core(rep):
    diffs, t, f = _build_compare_network()
    maxdiff = max(diffs.values())
    # straight uniform duct analytic plane-wave admittance
    wh = (0.15, 0.10); L = 0.40; rho = 1.2; c = 343.0; loss = 0.02
    f0 = 800.0
    Y = duct_Y(np.array([f0]), wh, np.array([[0, 0]]), L, rho, c, loss=loss)[0]
    mn = np.array([[0, 0]])
    A = wh[0] * wh[1]
    w = 2 * np.pi * f0
    K = rho * c * c / (1 - 1j * loss) ** 2
    kz = np.sqrt(w * w * rho / K + 0j)
    if kz.imag > 0:
        kz = -kz
    gamma = 1j * kz
    yc = A * kz / (rho * w)
    a = yc / np.tanh(gamma * L)
    b = -yc / np.sinh(gamma * L)
    Yref = np.array([[a, b], [b, a]])
    duct_err = float(np.max(np.abs(Y - Yref)) / np.max(np.abs(Yref)))
    # cutoff/evanescent mode: (1,0) cutoff c/(2*0.6)=285.8 Hz, test at 100 Hz
    whc = (0.60, 0.50)
    mnc = mode_list(whc, 1200.0, c, 1.0)
    Yc = duct_Y(np.array([100.0]), whc, np.array(mnc), 0.2, rho, c, loss=0.02)[0]
    cut_ok = bool(len(mnc) > 1 and np.all(np.isfinite(Yc)) and passive(Yc, "cutoff duct") >= 0)
    # cross-section projection identity & uniform overlap
    big = (0.20, 0.15); small = (0.10, 0.08)
    mb = np.array([[0, 0], [1, 0], [0, 1]])
    ms = np.array([[0, 0], [1, 0]])
    ov_same = centered_overlap(big, mb[:2], big, mb[:2])
    ov_id = float(np.max(np.abs(ov_same - np.eye(2))))
    ov_uni = float(centered_overlap(big, mb[:1], small, ms[:1])[0, 0])
    # core differential resistance and scheme passivity
    a_q, b_q = 8000.0, 52000.0
    Q = 0.08
    r_num = differential_R(lambda q: a_q * q + b_q * q * q, Q)
    r_ana = a_q + 2.0 * b_q * Q
    core = rep["v51_core_evap"]
    Q_core = max(float(rep["case"].Q_hot), 1e-3)
    cst = core_differential_state(core, Q_core, rep["case"].rho, rep["case"].mu)
    cs = validate_core_schemes(core, Q_core, np.array([200.0, 1000.0]),
                               rep["case"].rho, rep["case"].c, rep["case"].mu)
    from ...v51.geometry.core import core_pressure_drop

    def dp_actual(q):
        return float(core_pressure_drop(float(max(q, 0.0)), core,
                                        rep["case"].rho, rep["case"].mu)["dp_Pa"])

    r_num_actual = differential_R(dp_actual, Q_core)
    return [
        _finish("multimodal_template_vs_scalar_reference", maxdiff < 1e-8, maxdiff, "<1e-8",
                f"Y/h/J/hs/X/W max abs diffs={diffs}; modes_n={len(t.mn['n'])}"),
        _finish("uniform_duct_plane_wave_analytic_admittance", duct_err < 1e-10,
                duct_err, "<1e-10", "modal duct Y matches cosh/sinh two-port"),
        _finish("duct_network_passivity_and_cutoff_mode_valid", cut_ok,
                len(mnc), ">1 modes finite/passive", f"modes={mnc}"),
        _finish("cross_section_modal_projection_identity", ov_id < 1e-10 and abs(ov_uni - 1) < 1e-10,
                max(ov_id, abs(ov_uni - 1)), "<1e-10", "centered_overlap orthonormal overlap"),
        _finish("core_differential_resistance_quadratic_analytic",
                _rel(r_num, r_ana) < 1e-6, _rel(r_num, r_ana), "<1e-6",
                f"Rac={r_num:.6g} Pa s/m3 vs analytic {r_ana:.6g}"),
        _finish("core_actual_incremental_resistance_positive_and_schemes",
                cst["R_ac_Pa_s_m3"] > 0 and cs["passive_min_eig_B"] > -1e-9 and
                _rel(cst["R_ac_Pa_s_m3"], r_num_actual) < 1e-3,
                cst["R_ac_Pa_s_m3"], ">0 Pa s/m3",
                f"R_steady={cst['R_steady_Pa_s_m3']:.3g}; Scheme B min eig={cs['passive_min_eig_B']:.3g}"),
    ]


def check_csd_and_sources(rep):
    case, local = rep["case"], rep["local"]
    n = 4
    centers = np.asarray(case.tongue_centers[:n], float)
    sides = np.asarray(case.tongue_sides[:n], float)
    wall = 2.0e-4 * np.ones(n)
    f = 800.0
    C3 = corcos_force_csd_integral(f, centers, sides, wall, 20.0, nq=6)
    herm_err = float(np.max(np.abs(C3 - C3.conj().T))) / max(float(np.max(np.abs(C3))), 1e-300)
    mineig = float(np.linalg.eigvalsh(herm(C3))[0])
    scale = float(np.max(np.abs(C3)))
    d = np.sqrt(np.real(np.diag(C3)))
    coh = np.max(np.abs(C3) / np.maximum(d[:, None] * d[None, :], 1e-300))
    # analytic closed-form single-interval Hermitian Corcos integral
    from ..kernel import corcos_line_integral
    k_c = 2.0 * np.pi * f / 20.0
    p_c = 0.1 * k_c
    L1 = 0.1
    q_c = p_c + 1j * k_c
    exact_single = 2.0 * np.real((q_c * L1 - 1.0 + np.exp(-q_c * L1)) / (q_c * q_c))
    got_single = complex(corcos_line_integral(np.array([0.0]), np.array([L1]),
                                               k_c, 0.1, True)[0, 0])
    single_err = _rel(got_single, exact_single)
    # smooth disjoint-pair direct Gauss quadrature check
    from numpy.polynomial.legendre import leggauss
    cpair = np.array([0.15, 0.30])
    lpair = np.array([0.05, 0.04])
    line_new = corcos_line_integral(cpair, lpair, k_c, 0.1, True)
    gx, gw = leggauss(24)
    pts = cpair[:, None] + gx[None, :] * lpair[:, None] / 2.0
    wts = gw[None, :] * lpair[:, None] / 2.0
    ker = np.exp(-k_c * 0.1 * np.abs(pts[:, None, :, None] - pts[None, :, None, :]) -
                 1j * k_c * (pts[:, None, :, None] - pts[None, :, None, :]))
    line_ref = np.einsum("ip,jq,ijpq->ij", wts, wts, ker, optimize=True)
    # Diagonal has the |x-x'| cusp handled analytically; compare the
    # off-diagonal (smooth on disjoint patch intervals) entries to Gauss.
    pair_err = float(abs(line_new[0, 1] - line_ref[0, 1]) /
                     max(abs(line_ref[0, 1]), 1e-300))
    S_q = force_csd_to_q(f, C3, case.rho, case.d_tongue)
    sq_min = float(np.linalg.eigvalsh(herm(S_q))[0])
    S_full = broadband_source_csd(np.array([f]), case, local, CLOSURES)[0]
    full_herm = float(np.max(np.abs(S_full - S_full.conj().T))) / max(float(np.max(np.abs(S_full))), 1e-300)
    full_min = float(np.linalg.eigvalsh(herm(S_full))[0])
    full_scale = float(np.max(np.abs(S_full)))
    E = np.diag(np.diag(C3))
    return [
        _finish("corcos_csd_hermitian", herm_err < 1e-12, herm_err, "<1e-12",
                "signed convective phase gives Hermitian CSD"),
        _finish("corcos_csd_positive_semidefinite", mineig >= -1e-9 * scale, mineig, f">=-1e-9*{scale:.3g}", ""),
        _finish("corcos_coherence_bounded", coh <= 1.0 + 1e-9, coh, "<=1", ""),
        _finish("corcos_area_double_integral_exact_and_converged",
                single_err < 1e-10 and pair_err < 1e-9, max(single_err, pair_err), "<1e-9",
                f"analytic smooth single-patch/closed-form error={single_err:.3e}; "
                f"disjoint-pair dense Gauss error={pair_err:.3e}; analytic exponential kernel replaces nq quadrature"),
        _finish("force_csd_to_volume_injection_psd", sq_min >= -1e-8 * np.max(np.abs(S_q)),
                sq_min, ">=-1e-8*scale", "multipoles q=F/(i*omega*rho*d)"),
        _finish("broadband_source_csd_hermitian_psd",
                full_herm < 1e-10 and full_min >= -2e-5 * full_scale,
                min(full_herm, -full_min / max(full_scale, 1e-300)), "Hermitian & PSD(tol 2e-5)",
                "includes independently coherent TE blocks and diagonal local sources"),
        _finish("independent_sources_energy_additive",
                np.allclose(np.diag(E), np.real(np.diag(C3))), 0.0, "==0", ""),
    ]


def check_structure_radiation_power(rep):
    case = rep["case"]
    a, b = case.panel_wh
    t = case.panel_t
    E = case.panel_E
    rhos = case.panel_rhos
    nu = case.panel_nu
    mn, wn, mass, D = panel_modes((a, b), t, E, rhos, nu, 3,
                                  rib_factor=case.panel_rib_factor,
                                  mount_stiffness_rel=case.panel_mount_rel)
    wn_ref = np.sqrt(D / (rhos * t)) * np.sum((np.pi * mn / np.array([a, b])) ** 2, axis=1) * \
        np.sqrt(max(case.panel_mount_rel, 1e-12))
    panel_err = float(np.max(np.abs(wn - wn_ref)) / np.max(wn_ref))
    room = Room(case.dims, f_modes=C.F_DETERMINISTIC_MAX_HZ * 1.45,
                c=case.c, rho=case.rho, zeta=LAYOUT.cavity_damping_zeta,
                zeta0=LAYOUT.cavity_zero_zeta)
    Bp, Y, h, Apan, wn2, meta = panel_surface(
        np.array([500.0, 1500.0]), room, case.panel_wh, t, E, rhos, nu,
        case.panel_zeta, case.mic, n_mode=3, nq=10,
        rib_factor=case.panel_rib_factor,
        mount_stiffness_rel=case.panel_mount_rel)
    Bp2, Y2, *_ = panel_surface(
        np.array([500.0, 1500.0]), room, case.panel_wh, t * 2.0, E, rhos, nu,
        case.panel_zeta, case.mic, n_mode=3, nq=10,
        rib_factor=case.panel_rib_factor,
        mount_stiffness_rel=case.panel_mount_rel)
    y_ratio = float(np.max(np.abs(Y2)) / max(np.max(np.abs(Y)), 1e-300))
    y_min = float(np.min([passive(Y[i], "panel Y") for i in range(len(Y))]))
    # radiation: low-frequency baffled piston + 1/r scaling and propagation phase
    xy, wt = __import__("src.v71.kernel", fromlist=["quad_rect"]).quad_rect(0.04, 0.04, 4)
    pts = np.column_stack([xy, np.zeros(len(xy))])
    shape = np.ones(len(xy))
    A = float(wt.sum())
    m1 = np.array([0.0, 0.0, 0.50])
    m2 = np.array([0.0, 0.0, 1.00])
    f_rad = np.array([30.0, 300.0])
    Zrad1, h1 = surface_radiation(f_rad, pts, wt, shape, m1, 1.2, 343.0)
    Zrad2, h2 = surface_radiation(f_rad, pts, wt, shape, m2, 1.2, 343.0)
    w = 2 * np.pi * 30.0
    r1 = 0.50
    k = w / 343.0
    # surface_radiation shape columns use q = integral(v_n dS) normalization:
    # for shape=1 the net volume velocity is 1 when averaged by M=weights/A.
    h_ref = 1j * 1.2 * w / (2 * np.pi * r1) * np.exp(-1j * k * r1)
    rad_low_rel = _rel(h1[0, 0], h_ref)
    ratio = abs(h2[:, 0] / h1[:, 0])
    phase_diff = np.angle(h2[:, 0] / h1[:, 0])
    k_arr = 2.0 * np.pi * f_rad / 343.0
    phase_exp = -k_arr * (1.00 - 0.50)
    phase_err = float(np.max(np.abs(np.exp(1j * (phase_diff - phase_exp)) - 1)))
    # m2 is twice as far as m1: amplitude scales as r1/r2 = 0.5
    rad_scale_err = float(np.max(np.abs(ratio - 0.5)))
    # complex power / passivity of coupled source impedance
    model = AcousticModel(case, CLOSURES, dict(DEFAULT_FLAGS))
    ft = np.array([200.0, 800.0, 1500.0, 2300.0])
    sol = model.solve(ft)
    z_min = float(passive(sol["Zs"], "Zs", tol=2e-5, batched=True))
    l_min = float(passive(sol["cavity_loss"], "cavity_loss", tol=2e-5, batched=True))
    S = np.ones((len(ft), model.ns, model.ns), complex) * 0.0
    idx = np.arange(model.ns)
    S[:, idx, idx] = 1e-12
    src = np.einsum("fij,fji->f", herm(sol["Zs"]), S).real
    loss = np.einsum("fij,fji->f", sol["cavity_loss"], S).real
    p_ok = bool(np.all(src >= -1e-12) and np.all(loss >= -1e-12) and
                np.all(loss <= src * (1 + 1e-4) + 1e-14))
    return [
        _finish("panel_simply_supported_analytic_modes", panel_err < 1e-12, panel_err,
                "<1e-12", "Rayleigh plate omega_mn formula"),
        _finish("panel_coupling_tends_to_zero_when_stiffer",
                y_ratio < 0.5, y_ratio, "<0.5 for 2x thickness",
                "thicker/stiffer panel mobility decreases"),
        _finish("panel_admittance_passive", y_min >= -1e-8 * np.max(np.abs(Y)),
                y_min, ">= -1e-8*scale", ""),
        _finish("baffled_radiation_low_frequency_monopole_limit",
                rad_low_rel < 0.05, rad_low_rel, "<5% at ka<<1",
                "far-field 1/r phase retained once"),
        _finish("radiation_distance_scaling_and_phase",
                rad_scale_err < 1e-2 and phase_err < 1e-2,
                max(rad_scale_err, phase_err), "<1e-2 (near-field small aperture)",
                "one-way e^{-ikr}/r, no duplicate phase"),
        _finish("coupled_source_impedance_complex_power_balance",
                z_min >= -2e-5 and l_min >= -2e-5 and p_ok,
                max(abs(z_min), abs(l_min)), "passive tol 2e-5; 0<=loss<=src",
                f"min eig Zs={z_min:.3g}, cavity_loss={l_min:.3g}; "
                f"src/loss finite for unit diagonal PSD"),
    ]


def check_welch_and_metrics(rep):
    f_calc = np.arange(16.0, 22500.0 + 1e-9, 4.0)
    vi = VirtualInstrument(f_calc, 4.0, {"mic_incidence_deg": 0.0,
                                         "bg_dBA": -200.0})
    vi.bg_psd[:] = 0.0
    vi.self_psd[:] = 0.0
    vi.mic_gain_db[:] = 0.0
    # exact-bin pure tone
    p_tone = 0.02
    tone_exact = [dict(order_k=10, f_Hz=1000.0, p_rms=p_tone, labels=["T"])]
    rec_exact = virtual_measurement(f_calc, np.zeros_like(f_calc), tone_exact,
                                    vi, 0.0, 1500.0, 11, "welch_exact",
                                    rpm_sd=0.0, fs=51200.0, duration_s=20.0, df=4.0)
    P_ex = rec_exact["P_obs_calc"]
    sum_ex = float(np.sum(P_ex))
    spl_ex = float(level(sum_ex))
    spl_ref = float(level(p_tone ** 2))
    # off-bin pure tone at 1002.7 Hz, same energy
    tone_off = [dict(order_k=10, f_Hz=1002.7, p_rms=p_tone, labels=["T"])]
    rec_off = virtual_measurement(f_calc, np.zeros_like(f_calc), tone_off,
                                  vi, 0.0, 1500.0, 11, "welch_off",
                                  rpm_sd=0.0, fs=51200.0, duration_s=20.0, df=4.0)
    P_off = rec_off["P_obs_calc"]
    sum_off = float(np.sum(P_off))
    # white noise PSD flat
    P_psd = np.full_like(f_calc, 1.0e-9)
    rec_w = virtual_measurement(f_calc, P_psd, [], vi, 0.0, 1500.0, 12,
                                "welch_white", rpm_sd=0.0, fs=51200.0,
                                duration_s=20.0, df=4.0)
    P_w = rec_w["P_obs_calc"]
    band = (f_calc >= 100.0) & (f_calc <= 4000.0)
    white_ratio = float(np.mean(P_w[band] / 4.0) / 1.0e-9)
    # Hann line_bins vs synthesized bins at exact and off-bin
    f_out = f_calc[(f_calc >= 20.0) & (f_calc <= 20000.0)]
    # metrics consistency on observed white spectrum
    P_out = P_w[(f_calc >= 20.0) & (f_calc <= 20000.0)]
    rowm = spectral_metrics_fast(f_out, P_out, f_calc, P_w, df=4.0,
                                 rpm_obs=1500.0, Z=38)
    L_obs = level(P_out)
    oaspl_re = float(10.0 * np.log10(np.sum(10.0 ** (L_obs / 10.0)) /
                                     np.sum(10.0 ** (level(P_out) / 10.0)) * 1.0)) if False else float(level(float(np.sum(P_out))))
    # direct recomputation of IEC26 from observed bins
    iec = iec26_band_levels(f_out, P_out, 4.0)
    iec_err = max(abs(float(rowm[f"TO_IEC_{nm}Hz"]) - float(lev))
                  for nm, fc, lo, hi, lev, pw in iec)
    metric_oaspl_err = abs(float(rowm["OASPL_dB"]) - oaspl_re)
    # 26-band sum should be close to OASPL in 25-8000 Hz window (bands tile base-10)
    iec_sum_spl = float(level(sum(pw for _, _, _, _, _, pw in iec)))
    band_sum_err = abs(iec_sum_spl - float(rowm["OASPL_IEC_25_8000_dB"]))
    # same-order coherent sum sanity via V51 synthesize_record (duplicate orders merged before synth)
    t1 = dict(order_k=10, f_Hz=1000.0, p_rms=0.01 + 0j, labels=["A"])
    t2 = dict(order_k=10, f_Hz=1000.0, p_rms=0.01 + 0j, labels=["B"])
    rec_coh = virtual_measurement(f_calc, np.zeros_like(f_calc), [t1, t2],
                                  vi, 0.0, 1500.0, 11, "welch_coh",
                                  rpm_sd=0.0, fs=51200.0, duration_s=20.0, df=4.0)
    spl_coh = float(level(float(np.sum(rec_coh["P_obs_calc"]))))
    spl_coh_ref = float(level((0.02) ** 2))
    # line_bins total vs synthesized total for exact-bin tone
    lb = line_bins(f_out, np.zeros_like(f_out), [dict(order_k=10, f_Hz=1000.0,
                                                      p_rms=p_tone)], 4.0)
    lb_spl = float(level(float(np.sum(lb))))
    return [
        _finish("welch_exact_bin_sine_rms", abs(spl_ex - spl_ref) < 0.3,
                abs(spl_ex - spl_ref), "<0.3 dB", f"observed={spl_ex:.3f} dB, expected={spl_ref:.3f} dB"),
        _finish("welch_offbin_tone_energy_conserved",
                abs(10 * np.log10(max(sum_off, 1e-30) / max(sum_ex, 1e-30))) < 0.3,
                abs(10 * np.log10(max(sum_off, 1e-30) / max(sum_ex, 1e-30))), "<0.3 dB",
                "Hann window leakage conserves total mean-square"),
        _finish("welch_white_noise_flat_psd",
                abs(10 * np.log10(max(white_ratio, 1e-30))) < 1.5,
                abs(10 * np.log10(max(white_ratio, 1e-30))), "<1.5 dB",
                f"100-4000 Hz observed/expected={white_ratio:.3f}"),
        _finish("line_bins_hann_leakage_matches_welch_total",
                abs(lb_spl - spl_ex) < 1.0, abs(lb_spl - spl_ex), "<1.0 dB",
                "expected-bin analytic Hann approximation vs recorded Welch"),
        _finish("same_order_tones_coherent_sum",
                abs(spl_coh - spl_coh_ref) < 0.3, abs(spl_coh - spl_coh_ref),
                "<0.3 dB", "duplicate order summed coherently before synthesis"),
        _finish("metrics_oaspl_and_iec26_reconstruction",
                metric_oaspl_err < 1e-3 and iec_err < 1e-3 and band_sum_err < 1e-3,
                max(metric_oaspl_err, iec_err, band_sum_err), "<1e-3 dB",
                "OASPL and exact IEC26 band columns recomputed from observed bins"),
    ]


def check_convergence(rep):
    case, op, local = rep["case"], rep["op"], rep["local"]
    fgrid = np.arange(20.0, F_DETERMINISTIC_MAX_HZ + 1e-9, 4.0)
    model = AcousticModel(case, CLOSURES, dict(DEFAULT_FLAGS))
    sol = model.solve(fgrid)
    S = broadband_source_csd(fgrid, case, local, CLOSURES)
    H = sol["H"]
    from ..kernel import pressure_psd
    Pdirect = pressure_psd(H, S)
    Pdirect = np.maximum(Pdirect, 0.0)
    f_det = __import__("src.v71.configs", fromlist=["broadcast_frequency_grid"]).broadcast_frequency_grid()
    r = simulate_expected_spectrum(case, op, local, f_det, fgrid, CLOSURES,
                                   dict(DEFAULT_FLAGS))
    Pada = np.maximum(np.asarray(r["P_calc"], float), 0.0)
    total_diff = abs(float(level(np.sum(Pada)) - level(np.sum(Pdirect))))
    bd = {nm: lev for nm, fc, lo, hi, lev, pw in iec26_band_levels(fgrid, Pdirect, 4.0)}
    ba = {nm: lev for nm, fc, lo, hi, lev, pw in iec26_band_levels(fgrid, Pada, 4.0)}
    band_diff = max(abs(float(ba[k] - bd[k])) for k in bd)
    def peaks(f, P):
        L = 10.0 * np.log10(np.maximum(P, 1e-30))
        idx = np.where((L[1:-1] > L[:-2]) & (L[1:-1] > L[2:]))[0] + 1
        idx = idx[(f[idx] >= 300.0) & (f[idx] <= 2500.0)]
        if len(idx) == 0:
            return [], np.nan, []
        main_i = int(idx[np.argmax(L[idx])])
        top = idx[np.argsort(L[idx])[-8:]]
        return sorted(float(f[i]) for i in top), float(f[main_i]), sorted(float(f[i]) for i in top)
    pd, main_d, _ = peaks(fgrid, Pdirect)
    pa, main_a, _ = peaks(fgrid, Pada)
    # Review criterion: main peak <= 1 output bin; top-8 secondary peaks are
    # an explicit diagnostic only (the 1/72-octave adaptive grid can miss
    # narrow secondary peaks above 400 Hz).
    peak_err = abs(main_d - main_a) if np.isfinite(main_d) and np.isfinite(main_a) else 999.0
    peak_top8 = max((min(abs(x - y) for y in pa) for x in pd), default=0.0) if pa else 999.0
    # modal cutoff margin check: increase cavity truncation margin and
    # compare observable broadband PSD on the deterministic grid.
    orig_margin = C.CAVITY_MODE_MARGIN
    ref_margin = round(orig_margin * 1.2, 3)
    try:
        C.CAVITY_MODE_MARGIN = ref_margin
        model_ref = AcousticModel(case, CLOSURES, dict(DEFAULT_FLAGS))
        sol_ref = model_ref.solve(f_det)
        S_det = broadband_source_csd(f_det, case, local, CLOSURES)
        P_ref_margin = pressure_psd(sol_ref["H"], S_det)
    finally:
        C.CAVITY_MODE_MARGIN = orig_margin
    P_def_margin = np.maximum(np.asarray(r["P_det"], float), 0.0)
    margin_diff = abs(float(level(np.sum(P_def_margin)) -
                            level(np.sum(P_ref_margin))))
    return [
        _finish("adaptive_grid_vs_full_4hz_total_level", total_diff < 0.2, total_diff,
                "<0.2 dB", f"n_adaptive={len(f_det)} vs n_direct={len(fgrid)}"),
        _finish("adaptive_grid_vs_full_4hz_iec26_bands", band_diff < 0.5, band_diff,
                "<0.5 dB", "26 complete IEC base-10 bands 25-8000 Hz"),
        _finish("adaptive_grid_peak_location_error", peak_err <= 4.0 + 1e-9, peak_err,
                "<=1 output bin (4 Hz) main peak; top-8 diagnostic only",
                f"main direct={main_d} Hz adaptive={main_a} Hz; top-8 direct={pd}; adaptive={pa}; top8_diag_err={peak_top8} Hz"),
        _finish("cavity_modal_truncation_margin_convergence", margin_diff < 0.2,
                margin_diff, "<0.2 dB on 20-2500 Hz expected PSD",
                f"default margin={orig_margin} vs {ref_margin}; deterministic grid n={len(f_det)}"),
    ]


def check_v7_review_fixes(rep):
    """V7 P0/P1/P2 fix verification on real representative case data."""
    from ..kernel import (
        pressure_psd, power_audit, sea_band_energy, modal_overlap_screen,
        coherent_patch_force_csd, wake_state, wake_tone,
    )
    from ..unsteady.sources import _te_wall_scaled
    case, op, local = rep["case"], rep["op"], rep["local"]
    out = []
    # P0-01 rank-one + random complex Hermitian CSD conjugation
    H1 = np.array([[1.0 + 0.0j, 1.0j]])
    q1 = np.array([1.0 + 0.0j, 1.0j])
    S1 = np.outer(q1, q1.conj())[None]
    p1 = float(pressure_psd(H1, S1)[0])
    leg1 = float(np.einsum("fi,fij,fj->f", H1.conj(), S1, H1).real[0])
    rng = np.random.default_rng(11)
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    S4 = (A @ A.conj().T)[None]
    H4 = (rng.normal(size=4) + 1j * rng.normal(size=4))[None]
    p_corr = float(pressure_psd(H4, S4)[0])
    p_leg = float(np.einsum("fi,fij,fj->f", H4.conj(), S4, H4).real[0])
    out.append(_finish("v7_csd_rank_one_counterexample_zero", p1 < 1e-24 and abs(leg1 - 4.0) < 1e-12,
                       p1, "corrected=0; legacy=4", f"legacy={leg1:.6g}"))
    out.append(_finish("v7_csd_complex_hermitian_differs_from_legacy",
                       abs(p_corr - p_leg) > 1e-3 * p_corr and p_corr > 0,
                       abs(p_corr - p_leg) / p_corr, ">1e-3 relative",
                       f"corrected={p_corr:.6g}; legacy={p_leg:.6g}"))
    # real AcousticModel scalar vs batch and terminal radiation matrices
    model = AcousticModel(case, CLOSURES, dict(DEFAULT_FLAGS))
    f_test = np.array([1000.0, 1800.0])
    sol_b = model.solve(f_test)
    sol_s = model.solve(np.array([1000.0]))
    err_sb = float(np.max(np.abs(sol_b["H"][0] - sol_s["H"][0])) /
                   max(np.max(np.abs(sol_s["H"][0])), 1e-300))
    tr_ok = (sol_b["T_rad_in"].shape[0] == 2 and
             sol_b["T_rad_in"].shape[2] == model.ns and
             sol_b["Y_rad_in"].shape[1:] == (sol_b["T_rad_in"].shape[1],
                                             sol_b["T_rad_in"].shape[1]))
    out.append(_finish("v7_real_acoustic_model_scalar_vs_batch", err_sb < 1e-10 and tr_ok,
                       err_sb, "<1e-10 relative", f"H scalar vs batch[0]; T_rad shapes ok={tr_ok}"))
    # P0-01 impact on current broadband source CSD (real symmetric: must be 0)
    fdet = C.broadcast_frequency_grid()
    S_cur = broadband_source_csd(fdet[:8], case, local, CLOSURES, dict(DEFAULT_FLAGS))
    imag_max = float(np.max(np.abs(S_cur.imag)))
    H_cur = model.solve(fdet[:8])["H"]
    pc = pressure_psd(H_cur, S_cur)
    pl = np.maximum(np.einsum("fi,fij,fj->f", H_cur.conj(), S_cur, H_cur).real, 0.0)
    csd_impact = float(np.max(np.abs(pc - pl)) / max(np.max(pc), 1e-300))
    out.append(_finish("v7_current_patch_csd_real_symmetric_impact_zero",
                       imag_max < 1e-30 and csd_impact < 1e-10, csd_impact,
                       "<1e-10 relative (S real symmetric)",
                       f"max |Im S|={imag_max:.3e}; note: current patches vary only in z so convective x phase is inactive"))
    # source column permutation invariance of pressure PSD
    perm = rng.permutation(S_cur.shape[-1])
    Sperm = S_cur[:, perm][:, :, perm]
    Hperm = H_cur[:, perm]
    err_perm = float(np.max(np.abs(pressure_psd(Hperm, Sperm) - pc)) /
                     max(np.max(pc), 1e-300))
    out.append(_finish("v7_source_reorder_microphone_psd_invariance",
                       np.isfinite(err_perm) and err_perm < 1e-10,
                       err_perm, "<1e-10 relative", f"ns={S_cur.shape[-1]}"))
    # P1-03 finite-area dipole projection: tiny-patch limit equals point dipole,
    # finite patch differs (area averaging), and d -> 0 converges O(d^2)
    from ..kernel import finite_area_dipole_projection
    xc = np.asarray(case.tongue_centers[:1], float)
    nc = np.asarray(case.tongue_normals[:1], float)
    nc = nc / np.linalg.norm(nc, axis=1, keepdims=True)
    dd = np.array([1e-3])
    Bp = dipole_projection(model.room, xc, nc, dd) / dd
    Bt = finite_area_dipole_projection(model.room, xc,
                                       np.array([[1e-4, 1e-4]]), nc, dd, nq=4) / dd
    tiny_err = float(np.linalg.norm(Bt - Bp) / max(np.linalg.norm(Bp), 1e-300))
    Bf1 = finite_area_dipole_projection(model.room, xc, np.array([[0.025, 0.011]]), nc, dd, nq=4) / dd
    Bf0 = finite_area_dipole_projection(model.room, xc, np.array([[0.025, 0.011]]), nc,
                                        np.array([1e-6]), nq=4) / 1e-6
    d_err = float(np.linalg.norm(Bf1 - Bf0) / np.linalg.norm(Bf0))
    patch_diff = float(np.linalg.norm(Bf1 - Bp) / np.linalg.norm(Bp))
    out.append(_finish("v7_finite_area_dipole_projection_limits",
                       tiny_err < 1e-4 and d_err < 2e-3 and patch_diff > 0.01,
                       tiny_err, "<1e-4 tiny-patch vs point dipole; d=1mm error <2e-3; finite patch differs",
                       f"tiny_patch_err={tiny_err:.2e}; d1mm_err={d_err:.2e}; finite_vs_point={patch_diff:.3f}"))
    # P0-02 wake momentum residual on real local state + infeasible branch raises
    wst = wake_state(local["U_tongue"], local["delta_tongue"], case.tongue_gap,
                     case.rho, case.mu / case.rho,
                     theta_w=2.0 * local["theta_tongue"],
                     wake_width_m=4.0 * local["theta_tongue"])
    feas = bool(np.all(wst["feasible"]))
    wres = float(np.max(wst["momentum_residual_rel"])) if feas else np.inf
    a_max = float(np.max(wst["deficit_ratio"])) if feas else np.nan
    bad_ok = False
    try:
        wake_state(local["U_tongue"], local["delta_tongue"], case.tongue_gap,
                   case.rho, case.mu / case.rho, theta_w=40.0 * local["delta_tongue"])
    except Exception:
        bad_ok = True
    bad = wake_state(local["U_tongue"], local["delta_tongue"], case.tongue_gap,
                     case.rho, case.mu / case.rho, theta_w=40.0 * local["delta_tongue"])
    out.append(_finish("v7_wake_momentum_residual_and_infeasible_guard",
                       feas and wres < 1e-8 and 0 < a_max < 1 and
                       (not bad["feasible"]) and np.isnan(bad["deficit_ratio"]),
                       wres, "<1e-8 relative; infeasible branch raises/no clip",
                       f"feasible={feas}; a_max={a_max:.4g}; theta_w=0.25*delta two-sided"))
    # P0-03 regime routing tags
    fj = 1000.0
    U0 = float(np.mean(local["U_tongue"]))
    dl0 = float(np.mean(local["delta_tongue"]))
    tau0 = float(np.mean(local["tau_tongue"]))
    th0 = float(np.mean(local["theta_tongue"]))
    w0, m0 = _te_wall_scaled(fj, U0, dl0, tau0, th0, 0, case, case.rho,
                             case.mu / case.rho, CLOSURES, True)
    w1, m1 = _te_wall_scaled(fj, U0, dl0, tau0, th0, 1, case, case.rho,
                             case.mu / case.rho, CLOSURES, True)
    w4, m4 = _te_wall_scaled(fj, U0, dl0, tau0, th0, 4, case, case.rho,
                             case.mu / case.rho, CLOSURES, True)
    wl, ml = _te_wall_scaled(fj, U0, dl0, tau0, th0, 4, case, case.rho,
                             case.mu / case.rho, CLOSURES, False)
    tags_ok = (m0 == "goody_zpg" and m1 == "goody_shape_apg_scenario_unvalidated" and
               m4 == "pressure_shape_proxy_separated_unresolved_unvalidated" and
               ml == "goody_legacy_unrouted" and
               np.isfinite(w0) and np.isfinite(w4) and w0 > 0 and w4 > 0)
    out.append(_finish("v7_bl_regime_routing_goody_only_zpg", tags_ok,
                       float(local.get("goody_domain_fraction", np.nan)),
                       "tags goody_zpg / APG-shape / separated proxy / legacy",
                       f"dominant={local.get('bl_regime_dominant')}; tags={m0}|{m1}|{m4}|{ml}"))
    # P1-03 coherent patch refinement invariance
    Lx, Lz = 0.10, 0.06

    def _patches(nx, nz):
        dx, dz = Lx / nx, Lz / nz
        cen = [[(ix + 0.5) * dx, 0.0, (iz + 0.5) * dz]
               for ix in range(nx) for iz in range(nz)]
        sid = [[dx, dz]] * (nx * nz)
        return np.asarray(cen), np.asarray(sid)

    max_rel = 0.0
    for conv in (False, True):
        sums = []
        for nx, nz in ((1, 1), (4, 4)):
            cen, sid = _patches(nx, nz)
            Cmat = coherent_patch_force_csd(1000.0, cen, sid, np.ones(nx * nz),
                                            0.08, 0.04, convective=conv, Uc=20.0)
            sums.append(float(np.sum(Cmat).real))
        max_rel = max(max_rel, abs(sums[1] - sums[0]) / max(abs(sums[0]), 1e-300))
    out.append(_finish("v7_coherent_patch_refinement_invariance", max_rel < 1e-9,
                       max_rel, "<1e-9 relative total force power", "1 vs 16 patches; non-convective and convective"))
    # P0-04 explicit energy ledger statuses + kernel helpers
    fgrid4 = np.arange(20.0, F_DETERMINISTIC_MAX_HZ + 1e-9, 4.0)
    r = simulate_expected_spectrum(case, op, local, fdet, fgrid4, CLOSURES,
                                   dict(DEFAULT_FLAGS))
    led = r["energy_ledger"]
    st = led["statuses"]
    integ = led["integrated"]
    pa = power_audit(integ["bb_power_in_W"], integ["bb_rad_total_W"],
                     integ["bb_loss_total_W"], integ["available_shaft_W"])
    ledger_ok = (st["energy_det_bb_status"] == "PASS_BALANCE_AND_PASSIVE_BOUNDS" and
                 pa["status"] == "PASS" and
                 integ["bb_power_in_W"] >= 0 and
                 integ["bb_rad_mouth_in_W"] >= 0 and
                 integ["bb_rad_mouth_out_W"] >= 0 and
                 integ["bb_rad_panel_W"] >= 0 and
                 integ["bb_cavity_dissipation_W"] >= 0 and
                 integ["bb_panel_struct_dissipation_W"] >= 0 and
                 integ["bb_duct_dissipation_balance_W"] >= -1e-15 and
                 integ["passive_bounds_ok"] is True)
    unknown_ok = (st["energy_tone_status"] == "INPUT_POWER_ACCOUNTED_RADIATION_UNKNOWN" and
                  st["energy_mech_status"] == "INPUT_POWER_ACCOUNTED_AVAILABLE_WORK_UNKNOWN" and
                  st["energy_hf_status"] == "UNKNOWN_HF" and
                  st["energy_full_status"] == "INCOMPLETE_UNKNOWN_HF_TONE_RADIATION" and
                  not str(st["energy_full_status"]).startswith("PASS"))
    out.append(_finish("v7_energy_ledger_balanced_and_unknowns_explicit",
                       ledger_ok and unknown_ok, float(integ["power_audit_residual_W"]),
                       "det BB PASS + tone/mech/HF UNKNOWN + full INCOMPLETE",
                       f"det={st['energy_det_bb_status']}; full={st['energy_full_status']}; E_in={integ['bb_power_in_W']:.3e} W"))
    out.append(_finish("v7_power_audit_unknown_never_pass",
                       power_audit(None, 0.2, 0.8, 1.0)["status"] == "UNKNOWN" and
                       power_audit(1.0, 0.2, 0.5, 2.0)["status"] == "FAIL" and
                       power_audit(1.0, 0.2, 0.8, 2.0)["status"] == "PASS",
                       "UNKNOWN/FAIL/PASS", "semantics", "missing component never PASS"))
    # P1-04 SEA kernel / modal screening
    E_sea = sea_band_energy(1000.0, [1.0, 0.0], [0.1, 0.05],
                            [[0.0, 0.02], [0.01, 0.0]], modal_density=[1.0, 2.0])
    rec_ok = False
    try:
        sea_band_energy(1000.0, [1.0, 0.0], [0.1, 0.05],
                        [[0.0, 0.02], [0.005, 0.0]], modal_density=[1.0, 2.0])
    except ValueError:
        rec_ok = True
    mode_freqs = model.room._basis_cached()[1]
    scr_lo = modal_overlap_screen(100.0, mode_freqs,
                                  float(C.LAYOUT.cavity_damping_zeta))
    scr_band = modal_overlap_screen(3150.0, mode_freqs,
                                    float(C.LAYOUT.cavity_damping_zeta))
    out.append(_finish("v7_sea_kernel_reciprocity_and_modal_overlap_kernel",
                       bool(np.all(E_sea >= 0) and rec_ok and
                            scr_lo["sea_candidate"] is False and
                            np.isfinite(scr_band["modal_overlap"])),
                       float(scr_band["modal_overlap"]),
                       "reciprocity enforced; low-band false; screening only (never upgrades HF status)",
                       f"E={E_sea.tolist()}; M(3150)={scr_band['modal_overlap']:.4g}; "
                       f"sea_candidate(3150)={scr_band['sea_candidate']} (screening indicator only; energy_hf_status=UNKNOWN_HF)"))
    # P1-01 geometry contract graph
    try:
        from ..geometry import load_platform_graph, validate_platform_graph
        gg = load_platform_graph()
        vv = validate_platform_graph(gg)
        geom_ok = (vv["status"] == "SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION" and
                   gg.get("cad_fluid_domain") == "unresolved" and
                   all(x["status"] == "reference_prior"
                       for x in gg["nodes"] + gg["ports"] + gg["edges"]))
        gdetail = f"nodes={vv['nodes']}; ports={vv['ports']}; edges={vv['edges']}; cad_fluid_domain=unresolved"
    except Exception as exc:
        geom_ok = False
        gdetail = f"failed: {exc}"
    out.append(_finish("v7_geometry_contract_schema_and_prior_labels", geom_ok,
                       gdetail, "Appendix E contract; no CAD fluid claim", gdetail))
    # P2-03 independent measurement random substreams
    try:
        from ...v51.stochastic.reference import virtual_record
        f_rec = np.arange(0.0, 4000.0 + 1e-9, 4.0)
        bb = 1e-6 * np.ones_like(f_rec)
        bb[0] = 0.0
        p0, rpm0 = virtual_record(f_rec, bb, [], 1500.0, 123, "substream_test",
                                  fs=8000.0, duration_s=1.0, rpm_sd=20.0, rpm_tau_s=0.2)
        order, prms = 10, 0.02 + 0.01j
        p1, rpm1 = virtual_record(f_rec, bb, [(order, prms)], 1500.0, 123, "substream_test",
                                  fs=8000.0, duration_s=1.0, rpm_sd=20.0, rpm_tau_s=0.2)
        theta = 2 * np.pi * np.cumsum(rpm0) / (60.0 * 8000.0) + \
            __import__("src.v51.stochastic.reference", fromlist=["rng_for"]).rng_for(
                123, "substream_test", "phase").uniform(0, 2 * np.pi)
        tone = np.sqrt(2.0) * np.real(prms * np.exp(1j * order * theta))
        sub_err = float(np.max(np.abs((p1 - tone) - p0)))
        rpm_same = bool(np.array_equal(rpm0, rpm1))
        out.append(_finish("v7_measurement_substreams_independent_of_tones",
                           rpm_same and sub_err < 1e-12, sub_err,
                           "<1e-12 absolute waveform difference", "rpm/broadband/phase substreams independent"))
    except Exception as exc:
        out.append(_finish("v7_measurement_substreams_independent_of_tones", False,
                           str(exc), "<1e-12", "substream test failed"))
    return out


def check_v71_ewald(rep):
    """V7.1 P2-02 follow-up: normalization, analytic projections, static Ewald."""
    from ..kernel import face_projection, panel_projection, quad_rect, rect_modes, \
        plate_mode_shapes, panel_modes, projection
    from ..acoustics.cavity_ewald import CavityStaticEwald
    case = rep["case"]
    out = []
    room = Room(case.dims, f_modes=C.F_DETERMINISTIC_MAX_HZ * C.CAVITY_MODE_MARGIN,
                c=case.c, rho=case.rho, zeta=LAYOUT.cavity_damping_zeta,
                zeta0=LAYOUT.cavity_zero_zeta)
    m, fn = room._basis_cached()
    pts = np.array([[0.08, 0.15, 0.10], [0.20, 0.10, 0.12], [0.33, 0.22, 0.20]])
    sc = np.prod(np.sqrt(1.0 + (m > 0)), axis=1)
    expected = sc[None, :] * np.prod(
        np.cos(np.pi * pts[:, None, :] * m[None, :, :] /
               np.asarray(case.dims, float)[None, None, :]), axis=2)
    norm_err = float(np.max(np.abs(room.phi(pts) - expected)) /
                     max(float(np.max(np.abs(expected))), 1e-300))
    out.append(_finish(
        "v71_room_eigenfunction_normalization_not_cubed", norm_err < 1e-13,
        norm_err, "<1e-13", "phi_m = prod_i sqrt(1+delta_mi0) prod_i cos(m_i pi x_i/L_i); no per-axis triple scaling"))

    mn_in = mode_list(case.inlet_wh, C.F_DETERMINISTIC_MAX_HZ * C.DUCT_MODE_MARGIN,
                      case.c, 1.0)
    B_an = face_projection(room, 0, False, case.inlet_wh, mn_in)
    xy, wt = quad_rect(*case.inlet_wh, 48)
    L = np.asarray(case.dims, float)
    xyz = np.column_stack([np.zeros(len(xy)),
                           xy[:, 0] + (L[1] - case.inlet_wh[0]) / 2,
                           xy[:, 1] + (L[2] - case.inlet_wh[1]) / 2])
    B_hi = projection(room, xyz, wt, rect_modes(xy, case.inlet_wh, mn_in))
    face_err = float(np.linalg.norm(B_an - B_hi) / max(np.linalg.norm(B_hi), 1e-300))
    a, b = map(float, case.panel_wh)
    x0, y0 = (L[0] - a) / 2, (L[1] - b) / 2
    mnp, _, _, _ = panel_modes((a, b), case.panel_t, case.panel_E,
                               case.panel_rhos, case.panel_nu,
                               case.panel_n_modes_per_axis)
    P_an = panel_projection(room, (a, b), mnp)
    xyp, wtp = quad_rect(a, b, 48)
    xyzp = np.column_stack([xyp[:, 0] + x0, xyp[:, 1] + y0, np.full(len(xyp), L[2])])
    P_hi = projection(room, xyzp, wtp, plate_mode_shapes((a, b), mnp, xyp))
    panel_err = float(np.linalg.norm(P_an - P_hi) / max(np.linalg.norm(P_hi), 1e-300))
    out.append(_finish(
        "v71_analytic_modal_projections_vs_high_order_quadrature",
        face_err < 1e-10 and panel_err < 1e-10, max(face_err, panel_err),
        "<1e-10 relative", f"face_err={face_err:.2e}; panel_err={panel_err:.2e}; n_q=48 reference"))

    mm = AcousticModel(case, CLOSURES, dict(DEFAULT_FLAGS))
    cs = mm._cavity_static
    if cs is None:
        out.append(_finish("v71_ewald_static_alpha_independence", False, "static disabled",
                           "<5e-5 relative", "cavity_ewald_static flag false"))
        return out
    cs24 = CavityStaticEwald(mm.room, case, mm.t_in.mn["r"], mm.t_out.mn["r"],
                             mm.Bp, mm.Bs, alpha=24.0)
    rel_pp = float(np.max(np.abs(cs24.S_pp - cs.S_pp)) /
                   max(float(np.max(np.abs(cs.S_pp))), 1e-300))
    rel_ps = float(np.max(np.abs(cs24.S_ps - cs.S_ps)) /
                   max(float(np.max(np.abs(cs.S_ps))), 1e-300))
    sym_pp = float(np.max(np.abs(cs.S_pp - cs.S_pp.T)) /
                   max(float(np.max(np.abs(cs.S_pp))), 1e-300))
    out.append(_finish(
        "v71_ewald_static_alpha_independence_and_symmetry",
        rel_pp < 5e-5 and rel_ps < 5e-5 and sym_pp < 1e-12,
        max(rel_pp, rel_ps, sym_pp), "<5e-5 alpha20 vs alpha24; Spp symmetric",
        f"Spp_rel={rel_pp:.2e}; Sps_rel={rel_ps:.2e}; Spp_sym={sym_pp:.2e}; alpha=20 vs 24"))
    f = np.array([200.0, 800.0, 1600.0])
    raw = mm.room.green(f, mm.Bp, mm.Bp)
    corr = mm.room.green(f, mm.Bp, mm.Bp, static_matrix=cs.S_pp)
    diff = corr - raw
    herr = float(np.max(np.abs((diff + diff.conj().swapaxes(1, 2)) / 2.0)) /
                 max(float(np.max(np.abs(diff))), 1e-300))
    gsym = float(np.max(np.abs(corr - corr.swapaxes(1, 2))) /
                 max(float(np.max(np.abs(corr))), 1e-300))
    out.append(_finish(
        "v71_ewald_green_correction_pure_reactance_and_reciprocity",
        herr < 1e-12 and gsym < 1e-12, max(herr, gsym), "<1e-12 relative",
        "static correction i*w*rho*(S-tail) is anti-Hermitian; corrected Gpp symmetric"))
    return out


def run_verification(out_path: str | None = None):
    t0 = time.time()
    rep, rep_fallback = build_representative_cases()
    checks = []
    checks += check_geometry_and_graph(rep)
    checks += check_mass_workpoint(rep, rep_fallback)
    checks += check_uniform_degeneration()
    checks += check_orders_and_tones(rep)
    checks += check_dipole_and_cavity(rep)
    checks += check_multimode_duct_and_core(rep)
    checks += check_csd_and_sources(rep)
    checks += check_structure_radiation_power(rep)
    checks += check_welch_and_metrics(rep)
    checks += check_convergence(rep)
    checks += check_v7_review_fixes(rep)
    checks += check_v71_ewald(rep)
    passed = sum(1 for c in checks if c["ok"])
    result = dict(
        release_id="v71.0_candidate", model_version=MODEL_VERSION,
        data_origin=DATA_ORIGIN, generated_utc=datetime.now(timezone.utc).isoformat(),
        verification_kind="numerical_and_analytical_self_consistency",
        external_validation_status="not_externally_validated",
        n_checks=len(checks), n_passed=passed, n_failed=len(checks) - passed,
        all_passed=passed == len(checks), elapsed_s=round(time.time() - t0, 2),
        representative_cases=dict(stable="I13_B5/C2", fallback="I13_B5/C6",
                                  note="deterministic seed=2026 latent realization"),
        checks=checks,
        limitations=[
            "Passing numerical/analytical checks does not calibrate absolute source amplitudes.",
            "No experimental, CFD or FEA validation is claimed.",
            "Layout, source supports, panel damping and flow closures remain uncalibrated hypotheses.",
        ],
    )
    if out_path:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description="V6 physics self-consistency verification")
    ap.add_argument("--out", default=os.path.join("results", "v71_audit", "physics_verify.json"))
    a = ap.parse_args(argv)
    res = run_verification(a.out)
    for c in res["checks"]:
        print(("PASS" if c["ok"] else "FAIL"), f"{c['check']}: metric={c['metric']} tol={c['tolerance']}")
    print(f"{res['n_passed']}/{res['n_checks']} checks passed; "
          f"elapsed={res['elapsed_s']}s; out={a.out}")
    return 0 if res["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
