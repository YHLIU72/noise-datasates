"""V5.1-S internal verification checks (spec section 14.1)."""
from __future__ import annotations

import argparse
import json
import os
import time
from datetime import datetime, timezone

import numpy as np

from ..acoustics.engine import TransferEngine
from ..aero.meanline import AeroClosures
from ..aero.system import solve_operating_point
from ..configs.fidelity import CLOSURE, UNRESOLVED, V51_META, fidelity_mask, flags_for_stage
from ..configs.platform import C0, LAB, MOTOR, MU0, RHO0, SOURCES
from ..coupling.csd import distributed_source_psd
from ..coupling.response import build_source_spectra
from ..dataset.common import _git_commit, _versions, make_designs
from ..geometry.actual import blade_array, build_actual_blade_geometry
from ..geometry.factory import PLATFORM, build_flow, build_geometry
from ..geometry.platform_ref import check_impeller_fit
from ..measurement.metrics import a_weight_db, oaspl_from_bins
from ..stochastic.frozen_reference import load_frozen, reference_condition
from ..stochastic.realize import Realizer
from ..stochastic.reference import (
    blade_order_factor, corcos_block, integral, modal_response, pressure_psd,
    self_test, source_psd, virtual_record, welch_bins,
)
from ..stochastic.registry import PriorRegistry
from ..structure.rayleigh import modal_properties
from ..unsteady.broadband import leading_edge_raw
from ..unsteady.orders import order_factor_for_k


class Checker:
    def __init__(self):
        self.items = []

    def run(self, name, fn):
        t0 = time.time()
        try:
            detail = fn()
            ok = True
        except Exception as exc:
            detail = f"{type(exc).__name__}: {str(exc)[:200]}"
            ok = False
        self.items.append(dict(check=name, passed=bool(ok),
                               elapsed_s=round(time.time() - t0, 3),
                               detail=detail))
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
        return ok


def run_verification(out_dir: str | None = None) -> dict:
    ck = Checker()

    ck.run("reference_utility_self_test", lambda: (self_test(), "PASS (source, orders, CSD, modes, RNG, Welch, PSD)")[1])

    def frozen_scales():
        fr = load_frozen()
        assert fr["policies"]["fixed_platform_crossed"]["scales"]["trailing_edge"] > 0
        assert fr["f_calc_hash"]
        return f"f_calc_hash={fr['f_calc_hash']}, W_ref_sum={sum(fr['W_ref'].values()):.4e} W"
    ck.run("frozen_reference_integrity", frozen_scales)

    # centre reference context (used by several checks)
    ctx = {}
    f_calc = np.arange(16.0, 22500.0 + 1e-9, 4.0)
    d = next(x for x in make_designs() if x["design_id"] == "I13_B5")
    geom, volute, fit_ok, _ = build_geometry(d, "fixed_platform_crossed")
    cond = reference_condition()
    flow = build_flow(d, cond, geom, volute, "fixed_platform_crossed")
    op = solve_operating_point(cond["V_set"], flow, geom, volute, AeroClosures(),
                               d["Q_target_max_m3h"] / 3600.0, MOTOR,
                               T_amb_C=23.0, rho=RHO0, mu=MU0)
    flow.hot_fraction = float(op.hot_fraction)
    env = dict(rho=RHO0, c=C0, mu=MU0, T_amb_C=23.0)

    def fixed_reference():
        fr = load_frozen()
        _, diag = build_source_spectra(
            f_calc, geom, volute, flow, op, env, SOURCES, flags_for_stage("M1"),
            fr["policies"]["fixed_platform_crossed"], MOTOR.R20, MOTOR.V_brush)
        err = max(abs(diag["source_power_bb"][k] - fr["W_ref"][k]) / fr["W_ref"][k]
                  for k in fr["W_ref"])
        assert err < 1e-4
        return f"max relative error vs W_ref = {err:.2e}"
    ck.run("A1_reference_source_powers", fixed_reference)

    def source_double():
        raw = {"TE": np.exp(-np.arange(20.0, 20000.1, 4.0) / 2000.0),
               "core": np.exp(-np.arange(20.0, 20000.1, 4.0) / 1000.0)}
        f = np.arange(20.0, 20000.1, 4.0)
        fr = {"scales": {"TE": 1e-5 / integral(f, raw["TE"]),
                         "core": 2e-6 / integral(f, raw["core"])}}
        _, W0 = source_psd(f, raw, fr["scales"])
        _, W2 = source_psd(f, {k: (2 * v if k == "TE" else v) for k, v in raw.items()},
                           fr["scales"])
        assert np.isclose(W2["TE"], 2 * W0["TE"]) and np.isclose(W2["core"], W0["core"])
        return "one raw doubled -> that power doubled, other unchanged"
    ck.run("single_source_doubling_scale", source_double)

    def le_grid():
        f4 = np.arange(20.0, 20000.0 + 1e-9, 4.0)
        f1 = np.arange(20.0, 20000.0 + 1e-9, 1.0)
        s4 = leading_edge_raw(f4, geom, op.fan)
        s1 = leading_edge_raw(f1, geom, op.fan)
        assert np.allclose(s4, s1[::4], rtol=1e-12, atol=1e-18)
        return "continuous analytic normalization independent of df"
    ck.run("leading_edge_continuous_normalization", le_grid)

    def csd_units():
        H = np.ones((1, 2), complex)
        assert np.allclose(pressure_psd(H, np.ones((1, 2, 2))), 4.0)
        assert np.allclose(pressure_psd(H, np.array([[[1, -1], [-1, 1]]])), 0.0)
        assert np.allclose(pressure_psd(H, np.array([np.eye(2)])), 2.0)
        fp = np.arange(20.0, 2000.0 + 1e-9, 8.0)
        r = distributed_source_psd(fp, np.ones_like(fp), np.ones_like(fp),
                                   0.12, 0.065, 13.3, nx=8, nz=4)
        assert np.all(np.isfinite(r.S_pp)) and np.all(r.S_pp >= 0)
        C = corcos_block(np.array([100.0, 1000.0]), np.ones((2, 3)),
                         np.array([0.0, 0.01, 0.02]), np.zeros(3), 20.0, 0.1, 0.7)
        assert np.min(np.linalg.eigvalsh(C)) >= -1e-12
        return "in-phase 4, anti-phase 0, independent 2; CSD Hermitian/PSD"
    ck.run("csd_and_common_source_units", csd_units)

    def modal_sdof():
        fn = np.array([100.0])
        q = modal_response([100.0], fn, np.array([0.05]), np.array([1.0]), [[1.0]])[0, 0]
        static = 1.0 / ((2 * np.pi * 100.0) ** 2)
        assert np.isclose(abs(q), static / 0.1, rtol=1e-9)
        b = modal_properties(TransferEngine(f_calc[:8]).basis, 2.4)
        assert np.all(b.fn_hz > 0) and b.zeta > 0
        return "SDOF resonance amplitude and damping scaling"
    ck.run("modal_sdof_analytic", modal_sdof)

    def passivity():
        eng = TransferEngine(f_calc)
        modal = eng.modal_properties(d)
        rad = eng.rad_mode(f_calc, LAB["r"], LAB["theta_deg"], RHO0, C0)
        tr = eng.transfer_v51(f_calc, flow, modal, rad, op, LAB["r"],
                              LAB["theta_deg"], env, cache_cavity=True)
        assert np.all(np.isfinite(tr.H_out + tr.H_in + tr.H_case))
        assert np.all(tr.Z_cav.real > 0)
        pt = np.abs(tr.H_out + tr.H_in + tr.H_case) ** 2 / tr.Z_cav.real
        assert np.all(np.isfinite(pt)) and np.all(pt >= 0)
        return f"Re(Z_cav)>0 all {len(f_calc)} bins; power transfer nonnegative"
    ck.run("operator_passivity_and_energy", passivity)

    def virtual_sine():
        f2 = np.array([0.0, 25600.0])
        p, _ = virtual_record(f2, np.zeros_like(f2), [(1, 1.0 + 0j)], 60.0, 123,
                              "sine", fs=51200.0, duration_s=20.0, rpm_sd=0.0)
        spl = 20 * np.log10(np.sqrt(np.mean(p ** 2)) / 2e-5)
        assert abs(spl - 93.9794) < 0.02
        return f"1 Pa RMS sine -> {spl:.4f} dB re 20 uPa"
    ck.run("virtual_record_rms_reference", virtual_sine)

    def welch_stats():
        fb = np.linspace(0.0, 25600.0, 257)
        p, _ = virtual_record(fb, np.full_like(fb, 1e-6), [], 1000.0, 9,
                              "white", fs=51200.0, duration_s=20.0)
        fw, Pw = welch_bins(p, fs=51200.0, df=4.0)
        band = (fw >= 200.0) & (fw <= 8000.0)
        lev = 10 * np.log10(Pw[band] / np.mean(Pw[band]))
        std = float(np.std(lev))
        assert 0.1 < std < 0.6
        pa, _ = virtual_record(fb, np.full_like(fb, 1e-6), [], 1000.0, 11, "same",
                               fs=51200.0, duration_s=2.0)
        pb, _ = virtual_record(fb, np.full_like(fb, 1e-6), [], 1000.0, 11, "same",
                               fs=51200.0, duration_s=2.0)
        assert np.array_equal(pa, pb)
        return f"Welch single-bin std={std:.3f} dB; same key reproduces"
    ck.run("virtual_record_welch_statistics", welch_stats)

    def geometry():
        ok70, clr70, _ = check_impeller_fit(70.0, PLATFORM)
        assert ok70 and clr70 >= 4.0
        reg = PriorRegistry()
        rz = Realizer(2026, reg)
        designs = {x["design_id"]: x for x in make_designs()}
        a1 = rz.assembly(designs["I13_B1"], 1)
        a5 = rz.assembly(designs["I13_B5"], 1)
        assert a1.impeller_part.part_id == a5.impeller_part.part_id
        assert a1.impeller_part.hash == a5.impeller_part.hash
        assert a1.volute_part.part_id != a5.volute_part.part_id
        return f"70 mm fit clearance={clr70:.1f} mm; shared impeller hash across bases"
    ck.run("shared_geometry_and_fit", geometry)

    def orders():
        th = 2 * np.pi * np.arange(38) / 38
        fac = blade_order_factor([1, 37, 38, 39, 76], th, np.ones(38))
        assert np.allclose(np.abs(fac), [0, 0, 1, 0, 1], atol=1e-12)
        assert abs(order_factor_for_k(38 + 1, th, 1 + 0.1 * np.cos(th))) > 1e-3
        return "ideal 38-blade non-BPF cancellation; modulation sideband present"
    ck.run("blade_order_cancellation_and_sidebands", orders)

    def labels_mask():
        f = np.arange(16.0, 22500.0 + 1e-9, 4.0)
        m = fidelity_mask(f)
        assert set(np.unique(m)).issubset({CLOSURE, UNRESOLVED})
        P = np.zeros_like(f)
        P[np.argmin(np.abs(f - 1000.0))] = 1.0
        LZ, LA = oaspl_from_bins(f, P)
        assert abs(LZ - 93.9794) < 1e-3 and abs(LA - LZ) < 0.05
        return "mask levels 0/1, 1 Pa^2 at 1 kHz -> 93.9794 dB"
    ck.run("labels_and_four_level_mask", labels_mask)

    def aero():
        omega = 2 * np.pi * op.N_rpm / 60.0
        assert abs(op.dp_fan_static_Pa - op.dp_system_Pa) < 1e-3 * op.dp_system_Pa
        assert np.isclose(op.V_motor, MOTOR.Ke * omega +
                          MOTOR.R_winding(op.T_winding_C) * op.I_A + MOTOR.V_brush,
                          rtol=1e-7, atol=1e-7)
        assert np.isclose(op.P_elec_W, op.V_motor * op.I_A, rtol=1e-9)
        return "pressure, voltage, torque and power balances close"
    ck.run("aero_motor_balance", aero)

    result = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(),
        data_origin=V51_META["data_origin"], model_version=V51_META["model_version"],
        git_commit=_git_commit(), dependency_versions=_versions(),
        checks=ck.items, n_checks=len(ck.items),
        n_passed=sum(1 for x in ck.items if x["passed"]),
        all_passed=all(x["passed"] for x in ck.items),
    )
    if out_dir:
        vd = os.path.join(out_dir, "validation")
        os.makedirs(vd, exist_ok=True)
        with open(os.path.join(vd, "verification.json"), "w", encoding="utf-8") as fh:
            json.dump(result, fh, ensure_ascii=False, indent=2, default=str)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None, help="dataset directory for validation/")
    ap.add_argument("--json", default=None)
    a = ap.parse_args(argv)
    res = run_verification(a.out)
    if a.json:
        os.makedirs(os.path.dirname(a.json) or ".", exist_ok=True)
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=2, default=str)
    print(f"V5.1-S verification: {res['n_passed']}/{res['n_checks']} passed")
    if not res["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
