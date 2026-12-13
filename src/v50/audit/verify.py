#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Code and numerical verification for the V5-L chain.

These checks test the equations/implementations, not physical validation
against a real HVAC unit.  The output is validation/verification.json.
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np

from ..aero.meanline import AeroClosures, fan_state
from ..aero.system import NoOperatingPoint, solve_operating_point, solve_q, system_pressure
from ..acoustics.duct import (
    radiation_impedance, tmm_duct,
)
from ..configs.platform import (
    CONDITIONS, FIXED, IMP, LAB, MOTOR, P_REF, SOURCES,
)
from ..coupling.sources import broadband_psd, tone_rms_pressure
from ..geometry.assembly import build_flow_path
from ..geometry.core import build_core, core_pressure_drop, fit_core_resistance
from ..geometry.impeller import build_blade_geometry
from ..geometry.volute import build_volute_geometry
from ..measurement.metrics import (
    a_weight_db, bpf_metrics, third_octave_from_bins, welch_metrics,
)
from ..structure.plate import build_plate


class Checker:
    def __init__(self):
        self.checks = []

    def check(self, name, fn):
        try:
            detail = fn()
            self.checks.append(dict(name=name, passed=True, detail=detail))
        except Exception as exc:
            self.checks.append(dict(name=name, passed=False,
                                    detail=f"{type(exc).__name__}: {exc}"))
        return self.checks[-1]


def _core_fit():
    u = np.array([0.5, 1.0, 2.0, 3.0, 4.0])
    L, mu, rho = 0.05, 1.8e-5, 1.2
    invK0, CF0 = 2e7, 300.0
    dp = L * (mu * invK0 * u + 0.5 * rho * CF0 * u * u)
    invK, CF, fit = fit_core_resistance(u, dp, L, mu, rho)
    assert np.allclose([invK, CF], [invK0, CF0], rtol=1e-7)
    return dict(invK=float(invK), CF=float(CF), max_residual=float(np.max(np.abs(fit - dp))))


def _duct_det():
    T = tmm_duct([100, 500, 1000, 5000], 0.28, 0.017)
    det = np.linalg.det(T)
    assert np.allclose(det, 1.0)
    return dict(max_det_error=float(np.max(np.abs(det - 1.0))))


def _coherent_sources():
    H = np.array([[1.0, 1.0], [1.0, 1.0]])
    s = np.array([[1.0, 1.0], [1.0, -1.0]])
    assert np.allclose(np.abs(tone_rms_pressure(H, s)) ** 2, [4.0, 0.0])
    S = np.array([[[1.0, 1.0], [1.0, 1.0]], [[1.0, -1.0], [-1.0, 1.0]]])
    assert np.allclose(broadband_psd(H, S), [4.0, 0.0])
    return dict(tone=[4.0, 0.0], broadband=[4.0, 0.0])


def _welch_energy():
    fs = 51200
    t = np.arange(fs) / fs
    p = np.sqrt(2.0) * np.sin(2.0 * np.pi * 1000.0 * t)
    f, power, level, LZ, LA = welch_metrics(p, fs, 4.0)
    assert len(f) == 4996
    assert abs(LZ - 20.0 * np.log10(1.0 / P_REF)) < 1e-6
    fc, octaves, bp, nominal = third_octave_from_bins(f, power)
    assert len(fc) == 31
    assert abs(np.sum(bp) - power.sum()) < 1e-8
    return dict(n_bins=len(f), LZ=float(LZ), n_bands=len(fc),
                band_energy_error=float(abs(np.sum(bp) - power.sum())))


def _a_weight():
    assert abs(float(a_weight_db([1000.0])[0])) < 1e-3
    return dict(A1000=float(a_weight_db([1000.0])[0]))


def _geometry():
    worst = None
    for imp in IMP:
        g = build_blade_geometry(FIXED["D2_mm"], imp["D1_D2"], imp["b2_mm"], imp["beta2_deg"])
        assert g.geometry_ok, (imp["impeller_id"], g.geometry_note)
        assert g.passage_min_m > 0
        assert 0.10 < g.outlet_blockage < 0.40
        assert 1.0 < g.chord_m / g.radial_span_m < 2.4
        v = build_volute_geometry(g.D2_m, g.b2_m, 0.06, 0.158,
                                  np.pi * g.D2_m * 3658.0 / 60.0)
        assert v.A_out_m2 > 0 and v.volume_m3 > 0 and v.length_m > 0.1
        if worst is None or g.passage_min_m < worst:
            worst = g.passage_min_m
    return dict(n_designs=len(IMP), min_passage_mm=float(worst * 1e3))


def _radiation():
    f = np.array([20, 100, 1000, 10000])
    Z = radiation_impedance(f, 0.017)
    assert np.all(Z.real >= -1e-9)
    return dict(ReZ=Z.real.tolist())


def _center_operating_points():
    imp = next(i for i in IMP if i["impeller_id"] == "I13")
    d = dict(FIXED)
    d.update(dict(design_id="I13_B5", impeller_id="I13", base_id="B5", split="train",
                  b2_mm=imp["b2_mm"], D1_D2=imp["D1_D2"], beta2_deg=imp["beta2_deg"],
                  tongue_gap_ratio=0.06, evap_thk_mm=47.5))
    g = build_blade_geometry(d["D2_mm"], d["D1_D2"], d["b2_mm"], d["beta2_deg"])
    v = build_volute_geometry(g.D2_m, g.b2_m, 0.06, 0.158,
                              np.pi * g.D2_m * 3658.0 / 60.0)
    cl = AeroClosures()
    Qd = d["Q_target_max_m3h"] / 3600.0
    rows = []
    for c in CONDITIONS:
        flow = build_flow_path(c, g, v, d)
        op = solve_operating_point(c["V_set"], flow, g, v, cl, Qd, MOTOR)
        R = MOTOR.R_winding(op.T_winding_C)
        v_res = op.V_motor - (MOTOR.Ke * 2.0 * np.pi * op.N_rpm / 60.0 + R * op.I_A + MOTOR.V_brush)
        p_res = op.dp_fan_static_Pa - op.dp_system_Pa
        assert abs(v_res) < 1e-4, (c["cond_id"], v_res)
        assert abs(p_res) < 0.1, (c["cond_id"], p_res)
        rows.append(dict(cond_id=c["cond_id"], N=op.N_rpm, Q=op.Q_m3s * 3600.0,
                         dp=op.dp_fan_static_Pa, I=op.I_A, v_res=v_res, p_res=p_res))
    return dict(n_conditions=len(rows), max_voltage_residual=float(np.max(np.abs([r["v_res"] for r in rows]))),
                max_pressure_residual=float(np.max(np.abs([r["p_res"] for r in rows]))),
                min_N=float(np.min([r["N"] for r in rows])), max_N=float(np.max([r["N"] for r in rows])))


def _bpf_synthetic():
    f = np.arange(20.0, 20000.0 + 0.1, 4.0)
    P = np.full_like(f, 1e-9)
    f0 = 2214.0
    k = int(np.argmin(np.abs(f - f0)))
    P[k] = 1e-4
    b = bpf_metrics(f, P, f0)
    assert b["BPF_tone_detected"]
    assert b["BPF_prominence_dB"] > 10
    return b


def _plate():
    p = build_plate(0.30, 0.22, 2.4, 2.0)
    assert len(p.modes) == 16
    assert p.modes[0][2] > 10
    return dict(f11=p.modes[0][2], mass=p.mass_kg)


def run_verification(out_dir: str | None = None) -> dict:
    c = Checker()
    c.check("core_resistance_recovery", _core_fit)
    c.check("duct_tmm_determinant", _duct_det)
    c.check("coherent_and_csd_interference", _coherent_sources)
    c.check("welch_energy_and_bands", _welch_energy)
    c.check("a_weighting_1000Hz", _a_weight)
    c.check("parametric_geometry_all_13", _geometry)
    c.check("piston_radiation_resistance", _radiation)
    c.check("center_30_operating_points", _center_operating_points)
    c.check("bpf_metric_synthetic_tone", _bpf_synthetic)
    c.check("plate_modal_model", _plate)
    result = dict(version="5.0.0-L", all_passed=all(x["passed"] for x in c.checks),
                  checks=c.checks)
    if out_dir:
        vdir = os.path.join(out_dir, "validation")
        os.makedirs(vdir, exist_ok=True)
        with open(os.path.join(vdir, "verification.json"), "w", encoding="utf-8") as fh:
            json.dump(result, fh, ensure_ascii=False, indent=2)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join("data", "v50", "v50_L_rom"))
    a = ap.parse_args(argv)
    r = run_verification(a.out)
    print(json.dumps(r, ensure_ascii=False, indent=2))
    return 0 if r["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
