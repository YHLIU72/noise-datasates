"""Freeze A1 reference source scales and M2 energy-budget efficiencies.

Run once (independent of generation order):
    python -m src.v51.stochastic.frozen_reference --out src/v51/configs/frozen_reference.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os

import numpy as np

from ..aero.meanline import AeroClosures
from ..aero.system import solve_operating_point
from ..configs.platform import (
    BASE_CONFIGS, CONDITIONS, DF_V51, F_CALC_MAX, F_CALC_MIN, FIXED, IMP,
    MOTOR, RHO0, C0, MU0, SOURCES,
)
from ..geometry.factory import build_geometry, build_flow
from ..stochastic.reference import integral, freeze_reference
from ..unsteady.broadband import (
    build_raw_sources, core_available_power, vortex_available_power,
    motor_loss_power,
)

SOURCE_NAMES = ["trailing_edge", "leading_edge", "vortex", "core", "motor"]

# V5.0-L reference point powers (centre I13_B5, C1 P08, cond_id=6), read from
# data/v50/v50_L_rom/runs_reference.csv.  Fallback values match the release.
_V50_REF_FALLBACK = dict(
    trailing_edge=4.2180173715675816e-05,
    leading_edge=3.4016269125545025e-06,
    vortex=8.844229972641704e-06,
    core=1.0204880737663506e-05,
    motor=3.4016269125545016e-06,
)


def load_v50_reference_powers(path: str | None = None) -> dict:
    if path is None:
        path = os.path.join("data", "v50", "v50_L_rom", "runs_reference.csv")
    if os.path.exists(path):
        import pandas as pd
        T = pd.read_csv(path)
        row = T[(T.design_id == "I13_B5") & (T.cond_id == 6)]
        if len(row):
            return {k: float(row["source_%s_W" % k].iloc[0]) for k in SOURCE_NAMES}
    return dict(_V50_REF_FALLBACK)


def reference_design() -> dict:
    imp = next(i for i in IMP if i["impeller_id"] == "I13")
    d = dict(FIXED)
    d.update(dict(
        design_id="I13_B5", impeller_id="I13", base_id="B5", split="train",
        b2_mm=imp["b2_mm"], D1_D2=imp["D1_D2"], beta2_deg=imp["beta2_deg"],
        tongue_gap_ratio=BASE_CONFIGS["B5"]["tongue_gap_ratio"],
        evap_thk_mm=BASE_CONFIGS["B5"]["evap_thk_mm"],
        blade_spacing_irreg=0.0, lining_coverage=0.0, rpm_top=3658.0,
        motor_id="M-V51-NOM-001",
    ))
    return d


def reference_condition() -> dict:
    return next(c for c in CONDITIONS if c["cond_group"] == "C1_VENT_REC_COLD"
                and c["blower_level"] == 8)


def f_calc_grid() -> np.ndarray:
    return np.arange(F_CALC_MIN, F_CALC_MAX + 1e-9, DF_V51)


def freeze_for_policy(policy: str, f_calc=None, w_ref: dict | None = None) -> dict:
    if f_calc is None:
        f_calc = f_calc_grid()
    if w_ref is None:
        w_ref = load_v50_reference_powers()
    d = reference_design()
    c = reference_condition()
    geom, volute, fit_ok, note = build_geometry(d, policy)
    if volute is None or not geom.geometry_ok:
        raise RuntimeError(f"reference geometry failed under {policy}: {note}")
    flow = build_flow(d, c, geom, volute, policy)
    closures = AeroClosures()
    Qd = float(d["Q_target_max_m3h"]) / 3600.0
    op = solve_operating_point(c["V_set"], flow, geom, volute, closures, Qd,
                               MOTOR, T_amb_C=23.0, rho=RHO0, mu=MU0)
    flow.hot_fraction = float(op.hot_fraction)
    raw = build_raw_sources(f_calc, geom, volute, flow, op, SOURCES,
                            rho=RHO0, c=C0, mu=MU0,
                            motor_R_ohm=MOTOR.R20, motor_V_brush=MOTOR.V_brush)
    scales = freeze_reference(f_calc, raw, w_ref)
    eta_core = w_ref["core"] / max(core_available_power(op.Q_m3s, op.system.dp_evap_Pa), 1e-30)
    eta_vortex = w_ref["vortex"] / max(
        vortex_available_power(geom, volute, op.fan, rho=RHO0), 1e-30)
    eta_motor = w_ref["motor"] / max(
        motor_loss_power(op, MOTOR.R20, MOTOR.V_brush), 1e-30)
    etas = dict(core=float(eta_core), vortex=float(eta_vortex), motor=float(eta_motor))
    # sanity: if any eta invalid, fail loudly
    for k, v in etas.items():
        if not np.isfinite(v) or v <= 0:
            raise RuntimeError(f"invalid reference efficiency for {k}: {v}")
    f_hash = hashlib.sha256(np.asarray(f_calc, np.float64).tobytes()).hexdigest()[:16]
    return dict(
        geometry_policy=policy,
        geometry_hash=geom.geometry_note,
        fit_ok=bool(fit_ok),
        reference_design="I13_B5",
        reference_cond_id=int(c["cond_id"]),
        reference_condition=c["cond_group"],
        op_summary=dict(N_rpm=float(op.N_rpm), Q_m3s=float(op.Q_m3s),
                        dp_static_Pa=float(op.dp_fan_static_Pa),
                        I_A=float(op.I_A), P_shaft_W=float(op.P_shaft_W),
                        dp_evap_Pa=float(op.system.dp_evap_Pa)),
        W_ref={k: float(v) for k, v in w_ref.items()},
        raw_integrals={k: float(integral(f_calc, raw[k])) for k in SOURCE_NAMES},
        scales={k: float(scales[k]) for k in SOURCE_NAMES},
        etas=etas,
        f_calc_hash=f_hash,
        f_calc_min=float(f_calc[0]), f_calc_max=float(f_calc[-1]),
        n_f_calc=int(len(f_calc)),
        source_functions="V5.1-S A1 raw proxies (goody_like_wall_pressure, continuous LE norm)",
        frozen_utc="2026-12-14",
    )


def build_frozen_table() -> dict:
    f = f_calc_grid()
    w = load_v50_reference_powers()
    out = dict(
        registry_version="V51-FROZEN-1.0",
        note=("Reference conversion coefficients and independent-budget efficiencies "
              "frozen once at centre I13_B5 / C1 P08 (cond_id=6).  W_ref is the V5.0-L "
              "reference mechanism power; scales and etas are derived per geometry policy "
              "and must not be refitted per condition or on A/B."),
        f_calc_hash=hashlib.sha256(f.astype(np.float64).tobytes()).hexdigest()[:16],
        W_ref=w,
        policies={},
    )
    for policy in ("legacy_v50", "fixed_platform_crossed"):
        out["policies"][policy] = freeze_for_policy(policy, f, w)
    return out


def load_frozen(path: str | None = None) -> dict:
    if path is None:
        path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "configs", "frozen_reference.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "configs", "frozen_reference.json"))
    a = ap.parse_args(argv)
    table = build_frozen_table()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(table, fh, ensure_ascii=False, indent=2)
    print(json.dumps(table, ensure_ascii=False, indent=2)[:4000])


if __name__ == "__main__":
    main()
