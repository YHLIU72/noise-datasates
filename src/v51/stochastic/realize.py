"""Hierarchical realization of platform/parts/assembly/session/run variables.

All draws are keyed by physical object identifiers through rng_for(), never by
generation order.  The same actual part instance returns identical geometry and
hash across every assembly it participates in.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json

import numpy as np

from ..configs.platform import FIXED, MOTOR, RHO0, C0, MU0, P0
from .registry import PriorRegistry, key_rng, blade_deviations


def _hash(obj) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def part_design_ids(design: dict) -> dict:
    """Nominal part design identifiers under the fixed-platform-crossed policy.

    The volute/tongue module depends only on tongue_gap_ratio; the core module
    depends only on evaporator thickness; the impeller part on its own BBD
    factors; the case is the fixed platform.  The same nominal part design is
    therefore shared across every crossed combination.
    """
    gap = float(design["tongue_gap_ratio"])
    thk = float(design["evap_thk_mm"])
    gap_tag = f"{gap * 100:.0f}"
    thk_tag = f"{thk:.1f}".replace(".", "p")
    imp_sig = f"{design['b2_mm']:.2f}|{design['D1_D2']:.3f}|{design['beta2_deg']:.1f}"
    imp_hash = _hash(imp_sig)[:6]
    return dict(
        impeller_design_id=f"IMPD-{design['impeller_id']}-{imp_hash}",
        volute_design_id=f"VOL-G{gap_tag}",
        core_design_id=f"CORE-{thk_tag}",
        case_design_id="CASE-PLAT-V51",
    )


@dataclass
class PlatformState:
    seed: int
    E_rel: float
    R20_rel: float
    hash: str

    def motor(self):
        return MOTOR.__class__(**{**MOTOR.__dict__, "R20": MOTOR.R20 * self.R20_rel})


@dataclass
class PartState:
    part_type: str
    part_id: str
    design_id: str
    unit_index: int
    params: dict
    hash: str
    blades: dict | None = None


@dataclass
class AssemblyState:
    assembly_id: str
    design_id: str
    unit_id: str
    unit_index: int
    impeller_part: PartState
    volute_part: PartState
    core_part: PartState
    case_part: PartState
    params: dict
    hash: str


@dataclass
class SessionState:
    session_id: str
    session_key: str
    params: dict


class Realizer:
    def __init__(self, seed: int, registry: PriorRegistry):
        self.seed = int(seed)
        self.registry = registry
        self._platform = None
        self._parts = {}
        self._assemblies = {}
        self._sessions = {}

    # ---------------- platform ----------------
    def platform(self) -> PlatformState:
        if self._platform is None:
            r = key_rng(self.seed, "platform", "PLAT-V51")
            E_rel = self.registry.draw_lognormal_rel(r, "platform.E_rel")
            r2 = key_rng(self.seed, "platform", "MOTOR-V51")
            R20_rel = self.registry.draw_lognormal_rel(r2, "platform.R20_rel")
            p = dict(E_rel=E_rel, R20_rel=R20_rel)
            self._platform = PlatformState(self.seed, E_rel, R20_rel, _hash(p)[:16])
        return self._platform

    # ---------------- parts ----------------
    def impeller_part(self, design: dict, unit_index: int = 1) -> PartState:
        ids = part_design_ids(design)
        key = ("impeller", ids["impeller_design_id"], unit_index)
        if key in self._parts:
            return self._parts[key]
        pid = f"IMP-{design['impeller_id']}-U{unit_index:02d}"
        r = key_rng(self.seed, "part", "impeller", ids["impeller_design_id"], unit_index)
        beta_bias = self.registry.draw_normal(r, "impeller.beta2_deg")
        thk_bias = self.registry.draw_normal(r, "impeller.blade_thk_mm")
        b2_bias = self.registry.draw_normal(r, "impeller.b2_mm")
        blades = blade_deviations(self.seed, ids["impeller_design_id"] + f"_U{unit_index:02d}",
                                  int(design["blade_count"]), self.registry)
        imb = self.registry.draw_lognormal(key_rng(self.seed, "part", "imbalance", pid),
                                           "impeller.imbalance_gmm_median")
        phase = float(key_rng(self.seed, "part", "imbalance_phase", pid).uniform(0, 2 * np.pi))
        params = dict(
            beta2_bias_deg=beta_bias, blade_thk_bias_mm=thk_bias, b2_bias_mm=b2_bias,
            imbalance_gmm=imb, imbalance_phase_rad=phase,
            imbalance_kgm=imb * 1e-6,
            blade_beta_deg_std=float(np.std(blades["beta_deg"])),
            blade_pos_deg_std=float(np.std(blades["pos_deg"])),
            blade_thk_mm_std=float(np.std(blades["thk_mm"])),
        )
        p = PartState("impeller", pid, ids["impeller_design_id"], unit_index, params,
                      _hash({"id": pid, "params": params})[:16], blades)
        self._parts[key] = p
        return p

    def volute_part(self, design: dict, unit_index: int = 1) -> PartState:
        ids = part_design_ids(design)
        key = ("volute", ids["volute_design_id"], unit_index)
        if key in self._parts:
            return self._parts[key]
        pid = f"VOL-{ids['volute_design_id'].split('-', 1)[1]}-U{unit_index:02d}"
        r = key_rng(self.seed, "part", "volute", ids["volute_design_id"], unit_index)
        gap_bias = self.registry.draw_normal(r, "volute.gap_part_mm")
        params = dict(gap_part_mm=gap_bias)
        p = PartState("volute", pid, ids["volute_design_id"], unit_index, params,
                      _hash({"id": pid, "params": params})[:16])
        self._parts[key] = p
        return p

    def core_part(self, design: dict, unit_index: int = 1) -> PartState:
        ids = part_design_ids(design)
        key = ("core", ids["core_design_id"], unit_index)
        if key in self._parts:
            return self._parts[key]
        pid = f"CORE-{ids['core_design_id'].split('-', 1)[1]}-U{unit_index:02d}"
        r = key_rng(self.seed, "part", "core", ids["core_design_id"], unit_index)
        k_rel = self.registry.draw_lognormal_rel(r, "core.permeability_rel")
        params = dict(permeability_rel=k_rel)
        p = PartState("core", pid, ids["core_design_id"], unit_index, params,
                      _hash({"id": pid, "params": params})[:16])
        self._parts[key] = p
        return p

    def case_part(self, unit_index: int = 1) -> PartState:
        key = ("case", "CASE-PLAT-V51", unit_index)
        if key in self._parts:
            return self._parts[key]
        pid = f"CASE-PLAT-U{unit_index:02d}"
        r = key_rng(self.seed, "part", "case", "CASE-PLAT-V51", unit_index)
        wall = self.registry.draw_normal(r, "case.wall_mm")
        damp = self.registry.draw_lognormal_rel(r, "case.damping_rel")
        params = dict(wall_bias_mm=wall, damping_rel=damp)
        p = PartState("case", pid, "CASE-PLAT-V51", unit_index, params,
                      _hash({"id": pid, "params": params})[:16])
        self._parts[key] = p
        return p

    # ---------------- assembly ----------------
    def assembly(self, design: dict, unit_index: int = 1) -> AssemblyState:
        key = (design["design_id"], unit_index)
        if key in self._assemblies:
            return self._assemblies[key]
        imp = self.impeller_part(design, unit_index)
        vol = self.volute_part(design, unit_index)
        cor = self.core_part(design, unit_index)
        cas = self.case_part(unit_index)
        aid = f"ASM-{design['design_id']}-U{unit_index:02d}"
        r = key_rng(self.seed, "assembly", design["design_id"], unit_index)
        gap_asm = self.registry.draw_normal(r, "assembly.gap_mm")
        mount = self.registry.draw_lognormal_rel(r, "assembly.mount_stiffness_rel")
        p2x = self.registry.draw_bernoulli(r, "assembly.p_2x")
        f2x = self.registry.draw_lognormal_rel(r, "assembly.f2x_ratio") if p2x else 0.0
        phase2x = float(key_rng(self.seed, "assembly", "2x_phase", design["design_id"], unit_index)
                        .uniform(0, 2 * np.pi))
        params = dict(gap_assembly_mm=gap_asm, mount_stiffness_rel=mount,
                      has_2x=bool(p2x), f2x_ratio=float(f2x), phase_2x_rad=phase2x)
        h = _hash({"parts": [imp.hash, vol.hash, cor.hash, cas.hash],
                   "params": params, "assembly": aid})[:16]
        a = AssemblyState(aid, design["design_id"], f"{design['design_id']}_U{unit_index:02d}",
                          unit_index, imp, vol, cor, cas, params, h)
        self._assemblies[key] = a
        return a

    # ---------------- session ----------------
    def session(self, design_id: str, unit_index: int = 1) -> SessionState:
        key = (design_id, unit_index)
        if key in self._sessions:
            return self._sessions[key]
        sk = f"SES-{design_id}-U{unit_index:02d}"
        r = key_rng(self.seed, "session", sk)
        params = dict(
            T_amb_C=self.registry.draw_normal(r, "session.T_amb_C"),
            mic_gain_bias_dB=self.registry.draw_normal(r, "session.mic_gain_bias_dB"),
            mic_pos_m=self.registry.draw_normal(r, "session.mic_pos_m"),
            flow_bias_rel=self.registry.draw_normal(r, "session.flow_bias_rel"),
            dp_bias_rel=self.registry.draw_normal(r, "session.dp_bias_rel"),
        )
        s = SessionState(sk, sk, params)
        self._sessions[key] = s
        return s


def actual_design(design: dict, assembly: AssemblyState, platform: PlatformState) -> dict:
    """Apply actual part/assembly state to a nominal design dictionary.

    The nominal designs.csv is never overwritten; the returned dict is the
    actual sample geometry/state used by physics calculations.
    """
    d = dict(design)
    imp = assembly.impeller_part.params
    vol = assembly.volute_part.params
    cas = assembly.case_part.params
    asm = assembly.params
    d["b2_mm"] = float(design["b2_mm"]) + imp["b2_bias_mm"]
    d["beta2_deg"] = float(design["beta2_deg"]) + imp["beta2_bias_deg"]
    d["blade_thk_mm"] = float(design["blade_thk_mm"]) + imp["blade_thk_bias_mm"]
    gap_mm_nom = float(design["tongue_gap_ratio"]) * float(design["D2_mm"])
    gap_mm_act = gap_mm_nom + vol["gap_part_mm"] + asm["gap_assembly_mm"]
    d["tongue_gap_mm_nominal"] = gap_mm_nom
    d["tongue_gap_mm_actual"] = gap_mm_act
    d["tongue_gap_ratio_actual"] = gap_mm_act / float(design["D2_mm"])
    d["case_wall_mm"] = float(design["case_wall_mm"]) + cas["wall_bias_mm"]
    d["case_damping_rel"] = cas["damping_rel"]
    d["mount_stiffness_rel"] = asm["mount_stiffness_rel"]
    d["core_permeability_rel"] = assembly.core_part.params["permeability_rel"]
    d["platform_E_rel"] = platform.E_rel
    d["platform_R20_rel"] = platform.R20_rel
    d["has_2x"] = asm["has_2x"]
    d["f2x_ratio"] = asm["f2x_ratio"]
    d["phase_2x_rad"] = asm["phase_2x_rad"]
    return d


def env_from_session(session: SessionState) -> dict:
    T_C = float(session.params["T_amb_C"])
    T_K = T_C + 273.15
    rho = P0 / (287.05 * T_K)
    c = 331.3 * np.sqrt(1.0 + T_C / 273.15)
    return dict(T_amb_C=T_C, T_K=float(T_K), rho=float(rho), c=float(c),
                mu=MU0, p_atm=float(P0), RH=45.0)
