"""Prior registry, scenario handling and keyed random draws for V5.1-S."""
from __future__ import annotations

import json
import os
import numpy as np

from .reference import rng_for

_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_REGISTRY = os.path.join(_HERE, "configs", "prior_registry.json")

SCENARIOS = {
    "default": dict(sigma_scale=1.0, rpm_sd_frac=0.0, rpm_tau_s=0.3,
                    note="strict default: all section-8.1 assumption priors on; rpm OU residual 0"),
    "all_sigma_zero": dict(sigma_scale=0.0, rpm_sd_frac=0.0, rpm_tau_s=0.3,
                           note="degenerate control: all prior sigmas zero, nominal means retained"),
    "sensitivity_rpm": dict(sigma_scale=1.0, rpm_sd_frac=0.0015, rpm_tau_s=0.3,
                            note="sensitivity scenario S1: documented assumption for OU speed residual"),
    "low_uncertainty": dict(sigma_scale=0.5, rpm_sd_frac=0.0, rpm_tau_s=0.3,
                            note="half-sigma prior sensitivity"),
}


class PriorRegistry:
    def __init__(self, path: str | None = None, scenario: str = "default"):
        if path is None:
            path = DEFAULT_REGISTRY
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
        self.path = path
        self.registry_version = data.get("registry_version", "unknown")
        self.priors = data["priors"]
        if scenario not in SCENARIOS:
            raise ValueError(f"unknown scenario {scenario}; choose {sorted(SCENARIOS)}")
        self.scenario = scenario
        self.scenario_cfg = dict(SCENARIOS[scenario])
        self.sigma_scale = float(self.scenario_cfg["sigma_scale"])

    def spec(self, name: str) -> dict:
        if name not in self.priors:
            raise KeyError(f"prior {name} not found")
        s = dict(self.priors[name])
        if "sigma" in s:
            s["sigma"] = float(s["sigma"]) * self.sigma_scale
        if "sigma_log" in s:
            s["sigma_log"] = float(s["sigma_log"]) * self.sigma_scale
        return s

    def sigma(self, name: str) -> float:
        return float(self.spec(name).get("sigma", 0.0))

    def draw_normal(self, rng, name: str) -> float:
        s = self.spec(name)
        mu, sd = float(s["mean"]), float(s["sigma"])
        lo, hi = float(s.get("low", -np.inf)), float(s.get("high", np.inf))
        if sd <= 0:
            return float(np.clip(mu, lo, hi))
        for _ in range(1000):
            v = mu + sd * rng.normal()
            if lo <= v <= hi:
                return float(v)
        return float(np.clip(mu, lo, hi))

    def draw_lognormal_rel(self, rng, name: str) -> float:
        s = self.spec(name)
        med, sd = float(s["mean"]), float(s["sigma"])
        lo, hi = float(s.get("low", 0.0)), float(s.get("high", np.inf))
        if sd <= 0:
            return float(np.clip(med, lo, hi))
        # Treat sigma as log-space standard deviation of the multiplicative factor.
        for _ in range(1000):
            v = med * float(np.exp(sd * rng.normal()))
            if lo <= v <= hi:
                return float(v)
        return float(np.clip(med, lo, hi))

    def draw_lognormal(self, rng, name: str) -> float:
        s = self.spec(name)
        med, sd = float(s["mean"]), float(s.get("sigma_log", s.get("sigma", 0.0)))
        lo, hi = float(s.get("low", 0.0)), float(s.get("high", np.inf))
        if sd <= 0:
            return float(np.clip(med, lo, hi))
        for _ in range(1000):
            v = med * float(np.exp(sd * rng.normal()))
            if lo <= v <= hi:
                return float(v)
        return float(np.clip(med, lo, hi))

    def draw_bernoulli(self, rng, name: str) -> bool:
        s = self.spec(name)
        return bool(rng.random() < float(s["mean"]))

    def rpm_settings(self) -> tuple[float, float]:
        return (float(self.scenario_cfg["rpm_sd_frac"]),
                float(self.scenario_cfg["rpm_tau_s"]))


def key_rng(seed: int, *keys):
    """Stable keyed RNG; never uses Python's built-in hash()."""
    return rng_for(int(seed), *keys)


def blade_deviations(seed: int, unit_id: str, Z: int, registry: PriorRegistry) -> dict:
    """Zero-mean per-blade deviations: smooth circumferential field + residual.

    The smooth part carries 60% of the variance and the independent residual
    the remaining 40%, matching the documented prior basis.  The same impeller
    unit returns the same vector for every assembly it is used in.
    """
    sb = registry.sigma("blade.beta_local_deg")
    sp = registry.sigma("blade.pos_local_deg")
    st = registry.sigma("blade.thk_local_mm")
    theta = 2.0 * np.pi * np.arange(Z) / Z
    out = {}
    for label, sd in (("beta_deg", sb), ("pos_deg", sp), ("thk_mm", st)):
        if sd <= 0:
            out[label] = np.zeros(Z, float)
            continue
        rng_s = key_rng(seed, "blade_smooth", unit_id, label)
        rng_i = key_rng(seed, "blade_resid", unit_id, label)
        smooth = np.zeros(Z)
        # smooth field carries 60% of the variance (two circumferential harmonics)
        for h in (1, 2):
            a = rng_s.normal(0, np.sqrt(0.30) * sd)
            b = rng_s.normal(0, np.sqrt(0.30) * sd)
            smooth += a * np.cos(h * theta) + b * np.sin(h * theta)
        resid = rng_i.normal(0, np.sqrt(0.40) * sd, Z)
        vals = smooth + resid
        vals = vals - vals.mean()
        std = vals.std()
        if std > 0:
            vals = vals * (sd / std)
        out[label] = vals
    return out
