"""Blade-order / rotor-stator synchronous tone model (V5.1-S section 5)."""
from __future__ import annotations

import numpy as np

from ..stochastic.reference import blade_order_factor
from ..aero.meanline import FlowState
from .wake import WakeState, wake_harmonics, tongue_source


def order_factor_for_k(k: int, theta_rad: np.ndarray, relative_load: np.ndarray) -> complex:
    return complex(blade_order_factor([k], theta_rad, relative_load)[0])


def wake_order_set(geom, blade_state: dict | None, aero: FlowState,
                   ws: WakeState, max_harmonics: int = 6,
                   max_sidebands: int = 2, sideband_threshold: float = 0.01):
    """Candidate synchronous orders and complex wake velocity harmonics.

    For identical equally spaced blades only k = m*Z survive (factor 1).  Local
    blade angle/position deviations introduce BPF +/- nX sidebands through the
    exact array factor; sidebands below ``sideband_threshold`` are dropped to
    keep the time-series synthesis bounded.
    """
    Z = int(geom.Z)
    if blade_state is None:
        theta = 2.0 * np.pi * np.arange(Z) / Z
        rel = np.ones(Z)
    else:
        theta = np.asarray(blade_state["theta_rad"], float)
        rel = np.asarray(blade_state["relative_load"], float)
    orders = []
    seen = set()
    for m in range(1, max_harmonics + 1):
        cand = [m * Z]
        if max_sidebands > 0:
            for n in range(-max_sidebands, max_sidebands + 1):
                if n != 0:
                    cand.append(m * Z + n)
        for k in cand:
            if k <= 0 or k in seen:
                continue
            seen.add(k)
            f_k = k * aero.N_rpm / 60.0
            if f_k < 20.0 or f_k > 20000.0:
                continue
            fac = order_factor_for_k(k, theta, rel)
            is_bpf = (k % Z == 0)
            if (not is_bpf) and abs(fac) < sideband_threshold:
                continue
            # single-blade pulse harmonic at per-pitch index j = k/Z
            u_k = complex(wake_harmonics(np.array([k / Z]), ws, geom, aero)[0]) * fac
            orders.append(dict(order_k=int(k), f_Hz=float(f_k), array_factor=complex(fac),
                               is_bpf_harmonic=bool(is_bpf),
                               bpf_harmonic_index=int(round(k / Z)) if is_bpf else 0,
                               u_rms=u_k))
    return orders


def order_tones(geom, volute, aero: FlowState, ws: WakeState,
                blade_state: dict | None, C_tongue: float,
                rho: float = 1.2, max_harmonics: int = 6,
                max_sidebands: int = 2, sideband_threshold: float = 0.01) -> list[dict]:
    """Return tone dictionaries with complex cavity source q_k and order_k."""
    orders = wake_order_set(geom, blade_state, aero, ws, max_harmonics,
                            max_sidebands, sideband_threshold)
    if not orders:
        return []
    ks = np.array([o["order_k"] for o in orders], float)
    f = np.array([o["f_Hz"] for o in orders], float)
    u = np.array([o["u_rms"] for o in orders], complex)
    src = tongue_source(geom, volute, aero, u, f, rho=rho, C_tongue=C_tongue)
    out = []
    for i, o in enumerate(orders):
        label = f"BPF{o['bpf_harmonic_index']}" if o["is_bpf_harmonic"] else f"ORD_{o['order_k']}"
        out.append(dict(
            order_k=o["order_k"], f_Hz=o["f_Hz"], q_k=complex(src["q_j"][i]),
            p_tongue=complex(src["p_j"][i]), u_rms=complex(o["u_rms"]),
            array_factor=complex(o["array_factor"]),
            is_bpf_harmonic=o["is_bpf_harmonic"],
            bpf_harmonic_index=o["bpf_harmonic_index"],
            label=label, group="aero_tone" if o["is_bpf_harmonic"] else "aero_sideband",
        ))
    return out
