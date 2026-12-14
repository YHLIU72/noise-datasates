"""Distributed V6 broadband/tone source assembly.

All source closures are explicit uncalibrated scenarios.  Corcos wall-pressure
coherence is integrated over finite rectangular patches (not just patch
centres).  Periodic wake forces and random broadband forces are kept separate.
"""
from __future__ import annotations

import numpy as np
from scipy.special import beta as beta_fn

from ..kernel import (
    goody, pressure_shape, corcos_force_csd_integral, corcos_force_csd,
    force_csd_to_q, force_to_q, wake_tone, passive,
)
from ..aero.passage import radial_profiles


def turbulence_velocity_psd(f, U: float, ell: float, I_t: float) -> np.ndarray:
    """Lorentz-type one-sided velocity PSD [m^2/s^2/Hz], variance=(I_t U)^2."""
    if U <= 0 or ell <= 0 or I_t < 0:
        raise ValueError("turbulence velocity inputs")
    tau = ell / U
    farr = np.atleast_1d(np.asarray(f, float))
    norm = 2.0 * np.pi * tau / (0.5 * beta_fn(0.5, 1.0 / 3.0))
    var = (I_t * U) ** 2
    return var * norm / (1.0 + (2.0 * np.pi * farr * tau) ** 2) ** (5.0 / 6.0)


def _patches_pressure_shape(f, U_arr, ell_arr, Cp: float, rho: float) -> np.ndarray:
    """Return (nf,npatch) unnormalised local force PSD = p_psd*A^2 (N^2/Hz)."""
    farr = np.atleast_1d(np.asarray(f, float))
    U_arr = np.atleast_1d(np.asarray(U_arr, float))
    ell_arr = np.broadcast_to(np.asarray(ell_arr, float), U_arr.shape)
    out = np.zeros((len(farr), len(U_arr)))
    for j in range(len(U_arr)):
        if U_arr[j] > 0:
            out[:, j] = pressure_shape(farr, float(U_arr[j]), float(ell_arr[j]), Cp, rho)
    return out


def compute_local_flow(case, op, geom, volute, env: dict, closures) -> dict:
    """Build local strip velocities, BL parameters and sector-flow diagnostics."""
    # Tongue sector local flow is sector 0 (near scroll tongue) in the
    # circumferential collector; fall back to mean sector flow if unavailable.
    qsec = getattr(op.collector, "get", lambda *a: None)("q")
    if qsec is None and isinstance(op.collector, dict):
        qsec = op.collector.get("q")
    if qsec is None or len(np.atleast_1d(qsec)) == 0:
        qsec = np.full(12, op.Q_m3s / 12.0)
    qsec = np.asarray(qsec, float)
    q_tongue = float(qsec[0])
    q_mean = float(np.mean(qsec))
    n_sector = len(qsec)
    # radial_profiles takes the equivalent total flow of a uniform annulus;
    # for one circumferential sector that is q_sector * N_sectors.
    q_equiv_tongue = q_tongue * n_sector
    nonuniform_factor = float(np.sum(qsec ** 2) / max((np.sum(qsec)) ** 2, 1e-30) * n_sector)
    # sector-energy-equivalent total flow for the circumferential average of
    # distributed blade-surface sources (mass-weighted RMS flow).
    Q_sector_eff = float(op.Q_m3s * nonuniform_factor)
    n_strip = int(len(case.tongue_areas))
    Cwall = float(closures.endwall_C) if case.use_radial_endwalls else 0.0
    try:
        rad = radial_profiles(geom, op.N_rpm, q_equiv_tongue, env["rho"], env["mu"],
                              n_strip=n_strip, Cwall=Cwall)
    except Exception:
        # fall back to full mean flow but retain explicit flag
        rad = radial_profiles(geom, op.N_rpm, op.Q_m3s, env["rho"], env["mu"],
                              n_strip=n_strip, Cwall=Cwall)
        rad["fallback_mean_flow"] = True
    nu = env["mu"] / env["rho"]
    cm = rad["cm"][-1, :]
    rel = rad["relative_U"][-1, :]
    ctheta = rad["ctheta_abs"][-1, :]
    delta = np.empty(n_strip)
    tau = np.empty(n_strip)
    bl_ok = np.zeros(n_strip, dtype=bool)
    for j in range(n_strip):
        bl = rad["BL"][j]
        U = max(float(rel[j]), 1e-3)
        Re = max(U * float(case.chord) / nu, 1e3)
        d_fb = 0.37 * float(case.chord) * Re ** (-0.2)
        t_fb = 0.5 * env["rho"] * U ** 2 * 0.0592 * Re ** (-0.2)
        if "delta" in bl and np.all(np.isfinite(bl["delta"])):
            delta[j] = max(float(bl["delta"][-1]), 1e-6)
            tau[j] = max(float(bl["tau"][-1]), 1e-8)
            bl_ok[j] = bool(bl["zpg_candidate"][-1])
        else:
            delta[j] = d_fb
            tau[j] = t_fb
            bl_ok[j] = False
    # LE patches (different count) take interpolated axial-strip values.
    if len(case.le_areas) != n_strip and len(case.le_areas) > 0:
        x_old = np.linspace(0.0, 1.0, n_strip)
        x_new = np.linspace(0.0, 1.0, len(case.le_areas))
        interp = lambda a: np.interp(x_new, x_old, a)
    else:
        interp = lambda a: a
    c_ref = float(np.mean(np.asarray(op.collector["mean_blade_state"]["ctheta2_eff"]).reshape(-1)))
    Ut_t = 0.7 * np.hypot(cm, c_ref)
    return dict(
        radial=rad, local_Q_tongue_m3s=q_tongue, local_Q_mean_m3s=q_mean,
        local_Q_tongue_equivalent_m3s=q_equiv_tongue,
        sector_energy_factor=nonuniform_factor, Q_sector_effective_m3s=Q_sector_eff,
        U_tongue=rel, Ut_tongue=Ut_t, delta_tongue=delta, tau_tongue=tau,
        bl_valid_fraction=float(np.mean(bl_ok)),
        BL_zpg_flags=bl_ok,
        # TE pulse uses the same axial strip count; LE patches may differ.
        U_te=np.asarray(rel, float).copy(),
        delta_te=np.asarray(delta, float).copy(),
        tau_te=np.asarray(tau, float).copy(),
        U_le=interp(rel), delta_le=interp(delta), tau_le=interp(tau),
        Ut_le=0.7 * np.hypot(interp(cm), c_ref),
        fallback_mean_flow=bool(rad.get("fallback_mean_flow", False)),
    )


def broadband_source_csd(f, case, local: dict, closures, flags: dict | None = None) -> np.ndarray:
    """Assemble full broadband S_qq(f) [m^6/s^2/Hz] for all V6 source columns.

    Column order: tongue patches, TE patches, LE patches, then internal duct
    sources [filter, evaporator, heater branch, damper/bypass].
    """
    flags = {} if flags is None else flags
    farr = np.atleast_1d(np.asarray(f, float))
    nf = len(farr)
    nt, nte, nle = len(case.tongue_areas), len(case.te_areas), len(case.le_areas)
    Ns = nt + nte + nle + 4
    S = np.zeros((nf, Ns, Ns), complex)
    rho = case.rho
    omega = 2.0 * np.pi * farr
    i0 = 0
    ite = nt
    ile = nt + nte
    iduct = nt + nte + nle

    # 1. Tongue broadband separation-wall-pressure proxy (independent axial patches)
    if float(closures.C_tongue_sep) > 0:
        F_t = _patches_pressure_shape(
            farr, local["Ut_tongue"], max(2.0 * case.tongue_gap, 1e-4),
            float(closures.C_tongue_sep), rho)
        F_t *= np.asarray(case.tongue_areas, float)[None, :] ** 2
        qpsd_t = F_t / np.maximum((omega[:, None] * rho * case.d_tongue) ** 2, 1e-300)
        idx = np.arange(nt)
        S[:, i0 + idx, i0 + idx] = qpsd_t

    # 2. Trailing-edge Goody wall pressure with finite-patch Corcos area integral
    Uc = max(0.8 * float(np.mean(local["U_te"])), 1e-3)
    for j, fj in enumerate(farr):
        wall = goody(fj, local["U_te"], local["delta_te"], local["tau_te"],
                     case.mu / rho, rho)
        wall_scaled = wall * float(case.Z) * float(closures.C_te_force) ** 2
        if flags.get("corcos_area_integral", True):
            C_F = corcos_force_csd_integral(
                fj, case.te_centers, case.te_sides, wall_scaled, Uc,
                float(closures.corcos_alpha_x), float(closures.corcos_alpha_z), nq=6)
        else:
            # source ablation: centroid point-patch Corcos (no finite-area integral)
            C_F = corcos_force_csd(
                fj, case.te_centers, case.te_areas, wall_scaled, Uc,
                float(closures.corcos_alpha_x), float(closures.corcos_alpha_z))
        S[j, ite:ite + nte, ite:ite + nte] = force_csd_to_q(fj, C_F, rho, case.d_te)

    # 3. Leading-edge inflow-turbulence gust proxy (independent patches)
    ell_le = float(closures.le_integral_scale_chord_ratio) * float(case.chord)
    CL_alpha = 2.0 * np.pi * float(closures.C_le_gust)
    F_le = np.zeros((nf, nle))
    for j in range(nle):
        U = float(local["U_le"][j])
        if U > 0:
            Su = turbulence_velocity_psd(
                farr, U, max(ell_le, 1e-4), float(closures.le_turbulence_intensity))
            F_le[:, j] = (0.5 * rho * U * float(case.le_areas[j]) * CL_alpha) ** 2 * Su
    qpsd_le = F_le / np.maximum((omega[:, None] * rho * case.d_le) ** 2, 1e-300)
    idx = np.arange(nle)
    S[:, ile + idx, ile + idx] = qpsd_le

    # 4. Internal duct sources (pressure fluctuations with local available flow)
    def duct_psd(Uface: float, eps_porosity: float, area: float, ell: float,
                 Cp: float, sep: float) -> np.ndarray:
        if Uface <= 0 or Cp <= 0 or area <= 0 or sep <= 0:
            return np.zeros(nf)
        Uc_loc = Uface / max(eps_porosity, 1e-6)
        p = pressure_shape(farr, Uc_loc, max(ell, 1e-5), Cp, rho)
        F = p * area ** 2
        return F / np.maximum((omega * rho * sep) ** 2, 1e-300)

    # filter
    S[:, iduct, iduct] = duct_psd(
        case.Q / max(case.core_filter.area_m2, 1e-9), case.core_filter.porosity,
        case.core_filter.area_m2, case.core_filter.gap, float(closures.C_filter),
        max(case.core_filter.length, 1e-3))
    # evaporator (all flow)
    S[:, iduct + 1, iduct + 1] = duct_psd(
        case.Q / max(case.core_evap.area_m2, 1e-9), case.core_evap.porosity,
        case.core_evap.area_m2, case.core_evap.gap, float(closures.C_evap),
        max(case.core_evap.length, 1e-3))
    # heater hot branch
    if case.hot and case.Q_hot > 0:
        S[:, iduct + 2, iduct + 2] = duct_psd(
            case.Q_hot / max(case.core_heater.area_m2, 1e-9), case.core_heater.porosity,
            case.core_heater.area_m2, case.core_heater.gap, float(closures.C_heater),
            max(case.core_heater.length, 1e-3))
    # bypass/damper branch
    if case.bypass and case.Q_bypass > 0:
        A_bp = float(np.prod(case.bp_wh))
        S[:, iduct + 3, iduct + 3] = duct_psd(
            case.Q_bypass / max(A_bp, 1e-9), 1.0, A_bp,
            max(0.02 * case.outlet_len, 1e-3), float(closures.C_damper),
            max(0.5 * case.outlet_len, 1e-3))
    # validate Hermitian PSD; never clip a negative eigenvalue
    S = (S + S.swapaxes(1, 2).conj()) / 2.0
    passive(S, "broadband S_qq", tol=1e-8, batched=True)
    return S


def broadband_source_proxy_psd(f, case, local: dict, closures) -> np.ndarray:
    """Unnormalised source force/pressure strength proxy for HF extension."""
    farr = np.atleast_1d(np.asarray(f, float))
    rho = case.rho
    nt = len(case.tongue_areas)
    nte = len(case.te_areas)
    nle = len(case.le_areas)
    if nt:
        if float(closures.C_tongue_sep) > 0:
            F_t = _patches_pressure_shape(
                farr, local["Ut_tongue"], max(2.0 * case.tongue_gap, 1e-4),
                float(closures.C_tongue_sep), rho)
            total = np.sum(F_t * np.asarray(case.tongue_areas, float)[None, :] ** 2, axis=1)
        else:
            total = np.zeros(len(farr))
    else:
        total = np.zeros(len(farr))
    if nte:
        for j, fj in enumerate(farr):
            wall = goody(fj, local["U_te"], local["delta_te"], local["tau_te"],
                         case.mu / rho, rho)
            total[j] += float(np.sum(wall * np.asarray(case.te_areas) ** 2 *
                                     case.Z * float(closures.C_te_force) ** 2))
    if nle:
        ell_le = max(float(closures.le_integral_scale_chord_ratio) * float(case.chord), 1e-4)
        CL_alpha = 2.0 * np.pi * float(closures.C_le_gust)
        for j in range(nle):
            U = float(local["U_le"][j])
            if U > 0:
                Su = turbulence_velocity_psd(
                    farr, U, ell_le, float(closures.le_turbulence_intensity))
                total += (0.5 * rho * U * float(case.le_areas[j]) * CL_alpha) ** 2 * Su
    for Uface, por, area, ell, Cp in [
        (case.Q / max(case.core_filter.area_m2, 1e-9), case.core_filter.porosity,
         case.core_filter.area_m2, case.core_filter.gap, float(closures.C_filter)),
        (case.Q / max(case.core_evap.area_m2, 1e-9), case.core_evap.porosity,
         case.core_evap.area_m2, case.core_evap.gap, float(closures.C_evap)),
    ]:
        if Uface > 0 and Cp > 0:
            p = pressure_shape(farr, Uface / max(por, 1e-6), max(ell, 1e-5), Cp, rho)
            total += p * area ** 2
    if case.hot and case.Q_hot > 0:
        p = pressure_shape(farr, case.Q_hot / max(case.core_heater.area_m2 * case.core_heater.porosity, 1e-9),
                           max(case.core_heater.gap, 1e-5), float(closures.C_heater), rho)
        total += p * case.core_heater.area_m2 ** 2
    if case.bypass and case.Q_bypass > 0:
        A_bp = float(np.prod(case.bp_wh))
        p = pressure_shape(farr, case.Q_bypass / max(A_bp, 1e-9),
                           max(0.02 * case.outlet_len, 1e-3), float(closures.C_damper), rho)
        total += p * A_bp ** 2
    return np.maximum(total, 0.0)


def wake_tone_force(case, local: dict, order: int, blade_theta, blade_load,
                    closures) -> np.ndarray:
    """Complex RMS wake/tongue forces per tongue patch [N]."""
    fj = order * case.N_rpm / 60.0
    if fj <= 0:
        return np.zeros(len(case.tongue_areas), complex)
    pitch = np.pi * case.D2 / case.Z
    return wake_tone(
        fj, int(order), int(case.Z), local["U_tongue"], local["Ut_tongue"],
        case.chord, local["delta_tongue"], case.tongue_gap, pitch,
        case.tongue_areas, case.rho, case.mu / case.rho,
        theta_blade=blade_theta, loads=blade_load,
        Cload=float(closures.C_load_tongue),
        Cp_potential=float(closures.C_potential),
        response_length=2.0 * case.tongue_radius)
