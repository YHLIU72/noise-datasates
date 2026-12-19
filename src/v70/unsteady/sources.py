"""V7 distributed broadband/tone source assembly with review fixes.

P0-02 momentum-conserving attached wake; P0-03 explicit boundary-layer regime
routing (Goody only for turbulent ZPG); P1-02 sector-resolved local flow;
P1-03 finite-area coherent patch CSD for tongue/LE/TE loads.  All source
closures remain explicit uncalibrated scenario priors, not calibrated truth.
"""
from __future__ import annotations

import numpy as np
from scipy.special import beta as beta_fn

from ..kernel import (
    goody, pressure_shape, corcos_force_csd_integral, corcos_force_csd,
    coherent_patch_force_csd, force_csd_to_q, force_to_q, wake_tone, wake_state,
    passive,
)
from ..aero.passage import radial_profiles, classify_bl_regime, REGIME_NAMES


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
    """Return (nf,npatch) local wall-pressure PSD [Pa^2/Hz] (before area integral)."""
    farr = np.atleast_1d(np.asarray(f, float))
    U_arr = np.atleast_1d(np.asarray(U_arr, float))
    ell_arr = np.broadcast_to(np.asarray(ell_arr, float), U_arr.shape)
    out = np.zeros((len(farr), len(U_arr)))
    for j in range(len(U_arr)):
        if U_arr[j] > 0:
            out[:, j] = pressure_shape(farr, float(U_arr[j]), float(ell_arr[j]), Cp, rho)
    return out


def _sector_radial_state(q_equiv, op, geom, env, n_strip, Cwall, case, closures):
    """Evaluate one circumferential sector's radial strip / BL state."""
    rho, mu = env["rho"], env["mu"]
    nu = mu / rho
    fallback = False
    try:
        rad = radial_profiles(geom, op.N_rpm, q_equiv, rho, mu,
                              n_strip=n_strip, Cwall=Cwall)
    except Exception:
        rad = radial_profiles(geom, op.N_rpm, op.Q_m3s, rho, mu,
                              n_strip=n_strip, Cwall=Cwall)
        fallback = True
    cm = np.asarray(rad["cm"][-1, :], float)
    rel = np.asarray(rad["relative_U"][-1, :], float)
    delta = np.empty(n_strip)
    tau = np.empty(n_strip)
    theta = np.empty(n_strip)
    beta = np.empty(n_strip)
    Re_x = np.empty(n_strip)
    Re_theta = np.empty(n_strip)
    x_end = float(rad["s"][-1])
    for j in range(n_strip):
        bl = rad["BL"][j]
        U = max(float(rel[j]), 1e-3)
        Re = max(U * float(case.chord) / nu, 1e3)
        d_fb = 0.37 * float(case.chord) * Re ** (-0.2)
        t_fb = 0.5 * rho * U ** 2 * 0.0592 * Re ** (-0.2)
        if "delta" in bl and np.all(np.isfinite(bl["delta"])):
            delta[j] = max(float(bl["delta"][-1]), 1e-6)
            tau[j] = max(float(bl["tau"][-1]), 1e-8)
            theta[j] = max(float(bl["theta"][-1]) if "theta" in bl else delta[j] / 8.0, 1e-7)
            beta[j] = float(bl["beta"][-1]) if "beta" in bl else 0.0
            Re_x[j] = float(bl["Re"][-1]) if "Re" in bl else Re
        else:
            delta[j] = d_fb
            tau[j] = t_fb
            theta[j] = d_fb / 8.0
            beta[j] = 0.0
            Re_x[j] = Re
        Re_theta[j] = max(U * theta[j] / nu, 0.0)
    regimes = classify_bl_regime(Re_x, Re_theta, beta, closures)
    c_ref = float(np.mean(np.asarray(op.collector["mean_blade_state"]["ctheta2_eff"]).reshape(-1)))
    Ut_t = 0.7 * np.hypot(cm, c_ref)
    return dict(radial=rad, cm=cm, rel=rel, ctheta=np.asarray(rad["ctheta_abs"][-1, :], float),
                delta=delta, tau=tau, theta=theta, beta=beta, Re_x=Re_x,
                Re_theta=Re_theta, regimes=regimes, Ut_t=Ut_t, c_ref=c_ref,
                fallback=fallback)


def compute_local_flow(case, op, geom, volute, env: dict, closures, flags: dict | None = None) -> dict:
    """Build sector-resolved local strip states and regime-routed source input.

    V7 P1-02: each circumferential sector j is evaluated with its own collector
    sector flow q_j (equivalent full-annulus flow q_j*N_sectors), so the
    distributed blade-surface sources see the actual circumferential
    non-uniformity.  Uniform-sector limit reproduces the V6 representative
    sector.  For the tongue (fixed at sector 0) the local state is sector 0.
    """
    flags = {} if flags is None else flags
    qsec = getattr(op.collector, "get", lambda *a: None)("q")
    if qsec is None and isinstance(op.collector, dict):
        qsec = op.collector.get("q")
    if qsec is None or len(np.atleast_1d(qsec)) == 0:
        qsec = np.full(12, op.Q_m3s / 12.0)
    qsec = np.asarray(qsec, float)
    n_sector = len(qsec)
    q_tongue = float(qsec[0])
    q_mean = float(np.mean(qsec))
    nonuniform_factor = float(np.sum(qsec ** 2) / max((np.sum(qsec)) ** 2, 1e-30) * n_sector)
    Q_sector_eff = float(op.Q_m3s * nonuniform_factor)
    n_strip = int(len(case.tongue_areas))
    Cwall = float(closures.endwall_C) if case.use_radial_endwalls else 0.0
    rho, mu = env["rho"], env["mu"]
    nu = mu / rho
    use_sector = bool(flags.get("sector_resolved_sources", True))
    n_eval = n_sector if use_sector else 1
    states = []
    for si in range(n_eval):
        qe = max(float(qsec[si]), 1e-9) * n_sector
        states.append(_sector_radial_state(qe, op, geom, env, n_strip, Cwall, case, closures))

    def _stack(key):
        return np.stack([st[key] for st in states], axis=0)

    rel_s = _stack("rel"); cm_s = _stack("cm"); delta_s = _stack("delta")
    tau_s = _stack("tau"); theta_s = _stack("theta"); beta_s = _stack("beta")
    Rex_s = _stack("Re_x"); Reth_s = _stack("Re_theta"); reg_s = _stack("regimes")
    Ut_s = _stack("Ut_t")
    # LE patch plane interpolation (axial strips -> LE patches)
    def _interp_strips(arr):
        n_le = len(case.le_areas)
        if n_le == n_strip or n_le == 0:
            return arr
        x_old = np.linspace(0.0, 1.0, n_strip)
        x_new = np.linspace(0.0, 1.0, n_le)
        return np.stack([np.interp(x_new, x_old, row) for row in arr], axis=0)
    U_le_s = _interp_strips(rel_s)
    delta_le_s = _interp_strips(delta_s)
    tau_le_s = _interp_strips(tau_s)
    theta_le_s = _interp_strips(theta_s)
    Ut_le_s = 0.7 * np.hypot(_interp_strips(cm_s), states[0]["c_ref"])
    # Regime map diagnostics over evaluated sectors x strips
    flat_reg = reg_s.ravel()
    regime_counts = {REGIME_NAMES[int(c)]: int(np.sum(flat_reg == int(c)))
                     for c in sorted(REGIME_NAMES)}
    n_flat = max(len(flat_reg), 1)
    regime_fraction = {k: v / n_flat for k, v in regime_counts.items()}
    # Dominant regime of sector-0 strips (tongue-adjacent passage)
    reg0 = reg_s[0]
    counts0 = {REGIME_NAMES[int(c)]: int(np.sum(reg0 == int(c))) for c in sorted(REGIME_NAMES)}
    dominant0 = max(counts0, key=counts0.get)
    # Sector-averaged quantities for compact per-patch sources (uniform limit
    # equals the V6 representative-sector result).
    rel_avg = rel_s.mean(axis=0)
    delta_avg = delta_s.mean(axis=0)
    tau_avg = tau_s.mean(axis=0)
    theta_avg = theta_s.mean(axis=0)
    Ut_avg = Ut_s.mean(axis=0)
    U_le_avg = U_le_s.mean(axis=0)
    delta_le_avg = delta_le_s.mean(axis=0)
    tau_le_avg = tau_le_s.mean(axis=0)
    theta_le_avg = theta_le_s.mean(axis=0)
    Ut_le_avg = Ut_le_s.mean(axis=0)
    # P0-02 wake state at tongue gap (sector 0 local state)
    wfactor = float(closures.wake_width_theta_factor)
    twosided = float(closures.wake_two_sided_theta_factor)
    wst = wake_state(rel_s[0], delta_s[0], case.tongue_gap, rho, nu,
                     theta_w=twosided * theta_s[0],
                     wake_width_m=wfactor * theta_s[0],
                     width_theta_factor=wfactor,
                     two_sided_theta_factor=twosided,
                     eddy_nu_factor=float(closures.wake_eddy_nu_factor))
    wake_model_flag = ("legacy_cd" if flags.get("legacy_v60_wake", False)
                       else str(getattr(closures, "wake_model", "momentum_gaussian_v2")))
    wake_regime = ("attached_legacy_cd" if wake_model_flag == "legacy_cd"
                   else "attached_momentum_gaussian")
    sector_q_eval = np.array([abs(float(qsec[si])) for si in range(n_eval)])
    return dict(
        radial=states[0]["radial"],
        n_sectors=int(n_sector), n_sectors_evaluated=int(n_eval),
        local_Q_tongue_m3s=q_tongue, local_Q_mean_m3s=q_mean,
        local_Q_tongue_equivalent_m3s=q_tongue * n_sector,
        sector_energy_factor=nonuniform_factor, Q_sector_effective_m3s=Q_sector_eff,
        # tongue-local (sector 0) values (backward compatible keys)
        U_tongue=rel_s[0], Ut_tongue=Ut_s[0], delta_tongue=delta_s[0],
        tau_tongue=tau_s[0], theta_tongue=theta_s[0],
        # sector-averaged TE/LE values for compact per-patch sources
        U_te=rel_avg.copy(), delta_te=delta_avg.copy(), tau_te=tau_avg.copy(),
        theta_te=theta_avg.copy(),
        U_le=U_le_avg.copy(), delta_le=delta_le_avg.copy(), tau_le=tau_le_avg.copy(),
        theta_le=theta_le_avg.copy(), Ut_le=Ut_le_avg.copy(),
        # full sector-resolved arrays [n_eval, n_strip or n_le]
        sector_q_m3s=sector_q_eval,
        sector_rel=rel_s, sector_Ut=Ut_s, sector_delta_te=delta_s,
        sector_tau_te=tau_s, sector_theta_te=theta_s, sector_beta_end=beta_s,
        sector_Re_x=Rex_s, sector_Re_theta=Reth_s, sector_regime_code=reg_s,
        sector_U_le=U_le_s, sector_delta_le=delta_le_s, sector_tau_le=tau_le_s,
        sector_theta_le=theta_le_s, sector_Ut_le=Ut_le_s,
        # regime + wake diagnostics
        regime_counts=regime_counts, regime_fraction=regime_fraction,
        goody_domain_fraction=float(regime_fraction.get("turbulent_zpg", 0.0)),
        separated_fraction=float(regime_fraction.get("separated_unresolved", 0.0)),
        bl_regime_dominant=dominant0, bl_regime_dominant_counts=counts0,
        bl_valid_fraction=float(np.mean(reg_s == 0)),
        BL_zpg_flags=(reg_s[0] == 0),
        sector_flow_cv=float(np.std(sector_q_eval) / max(np.mean(sector_q_eval), 1e-12)),
        sector_U_te_cv=float(np.std(rel_s.mean(axis=1)) / max(np.mean(rel_s.mean(axis=1)), 1e-12)),
        wake_model=wake_model_flag, wake_regime=wake_regime,
        wake_branch_feasible=bool(wst["feasible"]),
        wake_deficit_ratio=float(np.mean(wst["deficit_ratio"])) if wst["feasible"] else np.nan,
        wake_width_m=float(np.mean(wst["width_m"])) if wst["feasible"] else np.nan,
        wake_drag_per_span_N_m=float(np.mean(wst["drag_per_span_N_m"])),
        wake_theta_w_m=float(np.mean(wst["theta_w_m"])),
        wake_momentum_residual_rel=float(wst["momentum_residual_rel"]),
        wake_M_max=float(wst["m"]),
        fallback_mean_flow=bool(any(st["fallback"] for st in states)),
    )


def _te_wall_scaled(fj, U, delta, tau, theta, regime_code, case, rho, nu, closures,
                    regime_routing: bool) -> tuple:
    """Return (wall_psd_scaled_for_Z_blades, model_id) for one strip/sector."""
    Z = float(case.Z)
    c_te = float(closures.C_te_force)
    if (not regime_routing) or int(regime_code) == 0:
        wall = float(np.asarray(goody(fj, U, delta, tau, nu, rho)).reshape(-1)[0])
        model = ("goody_zpg" if regime_routing else "goody_legacy_unrouted")
        return wall * Z * c_te ** 2, model
    if int(regime_code) == 1:  # turbulent_apg_attached
        wall = float(np.asarray(goody(fj, U, delta, tau, nu, rho)).reshape(-1)[0])
        return wall * Z * c_te ** 2, "goody_shape_apg_scenario_unvalidated"
    # transitional / laminar / separated: shear-layer pressure_shape scenario
    # proxy with Cp = C_te_force (already a pressure coefficient, no second
    # C_te_force^2 factor).  Explicitly unvalidated, regime-specific tag.
    ell = max(delta, 1e-4)
    wall = float(np.asarray(pressure_shape(fj, U, ell, c_te, rho)).reshape(-1)[0])
    code = int(regime_code)
    return wall * Z, "pressure_shape_proxy_" + REGIME_NAMES.get(code, "unknown") + "_unvalidated"


def broadband_source_csd(f, case, local: dict, closures, flags: dict | None = None) -> np.ndarray:
    """Assemble full broadband S_qq(f) [m^6/s^2/Hz] for all V7 source columns.

    Column order: tongue patches, TE patches, LE patches, then internal duct
    sources [filter, evaporator, heater branch, damper/bypass].
    Sector-resolved sources are occupation-weighted as average over sectors
    (1/n_sector; uniform limit equals the V6 representative-sector result).
    """
    flags = {} if flags is None else flags
    farr = np.atleast_1d(np.asarray(f, float))
    nf = len(farr)
    nt, nte, nle = len(case.tongue_areas), len(case.te_areas), len(case.le_areas)
    Ns = nt + nte + nle + 4
    S = np.zeros((nf, Ns, Ns), complex)
    rho = case.rho
    nu = case.mu / rho
    omega = 2.0 * np.pi * farr
    i0 = 0
    ite = nt
    ile = nt + nte
    iduct = nt + nte + nle
    patch_coh = bool(flags.get("patch_coherence", True))
    regime_routing = bool(flags.get("regime_routing", True))
    sector_resolved = bool(flags.get("sector_resolved_sources", True))

    # 1. Tongue broadband separation-wave proxy with finite-area coherent CSD
    if float(closures.C_tongue_sep) > 0:
        ell_t = max(2.0 * case.tongue_gap, 1e-4)
        if patch_coh:
            Lx = float(closures.tongue_coh_x_over_gap) * ell_t
            Lz = float(closures.tongue_coh_z_over_b2) * float(case.b2)
            for j, fj in enumerate(farr):
                psd_vec = _patches_pressure_shape(
                    np.array([fj]), local["Ut_tongue"], np.full(nt, ell_t),
                    float(closures.C_tongue_sep), rho)[0]
                C_F = coherent_patch_force_csd(
                    fj, case.tongue_centers, case.tongue_sides, psd_vec,
                    Lx, Lz, convective=False)
                S[j, i0:i0 + nt, i0:i0 + nt] = force_csd_to_q(
                    fj, C_F, rho, case.d_tongue)
        else:
            F_t = _patches_pressure_shape(
                farr, local["Ut_tongue"], np.full(nt, ell_t),
                float(closures.C_tongue_sep), rho)
            F_t *= np.asarray(case.tongue_areas, float)[None, :] ** 2
            qpsd_t = F_t / np.maximum((omega[:, None] * rho * case.d_tongue) ** 2, 1e-300)
            idx = np.arange(nt)
            S[:, i0 + idx, i0 + idx] = qpsd_t

    # 2. Trailing-edge wall pressure routed by BL regime + finite-area Corcos
    if sector_resolved and "sector_rel" in local:
        U_s = np.asarray(local["sector_rel"], float)
        delta_s = np.asarray(local["sector_delta_te"], float)
        tau_s = np.asarray(local["sector_tau_te"], float)
        theta_s = np.asarray(local["sector_theta_te"], float)
        reg_s = np.asarray(local["sector_regime_code"], int)
        U_s = np.repeat(U_s, nte // U_s.shape[1], axis=1)[:, :nte] if U_s.shape[1] != nte else U_s
    else:
        U_s = np.asarray(local["U_te"], float)[None, :]
        delta_s = np.asarray(local["delta_te"], float)[None, :]
        tau_s = np.asarray(local["tau_te"], float)[None, :]
        theta_s = np.asarray(local.get("theta_te", delta_s / 8.0), float)[None, :]
        # keep the physically computed single-sector regime state; do NOT
        # silently reset regimes to turbulent ZPG in this ablation branch
        if "sector_regime_code" in local:
            reg_s = np.asarray(local["sector_regime_code"], int)[:1, :nte]
            if reg_s.shape[1] != nte:
                reg_s = np.resize(reg_s, (1, nte))
        else:
            reg_s = np.zeros((1, nte), dtype=int)
    nsec = U_s.shape[0]
    # Model routing counts are not returned; caller diagnostics use local regimes.
    for j, fj in enumerate(farr):
        C_F_avg = np.zeros((nte, nte), complex)
        for s in range(nsec):
            wall_scaled = np.empty(nte)
            for k in range(nte):
                ws, _ = _te_wall_scaled(
                    fj, float(U_s[s, k]), float(delta_s[s, k]),
                    float(tau_s[s, k]), float(theta_s[s, k]),
                    int(reg_s[s, k]), case, rho, nu, closures, regime_routing)
                wall_scaled[k] = ws
            Uc = max(0.8 * float(np.mean(U_s[s])), 1e-3)
            if flags.get("corcos_area_integral", True):
                C_F = corcos_force_csd_integral(
                    fj, case.te_centers, case.te_sides, wall_scaled, Uc,
                    float(closures.corcos_alpha_x), float(closures.corcos_alpha_z), nq=6)
            else:
                C_F = corcos_force_csd(
                    fj, case.te_centers, case.te_areas, wall_scaled, Uc,
                    float(closures.corcos_alpha_x), float(closures.corcos_alpha_z))
            C_F_avg += C_F / nsec
        S[j, ite:ite + nte, ite:ite + nte] = force_csd_to_q(fj, C_F_avg, rho, case.d_te)

    # 3. Leading-edge inflow-turbulence gust proxy with coherent patches
    ell_le = float(closures.le_integral_scale_chord_ratio) * float(case.chord)
    CL_alpha = 2.0 * np.pi * float(closures.C_le_gust)
    le_areas = np.asarray(case.le_areas, float)
    if "sector_U_le" in local:
        U_le_s = np.asarray(local["sector_U_le"], float)
    else:
        U_le_s = np.asarray(local["U_le"], float)[None, :]
    nsec_le = U_le_s.shape[0]
    Lx_le = float(closures.le_coh_x_over_chord) * float(case.chord)
    Lz_le = float(closures.le_coh_z_over_b2) * float(case.b2)
    S_le_acc = np.zeros((nf, nle, nle), complex)
    S_le_diag_acc = np.zeros((nf, nle))
    for s in range(nsec_le):
        peq = np.zeros((nf, nle))
        for k in range(nle):
            U = float(U_le_s[s, k])
            if U > 0:
                Su = turbulence_velocity_psd(
                    farr, U, max(ell_le, 1e-4),
                    float(closures.le_turbulence_intensity))
                peq[:, k] = (0.5 * rho * U * CL_alpha) ** 2 * Su
        if patch_coh:
            Uc_le = max(0.8 * float(np.mean(U_le_s[s])), 1e-3)
            for j, fj in enumerate(farr):
                C_F = coherent_patch_force_csd(
                    fj, case.le_centers, case.le_sides, peq[j, :], Lx_le, Lz_le,
                    convective=bool(closures.le_convective_phase), Uc=Uc_le)
                S_le_acc[j] += force_csd_to_q(fj, C_F, rho, case.d_le) / nsec_le
        else:
            F_le = peq * le_areas[None, :] ** 2
            S_le_diag_acc += F_le / np.maximum((omega[:, None] * rho * case.d_le) ** 2, 1e-300) / nsec_le
    if patch_coh:
        S[:, ile:ile + nle, ile:ile + nle] = S_le_acc
    else:
        idx = np.arange(nle)
        S[:, ile + idx, ile + idx] = S_le_diag_acc

    # 4. Internal duct sources (pressure fluctuations with local available flow)
    def duct_psd(Uface: float, eps_porosity: float, area: float, ell: float,
                 Cp: float, sep: float) -> np.ndarray:
        if Uface <= 0 or Cp <= 0 or area <= 0 or sep <= 0:
            return np.zeros(nf)
        Uc_loc = Uface / max(eps_porosity, 1e-6)
        p = pressure_shape(farr, Uc_loc, max(ell, 1e-5), Cp, rho)
        F = p * area ** 2
        return F / np.maximum((omega * rho * sep) ** 2, 1e-300)

    S[:, iduct, iduct] = duct_psd(
        case.Q / max(case.core_filter.area_m2, 1e-9), case.core_filter.porosity,
        case.core_filter.area_m2, case.core_filter.gap, float(closures.C_filter),
        max(case.core_filter.length, 1e-3))
    S[:, iduct + 1, iduct + 1] = duct_psd(
        case.Q / max(case.core_evap.area_m2, 1e-9), case.core_evap.porosity,
        case.core_evap.area_m2, case.core_evap.gap, float(closures.C_evap),
        max(case.core_evap.length, 1e-3))
    if case.hot and case.Q_hot > 0:
        S[:, iduct + 2, iduct + 2] = duct_psd(
            case.Q_hot / max(case.core_heater.area_m2, 1e-9), case.core_heater.porosity,
            case.core_heater.area_m2, case.core_heater.gap, float(closures.C_heater),
            max(case.core_heater.length, 1e-3))
    if case.bypass and case.Q_bypass > 0:
        A_bp = float(np.prod(case.bp_wh))
        S[:, iduct + 3, iduct + 3] = duct_psd(
            case.Q_bypass / max(A_bp, 1e-9), 1.0, A_bp,
            max(0.02 * case.outlet_len, 1e-3), float(closures.C_damper),
            max(0.5 * case.outlet_len, 1e-3))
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
                    closures, flags: dict | None = None) -> np.ndarray:
    """Complex RMS wake/tongue forces per tongue patch [N] (V7 momentum model)."""
    flags = {} if flags is None else flags
    fj = order * case.N_rpm / 60.0
    if fj <= 0:
        return np.zeros(len(case.tongue_areas), complex)
    pitch = np.pi * case.D2 / case.Z
    legacy = bool(flags.get("legacy_v60_wake", False))
    wake_model = "legacy_cd" if legacy else str(getattr(closures, "wake_model", "momentum_gaussian_v2"))
    twosided = float(closures.wake_two_sided_theta_factor)
    wfactor = float(closures.wake_width_theta_factor)
    theta_t = local.get("theta_tongue", None)
    kw = {}
    if theta_t is not None and not legacy:
        kw = dict(theta_w=twosided * np.asarray(theta_t, float),
                  wake_width_m=wfactor * np.asarray(theta_t, float))
    return wake_tone(
        fj, int(order), int(case.Z), local["U_tongue"], local["Ut_tongue"],
        case.chord, local["delta_tongue"], case.tongue_gap, pitch,
        case.tongue_areas, case.rho, case.mu / case.rho,
        theta_blade=blade_theta, loads=blade_load,
        Cload=float(closures.C_load_tongue),
        Cp_potential=float(closures.C_potential),
        response_length=2.0 * case.tongue_radius,
        wake_model=wake_model,
        width_theta_factor=wfactor, two_sided_theta_factor=twosided,
        eddy_nu_factor=float(closures.wake_eddy_nu_factor), **kw)
