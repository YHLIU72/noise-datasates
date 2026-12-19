"""Focused V7 numerical/analytic unit tests (no dataset required)."""
from __future__ import annotations

import numpy as np
import pytest

from src.v70.configs import (
    F_DETERMINISTIC_MAX_HZ, F_STATISTICAL_MAX_HZ, LAYOUT,
    VALIDITY_DETERMINISTIC, VALIDITY_STATISTICAL, VALIDITY_UNRESOLVED_HF,
)
from src.v70.kernel import (
    Room, duct_Y, mode_list, passive, differential_R, corcos_line_integral,
    corcos_force_csd_integral, force_csd_to_q, herm, surface_radiation,
    quad_rect, panel_modes, PREF, level,
)
from src.v70.acoustics.modal_duct import DuctNetworkTemplate, ScalarDuctNetwork
from src.v70.measurement.metrics import (
    VirtualInstrument, virtual_measurement, spectral_metrics_fast,
    iec26_band_levels, validity_mask_for_run, bpf_local_score,
)
from src.v70.aero.passage import strip_loss_from_endwalls
from src.v70.kernel import parallel_strips


def test_passivity_and_parallel_strips_uniform():
    good = np.array([[2.0, 0.3j], [-0.3j, 1.0]])
    passive(good, "good")
    with pytest.raises(ValueError):
        passive(np.array([[1.0, 0.0], [0.0, -0.1]]), "bad")
    Q = 0.25
    A = np.array([0.02, 0.03, 0.05])
    K = strip_loss_from_endwalls(0.1, 0.05, 3, Cwall=0.0)
    assert np.allclose(K, 1.0)
    u, dp = parallel_strips(Q, A, K, 1.2)
    assert np.allclose(u, Q / A.sum())
    assert np.isclose(dp, 0.6 * (Q / A.sum()) ** 2)


def test_room_modes_reciprocity_and_projection():
    room = Room((0.40, 0.30, 0.25), f_modes=F_DETERMINISTIC_MAX_HZ,
                c=343.0, rho=1.2, zeta=LAYOUT.cavity_damping_zeta,
                zeta0=LAYOUT.cavity_zero_zeta)
    modes, fn = room._basis_cached()
    fn_ref = 343.0 / 2.0 * np.linalg.norm(
        modes / np.array([0.40, 0.30, 0.25])[None, :], axis=1)
    assert np.max(np.abs(fn - fn_ref)) < 1e-10
    pts = np.array([[0.05, 0.07, 0.09], [0.20, 0.10, 0.12], [0.33, 0.22, 0.20]])
    phi = room.phi(pts).T
    G = room.green(np.array([100.0, 800.0, 2000.0]), phi, phi)
    assert np.max(np.abs(G - G.swapaxes(1, 2))) < 1e-12 * np.max(np.abs(G))
    w0 = room.weights(np.array([10.0]))[0, 0]
    V = 0.40 * 0.30 * 0.25
    wref = -1j * 1.2 * 343.0 ** 2 / (V * 2 * np.pi * 10.0 *
                                     (1 - 1j * LAYOUT.cavity_zero_zeta))
    assert abs(w0 - wref) / abs(wref) < 1e-12
    from src.v70.kernel import face
    _, _, _, q = face(room, 0, False, (0.15, 0.10), np.array([[0, 0]]))
    i0 = np.where((modes[:, 0] == 0) & (modes[:, 1] == 0) & (modes[:, 2] == 0))[0][0]
    assert abs(q[i0, 0] - 1.0) < 1e-12


def test_duct_plane_wave_and_template_vs_scalar():
    wh = (0.15, 0.10)
    L = 0.4
    f0 = 800.0
    rho, c, loss = 1.2, 343.0, 0.02
    Y = duct_Y(np.array([f0]), wh, np.array([[0, 0]]), L, rho, c, loss=loss)[0]
    w = 2 * np.pi * f0
    K = rho * c * c / (1 - 1j * loss) ** 2
    kz = np.sqrt(w * w * rho / K + 0j)
    if kz.imag > 0:
        kz = -kz
    gamma = 1j * kz
    yc = wh[0] * wh[1] * kz / (rho * w)
    Yref = np.array([[yc / np.tanh(gamma * L), -yc / np.sinh(gamma * L)],
                     [-yc / np.sinh(gamma * L), yc / np.tanh(gamma * L)]])
    assert np.max(np.abs(Y - Yref)) < 1e-10 * np.max(np.abs(Yref))
    # cutoff mode included & passive
    whc = (0.60, 0.50)
    mnc = mode_list(whc, 1200.0, c, 1.0)
    assert len(mnc) > 1
    Yc = duct_Y(np.array([100.0]), whc, np.array(mnc), 0.2, rho, c, loss=loss)[0]
    assert np.all(np.isfinite(Yc)) and passive(Yc, "cutoff") >= 0
    # template vs scalar reference on a small network with source vector
    sections = {"r": (0.15, 0.10), "m": (0.15, 0.10), "n": (0.15, 0.10)}
    fmax = 2000.0
    t = DuctNetworkTemplate(sections, fmax, c, margin=1.0, loss=loss)
    t.add_duct("r", "m", sections["r"], 0.30, rho, c, loss=loss)
    t.add_resistance("m", "n", sections["n"], 5.0e5)
    nm = len(t.mn["n"])
    Z = np.diag([2e6 + 1e6j, 3e6 + 5e5j, 4e6 + 2e6j][:nm])
    h = np.array([1.0, 0.2, 0.05][:nm], complex)
    t.terminate("n", lambda f: (np.broadcast_to(Z[None], (len(f), nm, nm)),
                                np.broadcast_to(h[None], (len(f), nm))))
    B = np.zeros((t.n, 1), complex)
    B[t.ix["m"][0], 0] = -0.7
    B[t.ix["n"][0], 0] = 0.4
    fi = 900.0
    ot = t.evaluate(np.array([fi]), B=B, root="r")
    s = ScalarDuctNetwork(sections, fmax, c)
    s.duct("r", "m", sections["r"], 0.30, fi, rho, c, loss=loss)
    s.resistance("m", "n", sections["n"], 5.0e5)
    s.terminate("n", Z, h)
    Ys, hs, Js, hss, Xs, Ws = s.reduce("r", B=B)
    assert np.max(np.abs(ot["Y"][0] - Ys)) < 1e-8
    assert np.max(np.abs(ot["h"][0] - hs)) < 1e-8
    assert np.max(np.abs(ot["J"][0] - Js)) < 1e-8
    assert np.max(np.abs(ot["hs"][0] - hss)) < 1e-8
    assert np.max(np.abs(ot["X"][0] - Xs)) < 1e-8
    assert np.max(np.abs(ot["W"][0] - Ws)) < 1e-8


def test_differential_resistance_quadratic():
    a, b, Q = 8000.0, 52000.0, 0.08
    r = differential_R(lambda q: a * q + b * q * q, Q)
    assert abs(r - (a + 2 * b * Q)) / (a + 2 * b * Q) < 1e-6
    assert abs(differential_R(lambda q: 3.0 * q + 1.0 * q * q, 0.0) - 3.0) < 1e-3


def test_corcos_csd_analytic_hermitian_psd():
    f = 800.0
    Uc = 20.0
    k = 2 * np.pi * f / Uc
    p = 0.1 * k
    q = p + 1j * k
    L = 0.1
    exact = 2 * np.real((q * L - 1 + np.exp(-q * L)) / (q * q))
    got = corcos_line_integral(np.array([0.0]), np.array([L]), k, 0.1, True)[0, 0]
    assert abs(got - exact) / abs(exact) < 1e-10
    centers = np.array([[0.2, 0.1, 0.10], [0.2, 0.1, 0.14], [0.2, 0.1, 0.18]])
    sides = np.tile([0.2, 0.03], (3, 1))
    C = corcos_force_csd_integral(2000.0, centers, sides, 2e-4 * np.ones(3), Uc)
    assert np.max(np.abs(C - C.conj().T)) < 1e-12 * np.max(np.abs(C))
    assert np.linalg.eigvalsh(herm(C))[0] >= -1e-9 * np.max(np.abs(C))
    sq = force_csd_to_q(2000.0, C, 1.2, 1e-3)
    assert np.linalg.eigvalsh(herm(sq))[0] >= -1e-8 * np.max(np.abs(sq))


def test_panel_modes_and_radiation_limits():
    mn, wn, mass, D = panel_modes((0.5, 0.4), 0.002, 2.5e9, 1150.0, 0.35, n_mode=3)
    wr = np.sqrt(D / (1150.0 * 0.002)) * np.sum(
        (np.pi * mn / np.array([0.5, 0.4])) ** 2, axis=1)
    assert np.max(np.abs(wn - wr) / wr) < 1e-12
    xy, wt = quad_rect(0.04, 0.04, 4)
    pts = np.column_stack([xy, np.zeros(len(xy))])
    shape = np.ones(len(xy))
    f = np.array([30.0, 300.0])
    _, h1 = surface_radiation(f, pts, wt, shape, np.array([0., 0., 0.5]), 1.2, 343.0)
    _, h2 = surface_radiation(f, pts, wt, shape, np.array([0., 0., 1.0]), 1.2, 343.0)
    w = 2 * np.pi * 30.0
    k = w / 343.0
    href = 1j * 1.2 * w / (2 * np.pi * 0.5) * np.exp(-1j * k * 0.5)
    assert abs(h1[0, 0] - href) / abs(href) < 0.01
    assert np.allclose(np.abs(h2[:, 0] / h1[:, 0]), 0.5, atol=0.01)


def test_welch_metrics_iec26_and_mask():
    f_calc = np.arange(16.0, 22500.0 + 1e-9, 4.0)
    vi = VirtualInstrument(f_calc, 4.0, {"mic_incidence_deg": 0.0, "bg_dBA": -200.0})
    vi.bg_psd[:] = 0.0
    vi.self_psd[:] = 0.0
    vi.mic_gain_db[:] = 0.0
    p_tone = 0.02
    rec = virtual_measurement(
        f_calc, np.zeros_like(f_calc),
        [dict(order_k=10, f_Hz=1000.0, p_rms=p_tone, labels=["T"])],
        vi, 0.0, 1500.0, 11, "unit_tone", rpm_sd=0.0, fs=51200.0,
        duration_s=20.0, df=4.0)
    P = rec["P_obs_calc"]
    assert abs(level(float(P.sum())) - level(p_tone ** 2)) < 0.3
    f_out = f_calc[(f_calc >= 20.0) & (f_calc <= 20000.0)]
    P_out = P[(f_calc >= 20.0) & (f_calc <= 20000.0)]
    row = spectral_metrics_fast(f_out, P_out, f_calc, P, df=4.0,
                                rpm_obs=1500.0, Z=38)
    assert abs(row["OASPL_dB"] - level(float(P_out.sum()))) < 1e-3
    assert len([k for k in row if k.startswith("TO_IEC_")]) == 26
    # mask band bits
    m = validity_mask_for_run(f_out, separation_unresolved=True,
                              energy_ok=True, interpolated_det=True,
                              model_form_unvalidated=True)
    assert np.all((m[f_out <= F_DETERMINISTIC_MAX_HZ] & 7) == VALIDITY_DETERMINISTIC)
    st = (f_out > F_DETERMINISTIC_MAX_HZ) & (f_out <= F_STATISTICAL_MAX_HZ)
    assert np.all((m[st] & 7) == VALIDITY_STATISTICAL)
    hf = f_out > F_STATISTICAL_MAX_HZ
    assert np.all((m[hf] & 7) == VALIDITY_UNRESOLVED_HF)
    assert np.all((m & 64) != 0)
    # local score on a pure tone bin should be positive
    fb = 38 * 1500.0 / 60.0
    sc = bpf_local_score(f_out, P_out, fb, 25.0, 4.0)
    assert np.isfinite(sc["local_score_dB"])


# ---------------------------------------------------------------------------
# V7 review-fix unit tests
# ---------------------------------------------------------------------------
def test_v7_pressure_psd_conjugation_rank_one_and_random_hermitian():
    from src.v70.kernel import pressure_psd
    H = np.array([[1.0 + 0.0j, 1.0j]])
    q = np.array([1.0 + 0.0j, 1.0j])
    S = np.outer(q, q.conj())[None, :, :]
    assert float(pressure_psd(H, S)[0]) < 1e-24
    legacy = np.einsum("fi,fij,fj->f", H.conj(), S, H).real
    assert np.isclose(legacy[0], 4.0)
    # random complex Hermitian PSD CSD: corrected equals explicit sum, differs from legacy
    rng = np.random.default_rng(7)
    n = 5
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    S = (A @ A.conj().T)[None]
    H = (rng.normal(size=n) + 1j * rng.normal(size=n))[None]
    p = pressure_psd(H, S)[0]
    direct = np.einsum("i,ij,j->", H[0], S[0], H[0].conj()).real
    assert np.isclose(p, direct, rtol=1e-12)
    wrong = np.einsum("fi,fij,fj->f", H.conj(), S, H).real[0]
    assert abs(wrong - p) > 1e-3 * p
    S_nonherm = S.copy()
    S_nonherm[0, 0, 1] += 1e-3
    with pytest.raises(ValueError, match="non-Hermitian"):
        pressure_psd(H, S_nonherm)
    with pytest.raises(ValueError, match="non-PSD"):
        pressure_psd(H, -S)


def test_v7_wake_momentum_closure_and_guard():
    from src.v70.kernel import wake_state, wake_tone
    Ue, delta, gap = 5.5, 1.6e-3, 9.8e-3
    rho, nu = 1.2, 1.5e-5
    w = wake_state(Ue, delta, gap, rho, nu)
    assert w["feasible"]
    assert float(w["momentum_residual_rel"]) < 1e-10
    assert np.all(float(w["m"]) < 1.0 / (2.0 * np.sqrt(2.0)))
    assert np.all(float(w["width_m"]) > 4.0 * delta / 8.0)
    assert np.all((float(w["deficit_ratio"]) > 0) & (float(w["deficit_ratio"]) < 1.0))
    # drag per span from total two-sided momentum thickness theta_w = delta/4
    assert np.isclose(float(w["drag_per_span_N_m"]), rho * Ue ** 2 * delta / 4.0)
    # infeasible branch must raise and never clip/widen arbitrarily
    bad = wake_state(Ue, delta, gap, rho, nu, theta_w=40.0 * delta)
    assert not bad["feasible"] and np.isnan(bad["deficit_ratio"])
    with pytest.raises(ValueError, match="attached Gaussian branch infeasible"):
        wake_tone(1000.0, 20, 38, Ue, 0.7 * Ue, 0.025, delta, gap,
                  np.pi * 0.16 / 38, np.full(6, 2e-4), rho, nu,
                  theta_w=40.0 * delta, wake_width_m=0.5 * delta)


def test_v7_coherent_patch_refinement_invariance_and_psd():
    from src.v70.kernel import coherent_patch_force_csd
    Lx, Lz = 0.10, 0.06

    def patches(nx, nz):
        dx, dz = Lx / nx, Lz / nz
        cen, sid = [], []
        for ix in range(nx):
            for iz in range(nz):
                cen.append([(ix + 0.5) * dx, 0.0, (iz + 0.5) * dz])
                sid.append([dx, dz])
        return np.asarray(cen), np.asarray(sid)

    for conv in (False, True):
        totals = []
        for nx, nz, n in ((1, 1, 1), (2, 2, 4), (4, 4, 16), (8, 8, 64)):
            cen, sid = patches(nx, nz)
            C = coherent_patch_force_csd(1000.0, cen, sid, np.ones(n), 0.08, 0.04,
                                         convective=conv, Uc=20.0)
            assert np.max(np.abs(C - C.conj().T)) < 1e-10 * np.max(np.abs(C))
            assert np.linalg.eigvalsh(C)[0] >= -1e-9 * np.max(np.abs(C))
            totals.append(float(np.sum(C).real))
        assert np.allclose(totals, totals[0], rtol=1e-10)
    # incoherent diagonal sum would shrink with refinement; coherent total stays fixed
    cen, sid = patches(4, 4)
    C = coherent_patch_force_csd(1000.0, cen, sid, np.ones(16), 0.08, 0.04)
    assert float(np.sum(C).real) > 5.0 * float(np.trace(C).real)


def test_v7_regime_routing_thresholds():
    from src.v70.aero.passage import classify_bl_regime, REGIME_CODES
    from src.v70.configs import V70Closures
    cl = V70Closures()
    Re_x = np.array([1e4, 1e4, 1e4, 1e4, 1e4])
    Re_theta = np.array([800.0, 800.0, 300.0, 100.0, 800.0])
    beta = np.array([0.0, 1.5, 1.0, 0.1, 4.0])
    codes = classify_bl_regime(Re_x, Re_theta, beta, cl)
    assert list(codes) == [REGIME_CODES["turbulent_zpg"],
                           REGIME_CODES["turbulent_apg_attached"],
                           REGIME_CODES["transitional"],
                           REGIME_CODES["laminar_attached"],
                           REGIME_CODES["separated_unresolved"]]


def test_v7_energy_audit_sea_and_modal_screen():
    from src.v70.kernel import power_audit, sea_band_energy, modal_overlap_screen
    ok = power_audit(1.0, 0.2, 0.8, 10.0)
    assert ok["status"] == "PASS" and abs(ok["residual_W"]) < 1e-14
    assert power_audit(1.0, 0.2, 0.5, 10.0)["status"] == "FAIL"
    assert power_audit(None, 0.2, 0.8, 10.0)["status"] == "UNKNOWN"
    assert power_audit(1.0, 0.2, 0.8, 0.5)["status"] == "FAIL"
    E = sea_band_energy(1000.0, [1.0, 0.0], [0.1, 0.05],
                        [[0.0, 0.02], [0.01, 0.0]], modal_density=[1.0, 2.0])
    assert np.all(E >= 0) and np.all(np.isfinite(E))
    with pytest.raises(ValueError, match="reciprocity"):
        sea_band_energy(1000.0, [1.0, 0.0], [0.1, 0.05],
                        [[0.0, 0.02], [0.005, 0.0]], modal_density=[1.0, 2.0])
    s_lo = modal_overlap_screen(100.0, np.linspace(50.0, 5000.0, 200), 0.06)
    s_hi = modal_overlap_screen(10000.0, np.linspace(50.0, 10000.0, 2000), 0.06)
    assert s_lo["sea_candidate"] is False
    assert s_hi["sea_candidate"] is True


def test_v7_geometry_contract_and_prior_labels():
    from src.v70.geometry import load_platform_graph, validate_platform_graph
    g = load_platform_graph()
    out = validate_platform_graph(g)
    assert out["status"] == "SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION"
    assert out["nodes"] == 3 and out["ports"] == 4 and out["edges"] == 2
    assert g["cad_fluid_domain"] == "unresolved"
    assert all(x["status"] == "reference_prior"
               for x in g["nodes"] + g["ports"] + g["edges"])
    import copy
    bad = copy.deepcopy(g)
    bad["edges"][0]["to_port"] = bad["edges"][1]["to_port"]
    with pytest.raises(ValueError):
        validate_platform_graph(bad)
