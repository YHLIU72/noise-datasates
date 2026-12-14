"""V6 coupled multiport acoustics, distributed sources and expected spectra.

Everything is assembled on one global coordinate frame from GeometryGraph.
The model retains:
  * finite-area cavity port projections and analytic modal Green matrices,
  * multi-modal duct nodes with section projections / Schur reduction,
  * internal duct source injection and direct source-to-mic propagation,
  * differential core resistance (Scheme A: ideal inertance/compliance + dP/dQ),
  * two-way simply-supported panel feedback and baffled mouth/panel radiation,
  * finite-patch Corcos integration and distributed wake finite dipoles.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from types import SimpleNamespace
import hashlib
import json
import numpy as np

from .. import configs as C
from ..kernel import (
    Room, face, projection, dipole_projection, panel_surface, surface_radiation,
    quad_rect, rect_modes, mode_list, force_to_q, force_csd_to_q, passive, herm,
    microphone_psd, source_power, bin_weights, line_bins,
)
DF_V51 = C.DF_V51
from ..geometry.graph import wh_area, validate_geometry_graph
from ..acoustics.core import core_differential_state
from ..acoustics.modal_duct import DuctNetworkTemplate
from ..unsteady.sources import (
    broadband_source_csd, broadband_source_proxy_psd, wake_tone_force,
)
from ..structure.coupled_panel import (
    panel_geometry, rotor_force_to_panel_pressure, commutation_force_phasor,
    imbalance_force_phasor,
)


def max_wh(*whs) -> tuple[float, float]:
    arr = np.max(np.asarray(whs, float), axis=0)
    return (float(arr[0]), float(arr[1]))


@dataclass
class CoreAcoustic:
    wh: tuple
    length: float
    gap: float
    porosity: float
    R: float
    area_m2: float
    dp_Pa: float
    branch_Q_m3s: float
    R_steady: float = 0.0


@dataclass
class V60Case:
    design_id: str
    cond_id: int
    dims: tuple
    inlet_wh: tuple
    inlet_mouth_wh: tuple
    outlet_wh: tuple
    outlet_mouth_wh: tuple
    core_filter: CoreAcoustic
    core_evap: CoreAcoustic
    core_heater: CoreAcoustic
    hot: bool
    bypass: bool
    blend: float
    hot_fraction: float
    Q: float
    Q_hot: float
    Q_bypass: float
    N_rpm: float
    shaft_W: float
    inlet_len: float
    inlet_mouth_len: float
    outlet_len: float
    outlet_mouth_len: float
    x_in_mouth: float
    x_out_mouth: float
    hot_wh: tuple
    bp_wh: tuple
    rho: float
    c: float
    mu: float
    panel_wh: tuple
    panel_t: float
    panel_E: float
    panel_rhos: float
    panel_nu: float
    panel_zeta: float
    panel_rib_factor: float
    panel_mount_rel: float
    panel_n_modes_per_axis: int
    mic: np.ndarray
    tongue_centers: np.ndarray
    tongue_normals: np.ndarray
    tongue_areas: np.ndarray
    tongue_sides: np.ndarray
    te_centers: np.ndarray
    te_normals: np.ndarray
    te_areas: np.ndarray
    te_sides: np.ndarray
    le_centers: np.ndarray
    le_normals: np.ndarray
    le_areas: np.ndarray
    le_sides: np.ndarray
    d_tongue: float
    d_te: float
    d_le: float
    D2: float
    b2: float
    chord: float
    A2: float
    beta2_deg: float
    Z: int
    tongue_gap: float
    tongue_radius: float
    blade_theta: np.ndarray | None = None
    blade_load: np.ndarray | None = None
    imbalance: dict | None = None
    assembly: dict | None = None
    aero_source_flags: dict = field(default_factory=dict)
    geometry_hash: str = ""
    condition_key: str = ""
    use_radial_endwalls: bool = True


def build_case(d_act: dict, cond: dict, geom, volute, flow, op, env: dict,
               graph, blade_array_state: dict | None, imbalance: dict | None,
               assembly: dict | None, failures: list[str] | None = None,
               mic_offset_m: float = 0.0) -> V60Case:
    """Construct the V6 acoustic case from V51 geometry/flow/op and GeometryGraph."""
    failures = [] if failures is None else failures
    ok_g, fails = validate_geometry_graph(graph)
    if not ok_g:
        raise ValueError("geometry graph invalid: " + "; ".join(fails))
    rho, c, mu = env["rho"], env["c"], env["mu"]
    Q = float(op.Q_m3s)
    blend = float(flow.blend)
    hot = blend > 0.02
    bypass = blend < 0.98
    hf = float(op.hot_fraction)
    Q_hot = Q * hf if hot else 0.0
    Q_bypass = Q * (1.0 - hf) if bypass else 0.0
    if hot and Q_hot <= 0:
        failures.append("hot branch active but Q_hot<=0")
    if bypass and Q_bypass < 0:
        failures.append("negative bypass flow")

    def mk_core(core_geom, Q_branch):
        Qeval = max(float(Q_branch), 1e-6)
        st = core_differential_state(core_geom, Qeval, rho, mu)
        gap = max(float(core_geom.fin_pitch_m - core_geom.fin_thk_m), 1e-6)
        return CoreAcoustic(
            wh=wh_area(core_geom.area_m2), length=float(core_geom.thickness_m),
            gap=gap, porosity=float(core_geom.open_area_ratio),
            R=float(st["R_ac_Pa_s_m3"]), area_m2=float(core_geom.area_m2),
            dp_Pa=float(st["dp_Pa"]), branch_Q_m3s=float(Q_branch),
            R_steady=float(st["R_steady_Pa_s_m3"]) if np.isfinite(st["R_steady_Pa_s_m3"]) else 0.0)

    core_f = mk_core(flow.filter, Q)
    core_e = mk_core(flow.evap, Q)
    core_h = mk_core(flow.heater, Q_hot if hot else Q * 0.01)

    # Section areas from geometry graph (same layout hypothesis).
    in_wh = tuple(graph.ports["inlet"]["wh_m"])
    out_wh = tuple(graph.ports["outlet"]["wh_m"])
    in_m_wh = tuple(graph.mouths["inlet"]["wh_m"])
    out_m_wh = tuple(graph.mouths["outlet"]["wh_m"])
    hot_wh = tuple(graph.duct_network["node_sections_m"]["hot"])
    bp_wh = tuple(graph.duct_network["node_sections_m"]["bypass"])
    # keep section areas exactly consistent with graph
    # (for inactive branch wh_area uses the other branch's opening)
    Lx, Ly, Lz = map(float, graph.cavity["dims_m"])
    mic = np.asarray(graph.microphone["position_m"], float).copy()
    if mic_offset_m:
        m_out = np.asarray(graph.mouths["outlet"]["center"], float)
        v = mic - m_out
        mic = mic + v / max(np.linalg.norm(v), 1e-9) * float(mic_offset_m)
        if np.linalg.norm(mic - m_out) < 0.05:
            raise ValueError("microphone too close after session offset")

    def pts(key):
        return np.asarray(graph.source_supports[key]["centers_m"], float)

    def nrm(key, n):
        a = np.asarray(graph.source_supports[key]["normals"], float)
        return a / np.linalg.norm(a, axis=1, keepdims=True)

    def ar(key):
        return np.asarray(graph.source_supports[key]["areas_m2"], float)

    def sd(key):
        return np.asarray(graph.source_supports[key]["sides_m"], float)

    pan = graph.panel
    return V60Case(
        design_id=str(d_act["design_id"]), cond_id=int(cond["cond_id"]),
        dims=(Lx, Ly, Lz), inlet_wh=in_wh, inlet_mouth_wh=in_m_wh,
        outlet_wh=out_wh, outlet_mouth_wh=out_m_wh,
        core_filter=core_f, core_evap=core_e, core_heater=core_h,
        hot=hot, bypass=bypass, blend=blend, hot_fraction=hf,
        Q=Q, Q_hot=Q_hot, Q_bypass=Q_bypass, N_rpm=float(op.N_rpm),
        shaft_W=float(op.P_shaft_W),
        inlet_len=float(flow.inlet_length_m),
        inlet_mouth_len=float(flow.inlet_mouth_length_m),
        outlet_len=float(flow.outlet_length_m),
        outlet_mouth_len=float(flow.outlet_mouth_length_m),
        x_in_mouth=float(graph.mouths["inlet"]["x_m"]),
        x_out_mouth=float(graph.mouths["outlet"]["x_m"]),
        hot_wh=hot_wh, bp_wh=bp_wh, rho=float(rho), c=float(c), mu=float(mu),
        panel_wh=tuple(pan["wh_m"]), panel_t=float(pan["thickness_m"]),
        panel_E=float(pan["E_Pa"]), panel_rhos=float(pan["rho_kg_m3"]),
        panel_nu=float(pan["nu"]), panel_zeta=float(pan["zeta"]),
        panel_rib_factor=float(pan["rib_factor"]),
        panel_mount_rel=float(pan["mount_stiffness_rel"]),
        panel_n_modes_per_axis=int(C.LAYOUT.panel_n_modes_per_axis),
        mic=mic,
        tongue_centers=pts("tongue"), tongue_normals=nrm("tongue", 0),
        tongue_areas=ar("tongue"), tongue_sides=sd("tongue"),
        te_centers=pts("trailing_edge"), te_normals=nrm("trailing_edge", 0),
        te_areas=ar("trailing_edge"), te_sides=sd("trailing_edge"),
        le_centers=pts("leading_edge"), le_normals=nrm("leading_edge", 0),
        le_areas=ar("leading_edge"), le_sides=sd("leading_edge"),
        d_tongue=float(graph.source_supports["tongue"]["dipole_separation_m"]),
        d_te=float(graph.source_supports["trailing_edge"]["dipole_separation_m"]),
        d_le=float(graph.source_supports["leading_edge"]["dipole_separation_m"]),
        D2=float(geom.D2_m), b2=float(geom.b2_m), chord=float(geom.chord_m),
        A2=float(geom.A2_m2), beta2_deg=float(geom.beta2_deg), Z=int(geom.Z),
        tongue_gap=float(volute.gap_m), tongue_radius=float(volute.tongue_radius_m),
        blade_theta=(None if blade_array_state is None else
                     np.asarray(blade_array_state["theta_rad"], float)),
        blade_load=(None if blade_array_state is None else
                    np.asarray(blade_array_state["relative_load"], float)),
        imbalance=imbalance, assembly=assembly,
        aero_source_flags=dict(
            collector_mode=getattr(op, "collector_mode_overall", "unknown"),
            collector_fallback_reason=getattr(op, "fallback_reason", None),
            collector_cv=float(op.collector.get("nonuniformity_cv", 0.0))
            if isinstance(op.collector, dict) else 0.0,
            stall_cell_flag=bool(op.collector.get("stall_cell_flag", False))
            if isinstance(op.collector, dict) else False,
            head_reference=getattr(op, "head_reference", "")),
        geometry_hash=graph.geometry_hash, condition_key=graph.condition_key,
        use_radial_endwalls=bool(C.DEFAULT_FLAGS["radial_strip_endwalls"]),
    )


class AcousticModel:
    """Precomputed cavity/duct/panel/source geometry for one V60Case."""

    def __init__(self, case: V60Case, closures=None, flags: dict | None = None):
        self.case = case
        self.closures = C.CLOSURES if closures is None else closures
        self.flags = dict(C.DEFAULT_FLAGS)
        if flags:
            self.flags.update(flags)
        self.room = Room(case.dims, f_modes=C.F_DETERMINISTIC_MAX_HZ * C.CAVITY_MODE_MARGIN,
                         c=case.c, rho=case.rho,
                         zeta=C.LAYOUT.cavity_damping_zeta,
                         zeta0=C.LAYOUT.cavity_zero_zeta)
        self.duct_fmax = C.F_DETERMINISTIC_MAX_HZ * C.DUCT_MODE_MARGIN
        self._build_networks()
        self._build_cavity_ports()
        self._build_cavity_sources()
        self._build_source_maps()

    # ---------------- network construction -----------------
    def _mouth_term(self, x_m: float, wh, mn):
        case = self.case
        L = np.asarray(case.dims, float)
        wh = np.asarray(wh, float)
        fmax = self.duct_fmax
        nbase = int(C.LAYOUT.mouth_quad_base)
        max_mode = max(int(np.max(np.asarray(mn))) if len(mn) else 0, 1)
        nq = max(nbase, 2 + int(np.ceil(2.0 * fmax * float(np.max(wh)) / case.c)),
                 2 + 2 * max_mode)
        xy, wt = quad_rect(float(wh[0]), float(wh[1]), nq)
        pts = np.empty((len(xy), 3))
        pts[:, 0] = x_m
        pts[:, 1:] = xy + (L[1:] - wh) / 2.0
        shape = rect_modes(xy, (float(wh[0]), float(wh[1])), mn)

        def zh(f_arr):
            return surface_radiation(f_arr, pts, wt, shape, case.mic,
                                     case.rho, case.c)
        return zh

    def _build_networks(self):
        case = self.case
        rho, c = case.rho, case.c
        I = case.inlet_wh
        F = case.core_filter.wh
        IM = case.inlet_mouth_wh
        O = case.outlet_wh
        E = case.core_evap.wh
        OM = case.outlet_mouth_wh
        T = case.core_heater.wh
        hot_wh, bp_wh = case.hot_wh, case.bp_wh
        hot, bypass = case.hot, case.bypass
        fmax = self.duct_fmax

        # ---- inlet network ----
        n1 = {"r": I, "a": max_wh(I, F), "a__b__core_mid": F,
              "b": max_wh(I, F), "c": max_wh(I, IM), "m": IM}
        ti = DuctNetworkTemplate(n1, fmax, c, margin=1.0)
        ti.add_duct("r", "a", I, case.inlet_len * 0.65, rho, c, loss=0.02)
        ti.add_duct("a", "a__b__core_mid", F, case.core_filter.length, rho, c,
                    loss=1e-5, rho_eff=rho / case.core_filter.porosity,
                    K_eff=rho * c * c / case.core_filter.porosity /
                    (1.0 - 1j * 1e-5) ** 2)
        ti.add_resistance("a__b__core_mid", "b", F, case.core_filter.R)
        ti.add_duct("b", "c", I, case.inlet_len * 0.35, rho, c, loss=0.02)
        ti.add_duct("c", "m", IM, case.inlet_mouth_len, rho, c, loss=0.02)
        ti.terminate("m", self._mouth_term(case.x_in_mouth, IM, ti.mn["m"]))
        self.t_in = ti
        self.B_in = np.zeros((ti.n, 1), complex)
        self.B_in[ti.ix["a"][0], 0] = 1.0
        self.B_in[ti.ix["b"][0], 0] = -1.0
        self.D_in = np.zeros(ti.n, complex)
        self.D_in[ti.ix["a"][0]] = 1.0
        self.D_in[ti.ix["b"][0]] = -1.0

        # ---- outlet network ----
        n2 = {"r": O, "a": max_wh(O, E), "a__b__core_mid": E,
              "b": max_wh(O, E),
              "split": max_wh(O, hot_wh, bp_wh),
              "join": max_wh(O, hot_wh, bp_wh),
              "c": max_wh(O, OM), "m": OM}
        if hot:
            n2.update({"h1": max_wh(hot_wh, T), "h1__h2__core_mid": T,
                       "h2": max_wh(hot_wh, T)})
        to = DuctNetworkTemplate(n2, fmax, c, margin=1.0)
        to.add_duct("r", "a", O, case.outlet_len * 0.25, rho, c)
        to.add_duct("a", "a__b__core_mid", E, case.core_evap.length, rho, c,
                    loss=1e-5, rho_eff=rho / case.core_evap.porosity,
                    K_eff=rho * c * c / case.core_evap.porosity /
                    (1.0 - 1j * 1e-5) ** 2)
        to.add_resistance("a__b__core_mid", "b", E, case.core_evap.R)
        to.add_duct("b", "split", O, case.outlet_len * 0.15, rho, c)
        if bypass:
            to.add_duct("split", "join", bp_wh, case.outlet_len * 0.5, rho, c)
        if hot:
            to.add_duct("split", "h1", hot_wh, case.outlet_len * 0.25, rho, c)
            to.add_duct("h1", "h1__h2__core_mid", T, case.core_heater.length, rho, c,
                        loss=1e-5, rho_eff=rho / case.core_heater.porosity,
                        K_eff=rho * c * c / case.core_heater.porosity /
                        (1.0 - 1j * 1e-5) ** 2)
            to.add_resistance("h1__h2__core_mid", "h2", T, case.core_heater.R)
            to.add_duct("h2", "join", hot_wh, case.outlet_len * 0.25, rho, c)
        to.add_duct("join", "c", O, case.outlet_len * 0.10, rho, c)
        to.add_duct("c", "m", OM, case.outlet_mouth_len, rho, c)
        to.terminate("m", self._mouth_term(case.x_out_mouth, OM, to.mn["m"]))
        self.t_out = to
        # internal source columns order: [filter(inlet), evap, heater, damper]
        self.B_out = np.zeros((to.n, 3), complex)
        self.D_out = np.zeros((to.n, 3), complex)
        # evap col 0
        self.B_out[to.ix["a"][0], 0] = 1.0
        self.B_out[to.ix["b"][0], 0] = -1.0
        self.D_out[to.ix["a"][0], 0] = 1.0
        self.D_out[to.ix["b"][0], 0] = -1.0
        if hot:
            self.B_out[to.ix["h1"][0], 1] = 1.0
            self.B_out[to.ix["h2"][0], 1] = -1.0
            self.D_out[to.ix["h1"][0], 1] = 1.0
            self.D_out[to.ix["h2"][0], 1] = -1.0
        if bypass:
            self.B_out[to.ix["split"][0], 2] = 1.0
            self.B_out[to.ix["join"][0], 2] = -1.0
            self.D_out[to.ix["split"][0], 2] = 1.0
            self.D_out[to.ix["join"][0], 2] = -1.0

    def _build_cavity_ports(self):
        case = self.case
        room = self.room
        self.qi = face(room, 0, False, case.inlet_wh, self.t_in.mn["r"],
                       n=int(C.LAYOUT.mouth_quad_base))[3]
        self.qo = face(room, 0, True, case.outlet_wh, self.t_out.mn["r"],
                       n=int(C.LAYOUT.mouth_quad_base))[3]
        # panel basis / surface grid once
        Bp, Yp0, hp0, Apan, wn, meta = panel_surface(
            np.array([100.0]), room, case.panel_wh, case.panel_t, case.panel_E,
            case.panel_rhos, case.panel_nu, case.panel_zeta, case.mic,
            n_mode=case.panel_n_modes_per_axis, nq=int(C.LAYOUT.panel_quad_order),
            rib_factor=case.panel_rib_factor,
            mount_stiffness_rel=case.panel_mount_rel)
        self.B_panel = Bp
        self.panel_meta = meta
        self.panel_wn = wn
        self.panel_A = float(Apan)
        self.panel_n = len(wn)
        self.Bp = np.column_stack([self.qi, self.qo, self.B_panel])
        self.ni = self.qi.shape[1]
        self.no = self.qo.shape[1]
        self.p_slice = slice(self.ni + self.no, self.ni + self.no + self.panel_n)
        self.n_ports = self.ni + self.no + self.panel_n

    def _build_cavity_sources(self):
        case = self.case
        room = self.room
        nt, nte, nle = len(case.tongue_areas), len(case.te_areas), len(case.le_areas)
        Bt = dipole_projection(room, case.tongue_centers, case.tongue_normals,
                               np.full(nt, case.d_tongue))
        Bte = dipole_projection(room, case.te_centers, case.te_normals,
                                np.full(nte, case.d_te))
        Ble = dipole_projection(room, case.le_centers, case.le_normals,
                                np.full(nle, case.d_le))
        self.Bs = np.column_stack([Bt, Bte, Ble])
        self.nt, self.nte, self.nle = nt, nte, nle
        self.ns_cav = nt + nte + nle
        self.ns = self.ns_cav + 4
        # Source class index blocks for budgets and diagnostics
        idx = []
        idx.append(("tongue", np.arange(0, nt)))
        idx.append(("trailing_edge", np.arange(nt, nt + nte)))
        idx.append(("leading_edge", np.arange(nt + nte, nt + nte + nle)))
        base = nt + nte + nle
        idx.extend([
            ("filter", np.array([base + 0])),
            ("evaporator", np.array([base + 1])),
            ("heater_branch", np.array([base + 2])),
            ("damper_bypass", np.array([base + 3])),
        ])
        self.source_classes = idx

    def _build_source_maps(self):
        # indices relative to full source vector:
        # cavity cols [0:ns_cav]; duct cols [ns_cav: ns_cav+4] = filter,evap,heater,damper
        pass

    def _panel_Y_h(self, f_arr):
        case = self.case
        meta = self.panel_meta
        w = 2.0 * np.pi * f_arr
        wn = self.panel_wn
        mass = float(meta["modal_mass"])
        A = self.panel_A
        Zm = (2.0 * case.panel_zeta * mass * wn[None, :] +
              1j * mass * (w[:, None] - wn[None, :] ** 2 / w[:, None])) / A ** 2
        if not self.flags.get("panel_feedback", True):
            # rigid-wall limit: Y_panel -> 0 (keeps radiation h for direct
            # mechanical forcing diagnostics only)
            Zrad, h = surface_radiation(f_arr, meta["xyz"], meta["weights"],
                                        meta["shape"], case.mic, case.rho, case.c)
            Y = np.zeros((len(f_arr), len(wn), len(wn)), complex)
            return Y, h
        Zrad, h = surface_radiation(f_arr, meta["xyz"], meta["weights"],
                                    meta["shape"], case.mic, case.rho, case.c)
        Z = np.zeros((len(f_arr), len(wn), len(wn)), complex)
        idx = np.arange(len(wn))
        Z[:, idx, idx] = Zm
        Z += Zrad
        passive(Z, "panel impedance", batched=True)
        Y = np.linalg.solve(Z, np.broadcast_to(np.eye(len(wn)),
                                               (len(f_arr), len(wn), len(wn))))
        return Y, h

    def solve(self, f, ext_panel=None):
        """Solve coupled multi-port system at frequency array f.

        Returns H (nf,Ns full source transfer), Zs (nf,Ns,Ns), internal loss
        matrix, port work, condition numbers, and optional external panel drive
        microphone transfer when ``ext_panel`` (nf,npanel) is provided.
        """
        case = self.case
        farr = np.atleast_1d(np.asarray(f, float))
        if np.any(farr <= 0):
            raise ValueError("frequency must be positive")
        nf = len(farr)
        # evaluate network reductions with internal sources
        red_in = self.t_in.evaluate(farr, B=self.B_in, root="r")
        red_out = self.t_out.evaluate(farr, B=self.B_out, root="r")
        Yi, hi = red_in["Y"], red_in["h"]
        Yo, ho = red_out["Y"], red_out["h"]
        Yp, hp = self._panel_Y_h(farr)
        Y = np.zeros((nf, self.n_ports, self.n_ports), complex)
        Y[:, :self.ni, :self.ni] = Yi
        Y[:, self.ni:self.ni + self.no, self.ni:self.ni + self.no] = Yo
        Y[:, self.p_slice, self.p_slice] = Yp
        # concatenate internal duct source J columns: filter + outlet 3
        Jall = np.zeros((nf, self.n_ports, 4), complex)
        Jall[:, :self.ni, 0] = red_in["J"][:, :, 0]
        Jall[:, self.ni:self.ni + self.no, 1:4] = red_out["J"]
        Gpp = self.room.green(farr, self.Bp, self.Bp)
        if not self.flags.get("multiport_cavity", True):
            # Path ablation: remove cross-port/cross-panel Green coupling while
            # retaining each port group's own modal self-radiation.
            Gpp = Gpp.copy()
            groups = [slice(0, self.ni), slice(self.ni, self.ni + self.no),
                      self.p_slice]
            keep = np.zeros((self.n_ports, self.n_ports), bool)
            for sl in groups:
                keep[sl, sl] = True
            Gpp = np.where(keep[None, :, :], Gpp, 0.0)
        Gps = self.room.green(farr, self.Bp, self.Bs)
        Gss = self.room.green(farr, self.Bs, self.Bs)
        passive(Gpp, "cavity projected Green", tol=1e-7, batched=True)
        L = np.eye(self.n_ports)[None, :, :] + np.matmul(Gpp, Y)
        rhs = np.concatenate([Gps, -np.matmul(Gpp, Jall)], axis=2)
        Pmat = np.linalg.solve(L, rhs)
        Q = np.matmul(Y, Pmat)
        Q[:, :, self.ns_cav:] += Jall
        H = (np.einsum("fi,fij->fj", hi, Pmat[:, :self.ni, :]) +
             np.einsum("fi,fij->fj", ho, Pmat[:, self.ni:self.ni + self.no, :]) +
             np.einsum("fi,fij->fj", hp, Q[:, self.p_slice, :]))
        H[:, self.ns_cav + 0] += red_in["hs"][:, 0]
        H[:, self.ns_cav + 1:self.ns_cav + 4] += red_out["hs"]
        Gsp = Gps.transpose(0, 2, 1)
        row_cav = np.zeros((nf, self.ns_cav, self.ns), complex)
        row_cav[:, :, :self.ns_cav] = Gss
        row_cav -= np.matmul(Gsp, Q)
        pnet_in = np.matmul(red_in["X"], Pmat[:, :self.ni, :])
        pnet_in[:, :, self.ns_cav + 0] += red_in["W"][:, :, 0]
        pnet_out = np.matmul(red_out["X"], Pmat[:, self.ni:self.ni + self.no, :])
        pnet_out[:, :, self.ns_cav + 1:self.ns_cav + 4] += red_out["W"]
        sp_in = np.einsum("n,fnj->fj", self.D_in, pnet_in)
        sp_out = np.einsum("nk,fnj->fkj", self.D_out, pnet_out)
        Zs = np.concatenate([row_cav, sp_in[:, None, :], sp_out], axis=1)
        passive(Zs, "coupled source impedance", tol=2e-5, batched=True)
        # Generalised source power into the fluid = cavity dissipation + port work.
        # Only cavity-source rows are written into ``cav_input``; duct-source
        # self power belongs to the network/terminations, not the cavity.
        port_complex = np.einsum("fpi,fpj->fij", Pmat.conj(), Q)
        port_work = herm(port_complex)
        cav_input = np.zeros((nf, self.ns, self.ns), complex)
        cav_input[:, :self.ns_cav, :] = Zs[:, :self.ns_cav, :]
        cavity_loss = herm(cav_input - port_complex)
        passive(cavity_loss, "cavity/port internal dissipation",
                tol=2e-5, batched=True)
        cond = np.linalg.cond(L)
        out = dict(H=H, Zs=Zs, port_power=port_work, cavity_loss=cavity_loss,
                   cond=cond, network_cond_in=red_in.get("cond"),
                   Gpp=Gpp)
        if ext_panel is not None:
            ext = np.asarray(ext_panel, complex)
            if ext.ndim == 1:
                ext = ext[None, :]
            if ext.shape != (nf, self.panel_n):
                raise ValueError("ext_panel shape mismatch")
            GY = np.matmul(Gpp, Y)
            rhs_ext = -np.matmul(GY[:, :, self.p_slice], ext[:, :, None])[:, :, 0]
            pe = np.linalg.solve(L, rhs_ext[:, :, None])[:, :, 0]
            qe = (np.matmul(Y, pe[:, :, None])[:, :, 0] +
                  np.matmul(Y[:, :, self.p_slice], ext[:, :, None])[:, :, 0])
            p_ext = (np.einsum("fi,fi->f", hi, pe[:, :self.ni]) +
                     np.einsum("fi,fi->f", ho, pe[:, self.ni:self.ni + self.no]) +
                     np.einsum("fi,fi->f", hp, qe[:, self.p_slice]))
            out["p_ext"] = p_ext
            out["ext_power"] = np.einsum("fi,fi->f", ext.conj(),
                                         qe[:, self.p_slice]).real
        return out


# ---------------------------------------------------------------------------
# Tones
# ---------------------------------------------------------------------------
def _tone_validity(freq: float) -> str:
    if freq <= C.F_DETERMINISTIC_MAX_HZ:
        return "deterministic_modal_closure"
    if freq <= C.F_STATISTICAL_MAX_HZ:
        return "highfreq_basis_truncated_closure_unvalidated"
    return "unresolved_above_10k"


def compute_tones_v60(case: V60Case, op, local: dict, model: AcousticModel | None = None,
                      closures=None) -> tuple[list[dict], dict]:
    """Compute distributed wake orders, sidebands and explicit mechanical tones."""
    closures = C.CLOSURES if closures is None else closures
    model = AcousticModel(case, closures) if model is None else model
    rho = case.rho
    Z = int(case.Z)
    # Aero tone orders
    tone_defs = []
    for m in range(1, 7):
        for s in (-2, -1, 0, 1, 2):
            if s != 0 and case.blade_theta is None:
                continue
            k = m * Z + s
            if k <= 0:
                continue
            fk = k * case.N_rpm / 60.0
            if not (C.F_OUT_MIN <= fk <= C.F_OUT_MAX):
                continue
            label = f"BPF{m}" if s == 0 else f"BPF{m}{'+' if s > 0 else '-'}{abs(s)}X"
            group = "aero_tone" if s == 0 else "aero_sideband"
            tone_defs.append(dict(kind="aero_wake", order_k=int(k), harmonic_m=m,
                                  sideband_s=s, f_Hz=float(fk), label=label,
                                  group=group))
    f_aero = np.array([t["f_Hz"] for t in tone_defs], float)
    H_aero = Zs_aero = cond_aero = None
    if len(f_aero):
        sol_a = model.solve(f_aero)
        H_aero = sol_a["H"]
        Zs_aero = sol_a["Zs"]
        cond_aero = sol_a["cond"]
    rows = []
    for i, t in enumerate(tone_defs):
        F = wake_tone_force(case, local, t["order_k"], case.blade_theta,
                            case.blade_load, closures)
        qs = np.zeros(model.ns, complex)
        qs[:model.nt] = force_to_q(t["f_Hz"], F, rho, case.d_tongue)
        p = complex(np.dot(H_aero[i], qs))
        Sp = np.outer(qs, qs.conj())
        try:
            W = source_power(Zs_aero[i], Sp)
        except Exception:
            W = np.nan
        rows.append(dict(
            order_k=t["order_k"], harmonic_m=t["harmonic_m"],
            sideband_s=t["sideband_s"], label=t["label"], group=t["group"],
            source_class="aero_wake_tongue", f_Hz=t["f_Hz"],
            p_rms_Pa=float(abs(p)), p_complex_re_Pa=float(p.real),
            p_complex_im_Pa=float(p.imag),
            tone_SPL_dB=float(20.0 * np.log10(max(abs(p), 1e-12) / 2e-5)),
            source_power_W=float(W) if np.isfinite(W) else np.nan,
            validity=_tone_validity(t["f_Hz"]),
            f_out_covered=bool(C.F_OUT_MIN <= t["f_Hz"] <= C.F_OUT_MAX),
            above_nyquist=False,
        ))
    # Mechanical tones: 1X/2X imbalance + commutator order 10
    mech_specs = []
    omega = 2.0 * np.pi * case.N_rpm / 60.0
    if case.imbalance and float(case.imbalance.get("imbalance_kgm", 0.0)) > 0:
        f1 = case.N_rpm / 60.0
        if C.F_OUT_MIN <= f1 <= C.F_OUT_MAX:
            mech_specs.append(dict(label="1X_IMBALANCE", group="rotor_order",
                                   source_class="rotor_imbalance", order_k=1,
                                   f_Hz=float(f1), force=imbalance_force_phasor(case, case.imbalance, 1, omega)))
        ass = case.assembly or {}
        if ass.get("has_2x", False) and float(ass.get("f2x_ratio", 0.0)) > 0:
            f2 = 2.0 * f1
            if C.F_OUT_MIN <= f2 <= C.F_OUT_MAX:
                mech_specs.append(dict(label="2X_MOUNT", group="rotor_order",
                                       source_class="rotor_imbalance_2x", order_k=2,
                                       f_Hz=float(f2), force=imbalance_force_phasor(case, case.imbalance, 2, omega)))
    comm_order = int(C.FIXED.get("commutator_segments", 10))
    f_comm = comm_order * case.N_rpm / 60.0
    if C.F_OUT_MIN <= f_comm <= C.F_OUT_MAX:
        F_comm = commutation_force_phasor(case, C.MOTOR, op.motor_R_ohm, f_comm, closures)
        if abs(F_comm) > 0:
            mech_specs.append(dict(label="MOTOR_COMM", group="motor_tone",
                                   source_class="motor_commutation",
                                   order_k=comm_order, f_Hz=float(f_comm),
                                   force=complex(F_comm)))
    # evaluate mechanical transfer grouped by frequency
    mech_freqs = sorted({round(m["f_Hz"], 9) for m in mech_specs})
    p_mech_map = {}
    if mech_freqs:
        farr = np.array(mech_freqs, float)
        exts = []
        for fk in farr:
            ext_tot = np.zeros(model.panel_n, complex)
            for m in mech_specs:
                if abs(m["f_Hz"] - fk) < 1e-7:
                    ext, _ = rotor_force_to_panel_pressure(fk, case, m["force"], closures)
                    ext_tot += ext
            exts.append(ext_tot)
        exts = np.vstack(exts)
        sol_m = model.solve(farr, ext_panel=exts)
        for j, fk in enumerate(farr):
            p_mech_map[round(float(fk), 9)] = (complex(sol_m["p_ext"][j]),
                                               float(sol_m["ext_power"][j]),
                                               float(sol_m["cond"][j]))
    for m in mech_specs:
        key = round(m["f_Hz"], 9)
        p, W, _ = p_mech_map.get(key, (0j, np.nan, np.nan))
        rows.append(dict(
            order_k=int(m["order_k"]), harmonic_m=None, sideband_s=None,
            label=m["label"], group=m["group"], source_class=m["source_class"],
            f_Hz=m["f_Hz"], p_rms_Pa=float(abs(p)),
            p_complex_re_Pa=float(p.real), p_complex_im_Pa=float(p.imag),
            tone_SPL_dB=float(20.0 * np.log10(max(abs(p), 1e-12) / 2e-5)),
            source_power_W=float(W) if np.isfinite(W) else np.nan,
            validity=_tone_validity(m["f_Hz"]),
            f_out_covered=bool(C.F_OUT_MIN <= m["f_Hz"] <= C.F_OUT_MAX),
            above_nyquist=False,
        ))
    # combine coherently by order (same rotor phase) for expected bins / time series
    by_order = {}
    for r in rows:
        k = int(r["order_k"])
        p = complex(r["p_complex_re_Pa"], r["p_complex_im_Pa"])
        if k not in by_order:
            by_order[k] = dict(order_k=k, f_Hz=float(r["f_Hz"]),
                               p_rms=0j, labels=[])
        by_order[k]["p_rms"] += p
        by_order[k]["labels"].append(r["label"])
    expected_tones = sorted(by_order.values(), key=lambda x: x["f_Hz"])
    diag = dict(
        n_tone_rows=len(rows),
        n_tone_orders=len(expected_tones),
        max_condition_number_tone=(float(np.max(cond_aero)) if cond_aero is not None else np.nan),
        skip_summary=dict(above_nyquist=0, below_20Hz=0, above_output_grid=0),
    )
    return rows, dict(expected_tones=expected_tones, diag=diag)


# ---------------------------------------------------------------------------
# PSD interpolation / high-frequency statistical extension
# ---------------------------------------------------------------------------
def loglog_interp(f_src, y_src, f_tgt):
    f_src = np.asarray(f_src, float)
    y_src = np.asarray(y_src, float)
    f_tgt = np.asarray(f_tgt, float)
    if len(f_src) < 2:
        return np.full_like(f_tgt, max(float(y_src[0]) if len(y_src) else 0.0, 1e-300))
    out = np.exp(np.interp(np.log(np.maximum(f_tgt, 1e-9)),
                           np.log(f_src),
                           np.log(np.maximum(y_src, 1e-300))))
    return out


def simulate_expected_spectrum(case: V60Case, op, local: dict, f_det: np.ndarray,
                               f_calc: np.ndarray, closures=None,
                               flags: dict | None = None):
    """Compute physical expected PSD (per Hz), bins, tones and source budget."""
    closures = C.CLOSURES if closures is None else closures
    flags = dict(C.DEFAULT_FLAGS) if flags is None else dict(flags)
    f_det = np.atleast_1d(np.asarray(f_det, float))
    f_calc = np.atleast_1d(np.asarray(f_calc, float))
    model = AcousticModel(case, closures, flags)
    sol = model.solve(f_det)
    H = sol["H"]
    S_qq = broadband_source_csd(f_det, case, local, closures, flags)
    # microphone expected PSD and source power, validated per frequency
    P_det = np.einsum("fi,fij,fj->f", H.conj(), S_qq, H).real
    scale = np.maximum(np.max(np.abs(H), axis=1) ** 2 *
                       np.max(np.abs(S_qq), axis=(1, 2)), 1e-300)
    if np.any(P_det < -1e-8 * scale):
        bad = int(np.argmax(np.maximum(0.0, -P_det / scale)))
        raise ValueError(f"negative broadband microphone PSD at f={f_det[bad]}: {P_det[bad]:.3e}")
    P_det = np.maximum(P_det, 0.0)
    Zs = sol["Zs"]
    Zs_h = herm(Zs)
    src_W = np.einsum("fij,fji->f", Zs_h, S_qq).real
    loss_W = np.einsum("fij,fji->f", sol["cavity_loss"], S_qq).real
    if np.any(src_W < -1e-7 * np.maximum(np.max(np.abs(Zs_h), axis=(1, 2)) *
                                         np.max(np.abs(S_qq), axis=(1, 2)), 1e-300)):
        raise ValueError("negative broadband source power")
    src_W = np.maximum(src_W, 0.0)
    # per-class budgets and microphone contributions
    classes = []
    src_W_class = {}
    P_class = {}
    for nm, idx in model.source_classes:
        i = int(idx[0]) if len(idx) == 1 else None
        if len(idx) == 1:
            Zsub = Zs_h[:, idx[:, None], idx[None, :]]
            Ssub = S_qq[:, idx[:, None], idx[None, :]]
            wsub = np.einsum("fij,fji->f", Zsub, Ssub).real
            Psub = np.einsum("fi,fij,fj->f", H[:, idx].conj(),
                             Ssub, H[:, idx]).real
        else:
            Zsub = Zs_h[:, idx[:, None], idx[None, :]]
            Ssub = S_qq[:, idx[:, None], idx[None, :]]
            wsub = np.einsum("fij,fji->f", Zsub, Ssub).real
            Psub = np.einsum("fi,fij,fj->f", H[:, idx].conj(),
                             Ssub, H[:, idx]).real
        src_W_class[nm] = np.maximum(wsub, 0.0)
        P_class[nm] = np.maximum(Psub, 0.0)
        classes.append(nm)

    # deterministic band interpolation to the 4 Hz calc grid
    fdet_max = float(f_det[-1])
    P_calc = np.zeros_like(f_calc)
    det_mask = f_calc <= fdet_max + 1e-9
    P_calc[det_mask] = loglog_interp(f_det, P_det, f_calc[det_mask])
    # below lowest deterministic point hold nearest (constant extrapolation)
    below = f_calc < f_det[0]
    if np.any(below):
        P_calc[below] = P_det[0]
    # statistical extension 2500..22500 from local source shape and top-band
    # calibrated coupling ratio; smooth continuation, no fabricated peaks.
    high = f_calc > fdet_max + 1e-9
    stat_diag = {}
    if np.any(high):
        proxy_det = broadband_source_proxy_psd(f_det, case, local, closures)
        top = (f_det >= 0.88 * fdet_max) & (f_det <= fdet_max)
        if np.any(top) and float(np.mean(proxy_det[top])) > 0:
            ratio = float(np.mean(P_det[top]) / np.mean(proxy_det[top]))
        else:
            ratio = float(P_det[-1] / max(proxy_det[-1], 1e-300))
        f_high = f_calc[high]
        proxy_high = broadband_source_proxy_psd(f_high, case, local, closures)
        P_high = ratio * proxy_high
        # enforce continuity at fdet_max
        p_ref = float(P_det[-1])
        if P_high.size:
            # proxy at boundary may differ slightly from fdet grid; scale so
            # the first high-frequency bin has the same smooth continuation
            p0 = ratio * float(broadband_source_proxy_psd(
                np.array([fdet_max]), case, local, closures)[0])
            fac = p_ref / max(p0, 1e-300) if p0 > 0 else 1.0
            P_high = P_high * min(max(fac, 0.2), 5.0)
        if flags.get("highfreq_statistical_extension", True):
            P_calc[high] = np.maximum(P_high, 0.0)
        else:
            P_calc[high] = P_det[-1] * np.exp(-(f_high - fdet_max) / 3000.0)
        stat_diag = dict(
            statistical_ratio=float(ratio),
            continuation_factor=float(min(max(p_ref / max(p0, 1e-300), 0.2), 5.0))
            if np.any(high) else 1.0,
            note=(">2.5 kHz: diffuse statistical extension using same local source "
                  "shape and a top-band calibrated transfer ratio; not a converged "
                  "deterministic modal solution. >10 kHz remains unresolved."),
        )
    # tones
    tone_rows, tone_info = compute_tones_v60(case, op, local, model, closures)
    expected_tones = tone_info["expected_tones"]
    # bin spectrum on requested calc/output grid will be built by caller; here
    # build on f_calc via exact Hann leakage approximation.
    bins_calc = line_bins(f_calc, P_calc, expected_tones, DF_V51)
    # diagnostics
    src_int = float(np.trapezoid(src_W, f_det))
    loss_int = float(np.trapezoid(loss_W, f_det))
    class_power_int = {nm: float(np.trapezoid(src_W_class[nm], f_det))
                       for nm in classes}
    class_mic_int = {nm: float(np.trapezoid(P_class[nm], f_det))
                     for nm in classes}
    energy_ok = bool(np.isfinite(src_int) and np.isfinite(loss_int) and
                     src_int <= max(case.shaft_W, 1e-12) and
                     (loss_int <= src_int * (1.0 + 1e-4) + 1e-14))
    diag = dict(
        source_power_det_W=src_int,
        cavity_loss_det_W=loss_int,
        source_power_by_class_W=class_power_int,
        microphone_power_by_class_det_W=class_mic_int,
        source_over_shaft_ratio=float(src_int / max(case.shaft_W, 1e-12)),
        energy_ok=energy_ok,
        max_system_condition_number=float(np.max(sol["cond"])),
        min_system_condition_number=float(np.min(sol["cond"])),
        min_Gpp_eigenvalue=float(np.min(passive(sol["Gpp"], "Gpp", batched=True))),
        max_source_power_psd_det=float(np.max(src_W)),
        statistical=stat_diag,
        tone_diag=tone_info["diag"],
        f_det=dict(f_min=float(f_det[0]), f_max=float(f_det[-1]), n=int(len(f_det))),
    )
    return dict(
        model=model, f_det=f_det, P_det=P_det, P_calc=P_calc,
        bins_calc=bins_calc, tones_rows=tone_rows, expected_tones=expected_tones,
        source_W_Hz=src_W, cavity_loss_W_Hz=loss_W,
        source_W_class=src_W_class, mic_P_class=P_class,
        src_W_Hz=src_W, src_W_class=src_W_class,
        diagnostics=diag, sol_cond=sol["cond"],
        S_qq=S_qq,
    )
