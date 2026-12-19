"""Unified parametric GeometryGraph for the V6 virtual HVAC platform.

All coordinates are in one global right-handed frame (metres): x along the
main flow / outlet axis, y lateral, z vertical; cavity occupies
[0,Lx] x [0,Ly] x [0,Lz].  The graph is built from the frozen V5.1 virtual
platform (volute/impeller/cavity/core/duct geometry), with every unknown
layout choice declared in ``configs.LAYOUT``.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
import hashlib
import json
import numpy as np
from scipy.spatial import cKDTree

from ..configs import LAYOUT, F_DETERMINISTIC_MAX_HZ
from ...v51.geometry.factory import PLATFORM


def wh_area(area_m2: float, aspect: float | None = None):
    a = float(LAYOUT.duct_aspect_ratio if aspect is None else aspect)
    area_m2 = float(area_m2)
    if area_m2 <= 0:
        raise ValueError("non-positive area")
    return (float(np.sqrt(a * area_m2)), float(np.sqrt(area_m2 / a)))


def _canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _sha(obj) -> str:
    return hashlib.sha256(_canon(obj).encode("utf-8")).hexdigest()


def true_min_passage_m(geom) -> float:
    """Minimum distance between adjacent blade contours (upper/lower surfaces).

    The V5.1 check used camber-centre distance minus maximum thickness.  V6
    queries the actual upper/lower contour points of one blade against the
    adjacent blade rotated by 2*pi/Z.  The 257-point discretisation slightly
    overestimates the true minimum; the convergence margin is audited.
    """
    ang = 2.0 * np.pi / int(geom.Z)
    rot = np.array([[np.cos(ang), -np.sin(ang)],
                    [np.sin(ang), np.cos(ang)]])
    pts_this = [np.column_stack([geom.upper_x, geom.upper_y]),
                np.column_stack([geom.lower_x, geom.lower_y])]
    cur = np.vstack(pts_this)
    adj = np.vstack([p @ rot.T for p in pts_this])
    # remove exact self-contact pairs at the shared rotation origin? none exist
    dist, _ = cKDTree(adj).query(cur, k=1)
    return float(np.min(dist))


def _zone(cond: dict) -> str:
    mode = str(cond["mode"])
    intake = str(cond["intake"])
    blend = float(cond.get("blend", 0.0))
    return f"{mode}_{intake}_{blend:.2f}"


@dataclass
class GeometryGraph:
    design_id: str
    condition_key: str
    platform_hash: str
    hypothesis_name: str
    cavity: dict
    impeller: dict
    volute: dict
    ports: dict
    mouths: dict
    panel: dict
    source_supports: dict
    duct_network: dict
    cores: dict
    microphone: dict
    checks: list = field(default_factory=list)
    labels: dict = field(default_factory=dict)
    geometry_hash: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    def finalize(self):
        payload = self.to_dict()
        payload.pop("geometry_hash", None)
        self.geometry_hash = _sha(payload)[:20]
        return self

    def json_text(self) -> str:
        return json.dumps(self.to_dict(), indent=2, ensure_ascii=False, default=str)


def build_geometry_graph(d_act: dict, cond: dict, geom, volute, flow,
                         env: dict, policy: str = "fixed_platform_crossed") -> GeometryGraph:
    """Build and validate the unified coordinates and source supports."""
    if geom is None or volute is None:
        raise ValueError("missing blade/volute geometry")
    Lx, Ly, Lz = map(float, flow.cavity_dims_m)
    if min(Lx, Ly, Lz) <= 0:
        raise ValueError("non-positive cavity dimension")
    layout = LAYOUT
    aspect = layout.duct_aspect_ratio

    # ---- inlet / outlet port cross sections (finite-area openings) --------
    inlet_wh = wh_area(flow.inlet_area_m2, aspect)
    inlet_mouth_wh = wh_area(flow.inlet_mouth_area_m2, aspect)
    outlet_wh = wh_area(flow.outlet_duct_area_m2, aspect)
    outlet_mouth_wh = wh_area(flow.outlet_mouth_area_m2, aspect)
    evap_wh = wh_area(flow.evap.area_m2, aspect)
    heater_wh = wh_area(flow.heater.area_m2, aspect)
    filt_wh = wh_area(flow.filter.area_m2, aspect)

    hot = float(flow.blend) > 0.02
    bypass = float(flow.blend) < 0.98
    hot_wh = wh_area(np.prod(outlet_wh) * (0.10 + 0.90 * float(flow.blend)), aspect)
    bp_wh = wh_area(np.prod(outlet_wh) * (0.10 + 0.90 * (1.0 - float(flow.blend))), aspect)

    # ---- mouth planes and one common microphone in global coordinates -----
    x_in_mouth = -(flow.inlet_length_m + flow.inlet_mouth_length_m + flow.filter.thickness_m)
    x_out_mouth = (Lx + flow.outlet_length_m + flow.outlet_mouth_length_m +
                   flow.evap.thickness_m +
                   (flow.heater.thickness_m if hot else 0.0))
    theta = np.deg2rad(layout.mic_polar_deg)
    r_mic = layout.mic_range_m
    mic = np.array([x_out_mouth + r_mic * np.cos(theta), Ly / 2.0,
                    Lz / 2.0 + r_mic * np.sin(theta)])

    # ---- distributed source supports inside the fluid domain -------------
    b2 = float(geom.b2_m)
    n_t = int(layout.tongue_patch_count)
    zt = Lz / 2.0 + (np.arange(n_t) + 0.5 - n_t / 2.0) * (b2 / n_t)
    tongue_len = np.pi * float(volute.tongue_radius_m)  # half-cylinder arc hypothesis
    tongue_sides = np.tile([tongue_len, b2 / n_t], (n_t, 1))
    tongue_centers = np.column_stack([
        np.full(n_t, layout.tongue_patch_x_frac * Lx),
        np.full(n_t, layout.tongue_patch_y_frac * Ly), zt])
    tongue_areas = tongue_len * (b2 / n_t) * np.ones(n_t)

    n_te = int(layout.te_patch_count)
    z_te = Lz / 2.0 + (np.arange(n_te) + 0.5 - n_te / 2.0) * (b2 / n_te)
    te_sides = np.tile([float(geom.chord_m), b2 / n_te], (n_te, 1))
    te_centers = np.column_stack([
        np.full(n_te, layout.te_patch_x_frac * Lx),
        np.full(n_te, layout.te_patch_y_frac * Ly), z_te])
    te_areas = float(geom.chord_m) * (b2 / n_te) * np.ones(n_te)

    n_le = int(layout.le_patch_count)
    z_le = Lz / 2.0 + (np.arange(n_le) + 0.5 - n_le / 2.0) * (b2 / n_le)
    le_sides = np.tile([float(geom.chord_m), b2 / n_le], (n_le, 1))
    le_centers = np.column_stack([
        np.full(n_le, layout.le_patch_x_frac * Lx),
        np.full(n_le, layout.le_patch_y_frac * Ly), z_le])
    le_areas = float(geom.chord_m) * (b2 / n_le) * np.ones(n_le)

    # ---- panel on top cavity wall z=Lz ------------------------------------
    pa, pb = float(PLATFORM.plate_a_m), float(PLATFORM.plate_b_m)

    # ---- checks ------------------------------------------------------------
    checks = []

    def chk(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))

    chk("blade_geometry_ok", bool(geom.geometry_ok), geom.geometry_note)
    true_passage = true_min_passage_m(geom)
    chk("true_adjacent_contour_passage_positive", true_passage > 0.0,
        f"min_contour_distance_m={true_passage:.6g}")
    pitch_out = 2.0 * np.pi * (0.5 * geom.D2_m) / geom.Z
    blocked_out = geom.thickness_m[-1] / max(np.sin(np.deg2rad(geom.beta2_deg)), 1e-6)
    outlet_open = pitch_out - blocked_out
    chk("outlet_channel_throat_nonnegative", outlet_open > 0.0,
        f"outlet_throat_m={outlet_open:.6g}")
    bv_clearance = float(volute.b_v_m * 1e3 - geom.b2_m * 1e3)
    chk("impeller_axial_clearance", bv_clearance >= 4.0 - 1e-6,
        f"b_v_minus_b2_mm={bv_clearance:.3f}")
    for nm, wh, face_dims in [
        ("inlet", inlet_wh, (Ly, Lz)),
        ("outlet", outlet_wh, (Ly, Lz)),
        ("inlet_mouth", inlet_mouth_wh, (Ly, Lz)),
        ("outlet_mouth", outlet_mouth_wh, (Ly, Lz)),
    ]:
        chk(f"port_{nm}_fits_face", wh[0] <= face_dims[0] + 1e-9 and wh[1] <= face_dims[1] + 1e-9,
            f"wh={wh}")
    chk("panel_fits_top_face", pa <= Lx + 1e-9 and pb <= Ly + 1e-9,
        f"panel=({pa:.3f},{pb:.3f}) cavity=({Lx:.3f},{Ly:.3f})")
    # source support patches must stay inside the cavity at both dipole faces
    for nm, centers, sides, normal in [
        ("tongue", tongue_centers, tongue_sides, np.array([1.0, 0.0, 0.0])),
        ("trailing_edge", te_centers, te_sides, np.array([0.0, 1.0, 0.0])),
        ("leading_edge", le_centers, le_sides, np.array([0.0, -1.0, 0.0])),
    ]:
        lo = centers - normal[None, :] * layout.dipole_separation_m / 2.0
        hi = centers + normal[None, :] * layout.dipole_separation_m / 2.0
        inside = np.all(lo - 1e-9 >= 0.0) and np.all(hi <= np.array([Lx, Ly, Lz]) + 1e-9)
        # patch sides are [in-plane x length, axial z length]
        inside = inside and np.all(centers[:, 2] - sides[:, 1] / 2.0 >= -1e-9) and \
            np.all(centers[:, 2] + sides[:, 1] / 2.0 <= Lz + 1e-9)
        inside = inside and np.all(centers[:, 0] - sides[:, 0] / 2.0 >= -1e-9) and \
            np.all(centers[:, 0] + sides[:, 0] / 2.0 <= Lx + 1e-9)
        inside = inside and np.all(centers[:, 1] >= -1e-9) and \
            np.all(centers[:, 1] <= Ly + 1e-9)
        chk(f"source_support_{nm}_inside_fluid", inside,
            f"x={centers[:,0].min():.3g}..{centers[:,0].max():.3g}, "
            f"y={centers[:,1].min():.3g}..{centers[:,1].max():.3g}, "
            f"z={centers[:,2].min():.3g}..{centers[:,2].max():.3g}")
    for nm, core_wh, thk in [
        ("evap", evap_wh, flow.evap.thickness_m),
        ("filter", filt_wh, flow.filter.thickness_m),
        ("heater", heater_wh, flow.heater.thickness_m),
    ]:
        chk(f"core_{nm}_positive_open_geometry",
            core_wh[0] > 0 and core_wh[1] > 0 and thk > 0 and
            (core_wh[0] <= Ly + 1e-9 and core_wh[1] <= Lz + 1e-9),
            f"wh={core_wh}, thickness={thk}")
    total_area_evap = flow.evap.area_m2 * flow.evap.open_area_ratio
    chk("evap_open_area_positive", total_area_evap > 0, f"A_open={total_area_evap:.4g}")
    # branch topology
    split_area = np.prod(outlet_wh)
    branch_area = (np.prod(bp_wh) if bypass else 0.0) + (np.prod(hot_wh) if hot else 0.0)
    chk("branch_topology_matches_blend",
        (hot or bypass) and abs((np.prod(bp_wh) if bypass else 0) +
                                (np.prod(hot_wh) if hot else 0) - split_area) <= 1e-9 * max(split_area, 1.0),
        f"blend={flow.blend}, hot={hot}, bypass={bypass}, branch_sum={branch_area}, split={split_area}")
    # geometric volume sanity: volute can fit in cavity envelope, cavity nonempty
    chk("cavity_volume_reasonable",
        np.prod([Lx, Ly, Lz]) >= 0.5 * float(volute.volume_m3) and
        0.001 <= np.prod([Lx, Ly, Lz]) <= 0.5,
        f"cavity_V={Lx*Ly*Lz:.4g}, volute_V={volute.volume_m3:.4g}")

    graph = GeometryGraph(
        design_id=str(d_act.get("design_id", "unknown")),
        condition_key=_zone(cond),
        platform_hash=str(PLATFORM.hash),
        hypothesis_name=layout.name,
        cavity=dict(dims_m=[Lx, Ly, Lz], volume_m3=Lx * Ly * Lz,
                    origin=[0.0, 0.0, 0.0]),
        impeller=dict(D2_m=float(geom.D2_m), D1_m=float(geom.D1_m),
                      b2_m=b2, Z=int(geom.Z), beta1_deg=float(geom.beta1_deg),
                      beta2_deg=float(geom.beta2_deg),
                      chord_m=float(geom.chord_m), wrap_deg=float(geom.wrap_deg),
                      t_max_m=float(geom.t_max_m),
                      A1_m2=float(geom.A1_m2), A2_m2=float(geom.A2_m2),
                      true_min_passage_m=true_passage,
                      outlet_throat_m=float(outlet_open),
                      axial_clearance_mm=float(bv_clearance)),
        volute=dict(b_v_m=float(volute.b_v_m), gap_m=float(volute.gap_m),
                    tongue_radius_m=float(volute.tongue_radius_m),
                    area_out_m2=float(volute.A_out_m2),
                    volume_m3=float(volute.volume_m3),
                    length_m=float(volute.length_m),
                    r_outer_max_m=float(volute.r_outer_max_m)),
        ports=dict(
            inlet=dict(face="x=0", center=[0.0, Ly / 2, Lz / 2], wh_m=list(inlet_wh),
                       area_m2=float(flow.inlet_area_m2)),
            outlet=dict(face=f"x={Lx:.6g}", center=[Lx, Ly / 2, Lz / 2],
                        wh_m=list(outlet_wh), area_m2=float(flow.outlet_duct_area_m2)),
            panel=dict(face=f"z={Lz:.6g}", wh_m=[pa, pb],
                       center=[Lx / 2, Ly / 2, Lz]),
        ),
        mouths=dict(
            inlet=dict(center=[x_in_mouth, Ly / 2, Lz / 2],
                       wh_m=list(inlet_mouth_wh),
                       normal=[-1.0, 0.0, 0.0],
                       area_m2=float(flow.inlet_mouth_area_m2),
                       x_m=x_in_mouth),
            outlet=dict(center=[x_out_mouth, Ly / 2, Lz / 2],
                        wh_m=list(outlet_mouth_wh),
                        normal=[1.0, 0.0, 0.0],
                        area_m2=float(flow.outlet_mouth_area_m2),
                        x_m=x_out_mouth),
        ),
        panel=dict(wh_m=[pa, pb], thickness_m=float(d_act["case_wall_mm"]) * 1e-3,
                   E_Pa=2.5e9 * float(d_act.get("platform_E_rel", 1.0)),
                   rho_kg_m3=1150.0, nu=0.35,
                   zeta=layout.panel_loss_factor * float(d_act.get("case_damping_rel", 1.0)),
                   rib_factor=float(d_act.get("case_rib_factor", 2.0)),
                   mount_stiffness_rel=float(d_act.get("mount_stiffness_rel", 1.0)),
                   normal=[0.0, 0.0, 1.0], z_plane=Lz),
        source_supports=dict(
            tongue=dict(centers_m=tongue_centers.tolist(),
                        normals=[[1.0, 0.0, 0.0]] * n_t,
                        areas_m2=tongue_areas.tolist(),
                        sides_m=tongue_sides.tolist(),
                        dipole_separation_m=layout.dipole_separation_m,
                        status="layout_hypothesis"),
            trailing_edge=dict(centers_m=te_centers.tolist(),
                               normals=[[0.0, 1.0, 0.0]] * n_te,
                               areas_m2=te_areas.tolist(),
                               sides_m=te_sides.tolist(),
                               dipole_separation_m=layout.dipole_separation_m,
                               status="equivalent_stationary_support_hypothesis"),
            leading_edge=dict(centers_m=le_centers.tolist(),
                              normals=[[0.0, -1.0, 0.0]] * n_le,
                              areas_m2=le_areas.tolist(),
                              sides_m=le_sides.tolist(),
                              dipole_separation_m=layout.dipole_separation_m,
                              status="equivalent_stationary_support_hypothesis"),
            evaporator=dict(nodes=["a", "b"], status="internal_duct_dipole"),
            heater=dict(nodes=["h1", "h2"], active=bool(hot), status="internal_duct_dipole"),
            damper=dict(nodes=["split", "join"], active=bool(bypass), status="internal_duct_dipole"),
            filter=dict(nodes=["fa", "fb"], status="internal_duct_dipole_unresolved_amplitude"),
        ),
        duct_network=dict(
            inlet=dict(length_m=float(flow.inlet_length_m),
                       mouth_length_m=float(flow.inlet_mouth_length_m),
                       filter_length_m=float(flow.filter.thickness_m)),
            outlet=dict(length_m=float(flow.outlet_length_m),
                        mouth_length_m=float(flow.outlet_mouth_length_m),
                        evap_length_m=float(flow.evap.thickness_m),
                        heater_length_m=float(flow.heater.thickness_m),
                        hot=bool(hot), bypass=bool(bypass), blend=float(flow.blend)),
            node_sections_m=dict(r_inlet=list(inlet_wh), inlet_mouth=list(inlet_mouth_wh),
                                 r_outlet=list(outlet_wh), outlet_mouth=list(outlet_mouth_wh),
                                 split=list(wh_area(split_area)),
                                 hot=list(hot_wh), bypass=list(bp_wh),
                                 evap=list(evap_wh), heater=list(heater_wh),
                                 filter=list(filt_wh)),
            topology="inlet: r->a->filter->b->c->mouth; outlet: r->a->evap->b->split->[bypass | hot core]->join->c->mouth",
            lengths_note=("branch lengths are explicit layout factors of outlet length "
                          "as declared in V6 reference topology"),
        ),
        cores=dict(
            evap=dict(area_m2=float(flow.evap.area_m2), thickness_m=float(flow.evap.thickness_m),
                      wh_m=list(evap_wh), porosity=float(flow.evap.open_area_ratio),
                      gap_m=float(max(flow.evap.fin_pitch_m - flow.evap.fin_thk_m, 1e-6))),
            heater=dict(area_m2=float(flow.heater.area_m2), thickness_m=float(flow.heater.thickness_m),
                        wh_m=list(heater_wh), porosity=float(flow.heater.open_area_ratio),
                        gap_m=float(max(flow.heater.fin_pitch_m - flow.heater.fin_thk_m, 1e-6))),
            filter=dict(area_m2=float(flow.filter.area_m2), thickness_m=float(flow.filter.thickness_m),
                        wh_m=list(filt_wh), porosity=float(flow.filter.open_area_ratio),
                        gap_m=float(max(flow.filter.fin_pitch_m - flow.filter.fin_thk_m, 1e-6))),
        ),
        microphone=dict(position_m=mic.tolist(), range_from_outlet_mouth_m=float(r_mic),
                        polar_deg=float(layout.mic_polar_deg),
                        frame="global coordinates; common to all paths",
                        exterior_proxy="baffled half-space proxies; exterior scattering ignored"),
        checks=checks,
        labels=dict(layout="layout_hypothesis", core="loop",
                    source_support="equivalent_virtual_support",
                    known_design="V5.1 DOE + fixed platform",
                    geometry_policy=policy,
                    geometry_evidence="reference_prior_no_cad_fluid_domain",
                    cad_fluid_domain="unresolved",
                    geometry_source_id="V60-LAYOUT-H1+geometry_structure@4e2f0a9"),
    )
    return graph.finalize()


def validate_geometry_graph(graph: GeometryGraph) -> tuple[bool, list[str]]:
    failed = [c["check"] + ": " + c.get("detail", "")
              for c in graph.checks if not c["ok"]]
    return len(failed) == 0, failed
