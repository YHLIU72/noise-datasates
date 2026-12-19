"""Load and validate the V7 reference-prior geometry contract graph.

The graph in ``geometry_v70/platform_graph.json`` follows the Appendix E
contract.  Validation is a schema/connectivity check only; all objects remain
labelled ``reference_prior`` because no closed CAD air domain was extracted
from the solid-only CAD structure report.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np


def load_platform_graph(path: str | Path | None = None) -> dict:
    if path is None:
        path = Path(__file__).resolve().parents[3] / "geometry_v70" / "platform_graph.json"
    return json.loads(Path(path).read_text(encoding="utf-8"))


def validate_platform_graph(g: dict) -> dict:
    """Appendix-E JSON contract validation (no geometric inference)."""
    if g.get("units") != "SI" or not g.get("coordinate_frame"):
        raise ValueError("units/frame required")
    nodes, ports, edges = g["nodes"], g["ports"], g["edges"]

    def index(rows):
        out = {x["id"]: x for x in rows}
        if len(out) != len(rows) or any(not k for k in out):
            raise ValueError("duplicate or empty ID")
        return out

    N, P, E = index(nodes), index(ports), index(edges)
    if not N or not P:
        raise ValueError("empty fluid network")
    status = {"cad_measured", "cad_derived", "reference_prior", "unresolved"}

    def provenance(x):
        if x.get("status") not in status or not x.get("source_id"):
            raise ValueError("missing provenance for " + x["id"])

    def positive(v, label):
        v = float(v)
        if not np.isfinite(v) or v <= 0:
            raise ValueError(label)
        return v

    def vec(v, label):
        a = np.asarray(v, float)
        if a.shape != (3,) or not np.isfinite(a).all():
            raise ValueError(label)
        return a

    for n in nodes:
        provenance(n)
        if n["kind"] not in ("cavity", "duct_junction", "external"):
            raise ValueError("unknown node type")
        if n["kind"] == "cavity":
            if n["status"] == "unresolved":
                raise ValueError("unresolved cavity cannot be solved")
            positive(n["air_volume_m3"], "air volume")
            positive(n["wetted_area_m2"], "wetted area")
            if n.get("volume_definition") != "fluid_domain":
                raise ValueError("do not use solid volume or bounding box")
    for p in ports:
        provenance(p)
        if p["node_id"] not in N:
            raise ValueError("unknown port node")
        if p["status"] == "unresolved":
            raise ValueError("unresolved port cannot be solved")
        vec(p["center_m"], "port center")
        normal = vec(p["normal"], "port normal")
        if not np.isclose(np.linalg.norm(normal), 1.0, atol=1e-6):
            raise ValueError("unit normal required")
        positive(p["area_m2"], "port area")
        positive(p["perimeter_m"], "port perimeter")
    seen = set()
    for e in edges:
        provenance(e)
        a, b = e["from_port"], e["to_port"]
        if a not in P or b not in P or a == b or P[a]["node_id"] == P[b]["node_id"]:
            raise ValueError("invalid connectivity")
        if a in seen or b in seen:
            raise ValueError("reused port; use explicit junction and distinct faces")
        seen.update([a, b])
        positive(e["length_m"], "length")
        if e["status"] == "unresolved":
            raise ValueError("unresolved edge cannot be solved")
        s = np.asarray(e["section_s_m"], float)
        A = np.asarray(e["section_A_m2"], float)
        per = np.asarray(e["section_P_m"], float)
        if (s.ndim != 1 or len(s) < 2 or s.shape != A.shape or s.shape != per.shape or
                not all(np.isfinite(x).all() for x in (s, A, per)) or
                np.any(np.diff(s) <= 0) or np.any(A <= 0) or np.any(per <= 0)):
            raise ValueError("invalid section series")
        if not np.isclose(s[0], 0.0, atol=1e-8) or not np.isclose(
                s[-1], e["length_m"], rtol=1e-6, atol=1e-8):
            raise ValueError("section reference length mismatch")
        if (not np.isclose(A[0], P[a]["area_m2"], rtol=0.02) or
                not np.isclose(A[-1], P[b]["area_m2"], rtol=0.02)):
            raise ValueError("area mismatch at port; define contraction edge explicitly")
    if seen != set(P):
        raise ValueError("unconnected ports; closed/leak boundary requires explicit model before solving")
    return {
        "nodes": len(N), "ports": len(P), "edges": len(E),
        "prior_objects": [x["id"] for x in nodes + ports + edges
                          if x["status"] == "reference_prior"],
        "status": "SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION",
    }


def geometry_labels() -> dict:
    return {
        "geometry_evidence": "reference_prior_no_cad_fluid_domain",
        "cad_fluid_domain": "unresolved",
        "geometry_source_id": "V60-LAYOUT-H1+geometry_structure@4e2f0a9",
    }
