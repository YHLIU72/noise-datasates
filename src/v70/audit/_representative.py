"""Build two deterministic representative V6 cases for audit scripts."""
from __future__ import annotations

from ..dataset.study import StudyConfig, _cfg_dict, _build_designs
from ..dataset.worker import worker_init, worker_task
from ...v51.configs.platform import CONDITIONS
from ...v51.geometry.factory import build_geometry, build_flow


def build_representative_cases(seed: int = 2026):
    cfg = StudyConfig(role="main", seed=seed, verbose=False)
    worker_init(_cfg_dict(cfg))
    designs, _ = _build_designs(cfg)
    d = next(x for x in designs if x["design_id"] == "I13_B5")
    out = []
    for cid in (2, 6):
        cond = next(c for c in CONDITIONS if int(c["cond_id"]) == cid)
        r = worker_task(dict(
            design=d, cond=dict(cond), unit_index=1, replicate=0, role="main",
            flags={"diagnostic_return_objects": True,
                   "save_control_spectrum": False}))
        if r.get("rejected"):
            raise RuntimeError(f"representative case I13_B5/C{cid} rejected: {r['rejection']}")
        geom, volute, ok, note = build_geometry(d, "fixed_platform_crossed")
        flow = build_flow(d, cond, geom, volute, "fixed_platform_crossed")
        out.append(dict(
            case=r["case"], op=r["op"], local=r["local"], row=r["row"],
            ref=r["ref"], tones=r["tones"], graph_dict=r["graph_dict"],
            mask_global=int(r["row"].get("validity_flags_global", 0)),
            flags=r["flags"], v51_core_evap=flow.evap,
        ))
    return out[0], out[1]
