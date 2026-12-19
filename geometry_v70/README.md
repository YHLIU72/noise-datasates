# geometry_v70 — V7.0 geometry status and reduced reference-prior graph

This directory implements the P1-01 geometry deliverable of the V6 review / V7
plan. It separates what is actually available from CAD from what remains a
modelling hypothesis.

## Evidence available

| Source | Commit | What it contains | What it does NOT contain |
|---|---|---|---|
| `geometry_structure/README.md`, `geometry_structure.json`, `geometry_*.csv` | `4e2f0a9` | Solid/structure inventory of 23 CAD files (4.69 GB): solid counts, solid volumes/areas, bounding boxes, import/remesh attempt outcomes, assembly coordinate notes (mm) | A closed, defeatured **air** domain; fluid volume/wetted area; registered duct cross-sections or port faces; a meshable fluid geometry |
| `V60-LAYOUT-H1` (`src/v51/geometry/factory.py`, `src/v51/configs/platform.py`, docs/25) | `1962a08` / `7d605f9` | Frozen reference-prior platform layout: rectangular cavity box, duct lengths/areas, equivalent panel, single baffled microphone, virtual source supports | CAD measurement; real product dimensions |
| `src/v70/geometry/graph.py` | working tree | Per-run parametric geometry graph with explicit labels | CAD-conforming geometry |

The CAD report is explicitly a solids/structure report: for example `keti.stp`
is reported as 14 `MANIFOLD_SOLID_BREP` solids whose positive volumes sum to
3,536,420.9 mm³. Those volumes are material solids, **not** the air volume, and
the full assembly `CATPart` files could not be imported as a single closed
fluid domain. Therefore `cad_fluid_domain = "unresolved"` and all per-run
graphs carry `geometry_evidence = "reference_prior_no_cad_fluid_domain"`.
No solid volume or bounding box was relabelled as air volume.

## Files

- `platform_graph.json` — reduced fluid-network graph for the representative
  platform (`I13_B5`, seed 2026 layout), following the Appendix E JSON contract.
  Nodes: rectangular `cavity_main` (air volume 0.032551 m³, wetted area
  0.621 m², **hypothesized** box), `ambient_inlet`, `ambient_outlet`. Ports:
  four rectangular duct faces. Edges: reduced straight inlet/outlet ducts with
  section series (filter and evaporator gross areas inserted; Y-branch lumped).
  Every object is `reference_prior` with an explicit `source_id`; unresolved CAD
  items are listed under `unresolved_objects`.
- `sources.csv` — source list with commit/type/status.
- `parameters.csv` — real/prior/unknown parameter register (no `cad_measured`
  fluid parameter is claimed).
- `validation.json` — output of `tools/v70_geometry_contract.py`.
- `src/v70/geometry/platform.py` — loader/validator; `geometry_labels()`
  supplies the labels embedded in every V7 run's geometry graph and manifest.

## Validation result

```
python tools/v70_geometry_contract.py geometry_v70/platform_graph.json
```

returns `SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION` (3 nodes, 4 ports, 2 edges; all
9 objects marked `reference_prior`). This proves only that the reduced graph
satisfies the Appendix E contract, not that it matches the real product.

## Remaining unresolved geometry defects (honest list)

1. No closed CAD fluid domain, real cavity air volume, wetted area, or leaks.
2. No registered duct centerlines, 3D bends, contractions/expansions, or
   hot/bypass Y-junction sections from CAD; the outlet edge lumps the branches.
3. Panel boundary is a separate equivalent simply-supported structural model,
   not a CAD-identified plate with real ribs/mounts.
4. Volute/tongue/impeller real clearances and source support locations remain
   layout hypotheses/simplified parametric geometry.

To close these, a CAD defeaturing/fluid-volume extraction step (solid union,
cap openings, volume meshing, section extraction) is required; that work is
outside the present Python/NumPy environment and was not fabricated here.
