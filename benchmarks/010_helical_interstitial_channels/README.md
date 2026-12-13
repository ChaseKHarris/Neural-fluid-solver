# 010 — Helical interstitial channels

**Status: parametric geometry and prototype meshes exercised; CFD reference pending.**

## Problem

![Cross-section and helical attachment definition](case.svg)

Benchmark 009 with one 1 mm transverse circular attachment per pin; all attachments share the same clocking angle at each axial station. Fluid is the enclosure minus the union of pins and attachments.

| Parameter | Value |
|---|---:|
| Pin diameter / triangular pitch | 50.8 / 51.8 mm |
| Number of pins | 7 |
| Outer inside diameter / axial length | 156.4 / 2000 mm |
| Attachment diameter | 1 mm |
| Attachment overlap into parent | 0.1 mm |
| Minimum conservative fluid clearance | 0.1 mm |
| Axial wrap pitch / starting clocking | 200 mm / 0° |

The overlap is deliberately introduced to avoid point tangency and closure of the original 1 mm gap; the lead was selected for this benchmark, not specified by the user. The attachment is defined by circular XY sections, not the normal-plane diameter of a true swept wire.

**BCs:** Same water properties, time-varying inlet and pressure outlet as [009](../009_transient_turbulent_interstitial_channels/README.md). No slip; 500 W/m² inward heat flux on exposed pin and attachment surfaces, adiabatic enclosure. Proposed unsteady RANS k–ω SST. Evaluate geometry fidelity and mesh quality, transient crossflow, turbulence, thermal transport and pressure drop. CFD source not yet implemented.

## Mesh verification

Two transverse planes were previewed and meshed using polygon-clipped constrained Delaunay triangles (10 µm chord tolerance).

| z (mm) | Target spacing (mm) | Triangles | Connected components | Minimum triangle quality* |
|---:|---:|---:|---:|---:|
| 0 | 0.8 | 19,490 | 1 | 3.93e-4 |
| 0 | 0.4 | 69,090 | 1 | 4.01e-14 |
| 50 | 0.8 | 19,506 | 1 | 3.93e-4 |
| 50 | 0.4 | 69,106 | 1 | 4.01e-14 |

![Actual narrow-gap triangle mesh from the 0.4 mm section](meshDetail.svg)

Area/perimeter error relative to the polygon is below 2e-15. Severe sliver cells require improvement before numerical use. *Quality 1 = equilateral, 0 = degenerate. This is not convergence to an exact curved geometry or flow solution.

| Volume prototype | Transverse / axial target spacing (mm) | Active hexahedra | Face-connected components |
|---|---:|---:|---:|
| Full 2 m length | 1 / 20 | 503,500 | 10 |
| First 200 mm turn | 0.5 / 5 | 804,944 | 1 |

Voxel classification is a stair-step geometry approximation. Coarse full-length mesh has false disconnections and fails topology acceptance; the shorter fine mesh is connected but does not establish narrow-gap fidelity. Neither is a body-fitted reference mesh.

## Reproduce

```bash
python -m pip install -e ".[dev]"
python benchmarks/010_helical_interstitial_channels/run.py --output helical-mesh-results
python -m pytest -q tests/testSectionedMesh.py
```

The thin runner uses [geometry](../../src/numericalResearch/geometry/helicalBundle.py), [meshing](../../src/numericalResearch/meshing/sectionMesh.py), [plotting](../../src/numericalResearch/meshing/plotting.py) and [study workflow](../../src/numericalResearch/benchmarks/helicalMeshStudy.py). See the [API guide](../../docs/sectionedGeometry.md) for all parameter definitions and examples. [Input](case.json) · [Executed mesh evidence](meshVerification.json).

Three targeted tests passed locally, including all three enclosure shapes. The runner generates actual mesh and selected-plane plots. Full package suite was not run.


## Component and junction verification

The source now constructs seven independently identifiable Pin objects, each with an optional Wire, and one Duct. The mesh retains exposed fluid-facing boundary entities by component ID. The six targeted section/volume and component tests passed locally, including independent mesh associations, combined selection, extraction of synthetic nodal histories, and exhaustive voxel boundary-face assignment on a short crop. Voxel surface assignment is approximate. The original four section mesh counts were reproduced exactly after the refactor; every exposed section edge was assigned to a component. The 804,944-cell first-turn voxel mesh also reproduced its previous active-cell and connectivity counts; all seven wires had 590–624 associated nodes, and the mesh retained 206,392 total boundary faces.

![Original, partial and full wire-to-pin junction fill](junctionFill.svg)

The original benchmark definition is unchanged (`junctionFill=0`). The revised fill is constructed from tangents to the wire that terminate at their first intersection with the pin. At full fill, the limiting tangent is common to both circles. At z = 0, a 0.1 µm chord tolerance gives the following geometry-only sensitivity for the seven-pin bundle:

| junctionFill | Fluid area (mm²) | Reduction vs original (%) |
|---:|---:|---:|
| 0 | 5018.612 | 0 |
| 0.25 | 5018.536 | 0.00152 |
| 0.40 | 5018.306 | 0.00609 |
| 0.50 | 5017.994 | 0.01232 |
| 0.75 | 5015.806 | 0.05592 |
| 1.00 | 4995.036 | 0.4698 |

The full fill is a common-tangent bridge, not a fillet radius. It removes the reentrant junction but does not prove mesh quality or flow equivalence. The revised intermediate fills have not undergone a mesh-quality convergence study; grid-clipping slivers remain an open issue. Nine targeted regression tests passed, including analytical tangency at eight nonzero fill factors, first-hit pin intersection, monotonic geometry area, and surface tagging at fill 0.4. See [component and result-query examples](../../docs/sectionedGeometry.md).

## Pin addresses

![One-based ring and position addressing](pinAddresses.svg)

Center: (1,1). Ring 2 position 1 is at +60°; positions increase counterclockwise. `pinAt(ring, position)` retrieves a pin; `pinsInRing(ring)` returns the ordered ring. Existing names and legacy tuple order are preserved. Pitch and lattice rotation remain configurable.

## Reference solution

Pending quality-controlled 2D/3D meshing, boundary-patch assignment, transient incompressible and turbulent thermal-flow solver, and numerical convergence. No fluid solution is claimed.
