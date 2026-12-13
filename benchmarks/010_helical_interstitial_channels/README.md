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

## Reference solution

Pending quality-controlled 2D/3D meshing, boundary-patch assignment, transient incompressible and turbulent thermal-flow solver, and numerical convergence. No fluid solution is claimed.
