# 010 — Helical interstitial channels

**Status: secondary junctions, axis-normal sections, adaptive crops, and a full-length periodic mesh exercised. Full-length mesh rejected; CFD reference pending.**

## Problem

![Cross-section and helical wire definition](case.svg)

Benchmark 009 with a distinct 1 mm transverse circular wire attached to each of the seven pins, all sharing one helical phase. The fluid domain excludes the union of pins and wires. The wire/pin junction uses a 50% wire-tangent fill.

| Parameter | Value |
|---|---:|
| Pin diameter / triangular pitch | 50.8 / 51.8 mm |
| Pins | 7 |
| Duct ID / length | 156.4 / 2000 mm |
| Wire diameter / overlap | 1 / 0.1 mm |
| Conservative minimum gap | 0.1 mm |
| Wire pitch / starting clocking | 200 mm / 0° |
| Junction fill | 0.5 |
| Secondary gap tolerance / fill | 0 / 0 (disabled in baseline) |

![Junction fill geometry](junctionFill.svg)

![Pin ring addresses](pinAddresses.svg)

**BCs:** Same constant-property water, oscillatory inlet and pressure outlet as [009](../009_transient_turbulent_interstitial_channels/README.md). No slip, 500 W/m² inward heat flux on exposed pins and wires, adiabatic duct. Proposed unsteady RANS k–ω SST; CFD source not yet implemented. Evaluate mesh quality, transient crossflow, turbulence, heat transfer and pressure loss. The wire is defined by circular transverse sections, not normal-plane circular sweep.

## Mesh verification

**2D method:** global Delaunay triangulation with recovered polygon boundary segments, snapped coordinates, and numerical near-collinear triangle removal. Chord tolerance 10 µm. All four sections are connected; relative area disagreement with the polygon is less than 8e-12. The new meshes are for fill 0.5, not the previously archived fill-0 geometry.

| z (mm) | Target spacing (mm) | Nodes | Triangles | Minimum quality* |
|---:|---:|---:|---:|---:|
| 0 | 0.8 | 9858 | 17234 | 0.00826 |
| 0 | 0.4 | 35066 | 65482 | 0.01944 |
| 50 | 0.8 | 9856 | 17230 | 0.01104 |
| 50 | 0.4 | 35065 | 65480 | 0.01921 |

*Mean-ratio quality: 1 ideal, 0 degenerate. Improvement over the old grid-clipping prototype is not a mesh convergence or qualification result; low-quality triangles remain.*

**3D method:** split structured background cells into tetrahedra, clip by the piecewise-linear implicit fluid field, share edge-intersection nodes, triangulate clipped faces consistently, and check face connectivity, positive volume and manifold topology. The resulting boundary is fitted to the interpolated field, not the exact curved geometry. Surface names include the duct, individual pins and wires, inlet/outlet and crop faces.

| Region | Target spacing transverse / axial (mm) | Tetrahedra | Face-connected regions | Min quality |
|---|---:|---:|---:|---:|
| Full cross-section, z = 0–10 mm | 1 / 5 | 189884 | 10 | 1.75e-4 |
| Full cross-section, z = 0–1 mm | 0.5 / 1 | 250111 | 1 | 6.56e-6 |
| Local 4 × 4 mm junction crop, z = 0–1 mm | 0.15 / 0.25 | 13777 | 1 | 7.32e-4 |

The coarse full-section volume fails connectivity; the finer short volume and local crop are connected but do not establish accuracy at the 0.1 mm gap. All are prototypes. A subsequent full-length periodic mesh was generated; see the adaptive verification below. These earlier numbers are historical pre-adaptive mesh results. No mesh or CFD convergence is claimed.

## Restart and verification

The geometry is exported as expanded component JSON, and each mesh as CSV node/element/surface data with a JSON manifest, geometry fingerprint and payload checksums. The four section and three short/cropped volume archives were generated and reloaded locally. Twelve targeted regression tests passed, including exact round-trip arrays for all supported types and rejection of mismatched geometry or modified payloads. Full repository tests not run.

```bash
python -m pip install -e ".[dev]"
python benchmarks/010_helical_interstitial_channels/run.py --output helical-mesh-results
python -m pytest -q tests/testMeshPersistence.py tests/testWireTangencyAndLattice.py tests/testComponentSurfaces.py tests/testSectionedMesh.py
```

The runner writes geometry previews, actual mesh plots, geometry.json, per-mesh CSV archives, and meshVerification.json to a new directory. The executed large-volume archives were completed in a separate invocation after the combined run exceeded the session limit. Restart without remeshing:

```python
from numericalResearch.geometry import importGeometry
from numericalResearch.meshing import importMesh
from numericalResearch.meshing.plotting import plotSectionMesh, plotTetMesh

g = importGeometry("helical-mesh-results/geometry.json")
m = importMesh("helical-mesh-results/section-0-0.0004", g)
plotSectionMesh(m)
v = importMesh("helical-mesh-results/volume-2", g)
plotTetMesh(v)
print(g.pinAt(1,1).wire.surface(m).nodeIds)
```

[Inputs](case.json) · [Executed verification](meshVerification.json) · [Source API guide](../../docs/sectionedGeometry.md)


## Adaptive geometry and meshing verification

Secondary junction sensitivity: gap tolerance 0.15 mm, fill 0.5. The primary geometry and baseline remain unchanged. Four neighbor bridges activate at z = 0 and 1 mm, and none at 3 or 10 mm. At z = 1 mm the transverse fluid polygon has five components versus one in the baseline. Closing near-gaps changes connectivity and must be a deliberate modeling decision; the threshold activation can be discontinuous along z. The 3D implicit field and transverse section classification include the same bridges.

### Three-axis planes

| Plane | Triangles | Resolved section components | Min mean-ratio quality |
|---|---:|---:|---:|
| X = 26 mm (full 2 m) | 15,045 | 3 | 0.01449 |
| Y = 1 mm (full 2 m) | 4,284 | 24 | 0.13605 |
| Z = 10 mm | 3,481 | 1 | 0.04376 |

X/Y geometry is sampled at 1 mm, with 4 mm target element spacing. The longitudinal polygons are approximate and not resolved at the 0.1 mm minimum gap. The component counts refer to the selected 2D polygons, not the full 3D volume. The Z mesh has two post-cut refinement loops. The perpendicular X/Z intersection yielded 93 fluid-line samples with verified barycentric nodal weights for both meshes.

### Local 3D adaptation

A 4 × 4 × 1 mm junction crop starts with 0.25 mm transverse and 0.5 mm axial background spacing. Refine background tetrahedra near walls by conforming longest-edge bisection, sampling the original geometry at the added nodes; then cut and apply two quality-aware smoothing/splitting loops. The wall spacing target is 0.1 mm and the wall band multiplier 0.8.

| Background iterations | Tetrahedra | Connected components | Min quality | 1st percentile quality |
|---:|---:|---:|---:|---:|
| 0 | 3,587 | 2 | 7.31e-5 | 0.03333 |
| 2 | 11,456 | 1 | 1.42e-4 | 0.01496 |
| 4 | 22,587 | 1 | 5.83e-5 | 0.01109 |

Connectivity improved, but quality did not converge monotonically; sliver elimination remains open. Target spacing does not guarantee a particular gap resolution.

### Full-length periodic trial — rejected

The 200 mm periodic cell was stitched ten times, sharing seam nodes and validating seam connectivity. At coarse 4 mm transverse / 20 mm axial background spacing, the complete 2 m domain has 378,822 nodes, 1,436,000 tetrahedra, and 280,224 boundary faces. All 1,022 seam nodes match exactly. However, there are 18 face-connected components and the minimum quality is 2.97e-12. This is a rejected prototype, not a mesh suitable for CFD. A high-quality, gap-resolved full-length mesh has not yet been achieved. Adaptive seam equivalence must be checked again whenever the periodic-cell mesh is refined.

### Reproduce and restart

```bash
python benchmarks/010_helical_interstitial_channels/run.py --adaptive --output adaptive-mesh-results
# Optional full-length coarse diagnostic (not a reference solution)
python benchmarks/010_helical_interstitial_channels/run.py --adaptive --full-volume --output adaptive-full-results
python -m pytest -q tests/testAdaptiveMeshing.py tests/testMeshPersistence.py tests/testWireTangencyAndLattice.py tests/testComponentSurfaces.py tests/testSectionedMesh.py
```

The 3 plane and 3 crop meshes were generated, exported and reloaded, and plots regenerated from saved files; the periodic trial was executed separately. Sixteen targeted tests passed in isolated local source modules (not the full repository suite). Mesh schema v2 records the plane axis and coordinate; old v1 archives must be regenerated. The new [adaptive verification evidence](adaptiveVerification.json) and [API guide](../../docs/sectionedGeometry.md) record the numerical results and controls.

## Reference solution

Pending qualified three-dimensional mesh, incompressible momentum/pressure, energy and turbulence implementations and temporal/spatial convergence. No fluid solution has been computed.
