# Meshing

**Purpose:** reusable mesh strategies and mesh data independent of governing equations.

![Mesh workflow](figures/strategies.svg)

## Choose a strategy

| API | Use | Restrictions |
|---|---|---|
| RadialPrismMesher | Preferred periodic, isolated helical pin contours | Star-shaped solids, disjoint circular supports, uniform angular rays |
| SeededMesher / meshSeededVolume | Fitted planar sweep, optional contour inflation | Long harmonic rotation may invert sections |
| meshSeededSection / meshFittedSection | Direct X/Y/Z physical plane meshing | X/Y contour accuracy depends on sampling; transverse inflation only |
| meshCutVolume / meshPeriodicVolume | General implicit tetrahedra and matching periodic units | Slivers and wall error require independent checks |
| meshSection / meshVolume | Grid-clipped sections / voxel previews | Voxel staircase is not body-fitted |

Independent 2D solver planes are remeshed from geometry. Diagnostic prism-layer views show existing triangles; they are not new PDE meshes.

## Periodic prism construction

![Fixed angular rays](figures/fixedRay.svg)

| Step | Operation |
|---|---|
| 1 | Determine stationary support radii and exterior core spacing |
| 2 | Mesh exterior core with triangular sites; improve triangles |
| 3 | Intersect fixed rays with the rotating pin/wire contour; build radial transition and optional inflation rings |
| 4 | Select shared strip diagonals using quality across sampled planes |
| 5 | Join matching triangles as six-node linear prisms; verify positive Jacobians and connected topology |
| 6 | Match end nodes and faces; repeat a common period with shared seam nodes if requested |

![Triangle optimization](figures/refinement.svg)

Refinement accepts quality-directed smoothing, 2-to-2 edge flips and conforming bisection (at most once per parent per pass). Shared topology is required; no independent layer refinement that changes correspondence.

## Parameters

| Object / input | Meaning |
|---|---|
| BundleSeeds.pinCircumferentialPoints | Nominal pin angular density |
| wireCircumferentialPoints | Wire density target; radial strategy uses uniform-ray floor |
| wireBias | Density toward wire for harmonic strategy; must be 1 for fixed rays |
| fluidGapDivisor | Nominal exterior core size = g.minimumGap / divisor |
| minimumGapCells, maximumGapCells | Sampled gap targets; fixed-ray strategy audits, not enforced counts |
| axialPlanes | Uniform node planes including both endpoints; per unit when repeating |
| RadialPrismMesher.angularPoints, radialCells | Angular minimum and radial transition subdivisions |
| supportFraction | Fraction between solid reach and maximum disjoint support radius |
| chordTolerance, interiorPattern | Wall polygon tolerance and triangular/Cartesian sites |
| optimizeDiagonals | Compare annular strip diagonals across sampled planes |
| period, gapCheckStations, maxElements, minQuality | Repeat length, audit count, allocation cap, shape rejection |
| InflationZone.surface | Component name; pin/wire contour treated as one group |
| firstHeight, layers, growth, tangentialSpacing | Layer heights, count, progression and contour resolution |
| InflationZone.fromThickness | Set total H rather than first height |
| RefinementSettings.iterations, targetQuality | Pass budget and improvement target |
| maxFlips, maxSmooth, maxSplits, maxSplitFraction | Per-pass topology, smoothing and subdivision limits |
| maxAspectRatio, maxSizeRatio, maxElementSize, minEdge | Shape/size targeting and minimum edge guard |

![Inflation and core seed](figures/inflation.svg)

Fixed-ray inflation is radial, not exact wall-normal; secondary bridges and duct inflation are not supported by that strategy. The harmonic fitted approach supports isolated pin/wire contours and duct inflation. Higher-order curved geometry and mixed cell transitions are not implemented.

## Data and diagnostics

| API | Purpose |
|---|---|
| Mesh / SectionMesh / PrismMesh / TetMesh / VoxelMesh | Nodes, cells, surface tags; synthetic fromArrays for simplex/wedge tests |
| mesh.faceTopology() | Owner, neighbor, oriented faces, cell-face incidence |
| mesh.surface(...) / surfaceFaceIds(...) | Named physical patch entities |
| MeshField.fromMesh(...).onSurface(...) | Mesh-identity-checked nodal values; cell-to-wall reconstruction belongs to solver |
| PeriodicPair.fromMesh(...) | Match translated boundary nodes/faces; not a flow BC |
| couplePlanes(...) | Intersection interpolation for perpendicular sections; not conservative flow exchange |
| exportMesh / importMesh | CSV mesh, JSON metadata, geometry identity and tagged patches |
| qualityDiagnostics / plotTriangleQuality / plotPrismLayer | Shape, neighbor ratios, actual worst triangle / adjacent prism |
| plotting.plotSectionMesh / plotInflationLayers / plotMeshArchive | Mesh, layer and restart visualization |

![Actual worst triangle neighborhoods](../../../research/mesh_quality/plots/layerHotspots.svg)

Quality q=1 is ideal; q01 is the first percentile. Linear planar prism Jacobian positivity is checked analytically; shape mean ratio is sampled. Wall residual is an implicit-field residual, not exact Hausdorff distance. Record both geometry and shape fidelity. Thin inflation cells may be intentionally anisotropic.

## Source map

| File | Responsibility |
|---|---|
| __init__.py | Public meshing API |
| mesh.py | Mesh data and construction |
| topology.py | Common cell/face incidence |
| surfaces.py | Surface selection and tags |
| identity.py | Mesh identity, bound arrays |
| meshIO.py | CSV/JSON restart |
| settings.py | Reusable strategy/refinement configuration |
| csgMesh.py | General Boolean transverse sections and constant-section extrusion |
| meshSettings.py | Domain-aware 2D/3D strategy dispatch |
| seeds.py | Geometry-derived seed controls and gap probes |
| seededMesh.py | Seeded strategy entry functions |
| radialPrisms.py | Fixed-ray full-period prism generator |
| prisms.py | Connect matching planes into wedges |
| inflation.py | Fitted graded wall strips and harmonic sweep |
| fittedSection.py | Boundary-conforming 2D triangulation |
| sectionMesh.py | Grid-clipped sections and voxel previews |
| cutVolume.py | Implicit cut tetrahedra |
| interfaceQuality.py | Cut-node snapping |
| backgroundRefinement.py | Geometry-aware pre-cut bisection |
| refinement.py | Quality-directed smoothing and capped subdivision |
| triangleOptimization.py | Edge flips and shared strip diagonals |
| quality.py | Triangle/tet/wedge quality measures |
| periodic.py | Periodic patch correspondence |
| periodicVolume.py | Periodic tetrahedral stitching |
| planes.py | Perpendicular section interpolation |
| plotting.py | Geometry and mesh plotting |
| qualityHotspots.py | General element hotspots |
| layerQuality.py | 2D triangle and adjacent-prism quality maps |

## Specialized bundle mesh research example

~~~python
from numericalResearch.geometry import HelicalBundle, AxisPlane, exportGeometry
from numericalResearch.meshing import (
    BundleSeeds, RefinementSettings, RadialPrismMesher, SeededMesher,
    PeriodicPair, plotPrismLayer, exportMesh, importMesh
)

g = HelicalBundle(.00762, .010944, 0, .1016, .008,
                  wireDiameter=.0015, wireOverlap=.00015,
                  wrapPitch=.1016, junctionFill=.5)
seeds = BundleSeeds(pinCircumferentialPoints=96, wireCircumferentialPoints=8,
                    wireBias=1, fluidGapDivisor=6, axialPlanes=65)
strategy = RadialPrismMesher(seeds=seeds, radialCells=2,
    refinement=RefinementSettings(iterations=2, maxFlips=300, maxCollapses=100))
mesh = strategy.volume(g, period=.1016)
pair = PeriodicPair.fromMesh(mesh, "inlet", "outlet", (0,0,g.length))
plotPrismLayer(mesh, metric="prism")
exportGeometry(g, "geometry.json")
saved = exportMesh(mesh, g, "mesh")
restored = importMesh(saved, g)
# Independent geometry-derived longitudinal plane
mx = SeededMesher(seeds=seeds).section(g, AxisPlane("x", .004),
                                      sampleSpacing=.00025)
~~~

The example is a workflow, not a qualified mesh recommendation. The [mesh research study](../../../research/mesh_quality/README.md) records full-turn verification and wall-geometry limitations. New flow cases require their own mesh/time convergence.

## Sharp stepped annulus strategy

`GradedAnnulusMesher` in `steppedMesh.py` uses the common `InflationZone` height convention, `SectionMesh` (physical local r,z axes in y=0), `PrismMesh`, `CellTopology`, named patches and quality metrics. It explicitly handles changing active rings at exact shoulder planes, unlike fixed-topology helical sweeps. Angular resolution and reflection-symmetric diagonals are critical. See [the executed comparison](../../../benchmarks/003_stepped_annulus/graded/README.md).

| Reusable structured builder | Purpose |
|---|---|
| `structuredTriangles.py` | `rectangleTriangles(width, height, cellsX, cellsY)` with named edges |
| `annularPrisms.py` | `annularPrisms(innerRadius, outerRadius, length, radialCells, angularCells, axialCells)` with section and stations |
| `steppedMesh.py` | `GradedAnnulusMesher` meshes arbitrary piecewise-constant annular radius profiles, with grading and symmetric diagonal controls |

See [Benchmark 003 run.py](../../../benchmarks/003_stepped_annulus/run.py) for an explicit implementation example.

For rotationally periodic calculations, call `stencil = mesher.periodicStencil(geometry)` to explicitly build a local mesh. Pass that prebuilt stencil to `CompactPeriodicPrismFlow`; call `stencil.fullMesh()` only when full-domain geometry is needed. This keeps meshing and numerical assembly separate without changing the element discretization.

## Model mesh settings

Call `model.generateMesh(settings)`. The settings describe the requested output and contain the sizing, surface seeds, refinement and inflation controls; no separate mesher argument exists.

| Settings | Controls |
|---|---|
| PlanarMeshSettings | Independent physical plane, global size, named seeds, fitted or Boolean algorithm |
| StructuredPlanarMeshSettings | Rectangular subdivisions |
| AxisymmetricMeshSettings | Orthogonal radial and axial control-volume counts |
| MeshLayerSettings | Matching axial triangles, axial count/spacing, fitted sweep, inflation and refinement |
| PrismMeshSettings | Connect a previously generated matching layer stack |
| VolumeMeshSettings | Direct fitted or constant-section Boolean prism volume |
| AnnularPrismMeshSettings | Structured straight annulus prism counts |
| GradedMeshSettings | Concentric step mesh, meridional or 3D, optional periodic stencil |
| RadialMesh | Reduced radial pipe control volumes |

The fitted algorithm generates normal offset seed columns independently on each selected exposed pin, wire or duct patch. Accepted columns are protected through triangulation and adaptation; rejected columns are recorded. It does not impose structured strip connectivity. Independent 2D meshes cannot be connected automatically as prisms. Axial layer generation preserves topology across elevations using incremental harmonic deformation and Jacobian-checked subdivision.

```python
from numericalResearch import Model, Water
from numericalResearch.geometry import FluidDomain, StructuralDomain, Cylinder, PolygonSurface, HelicalWire
from numericalResearch.meshing import MeshLayerSettings, PrismMeshSettings, SurfaceSeed, InflationZone, RefinementSettings

length = .001
duct = FluidDomain("duct", PolygonSurface(.01, 6), length)
pin = StructuralDomain("pin", Cylinder(.002), length)
wire = StructuralDomain("wire", HelicalWire(.0023, .0008, .04,
    pinRadius=.002, junctionFill=1.), length)
model = Model(duct - (pin + wire), Water())
settings = MeshLayerSettings(
    size=.001, axialPlanes=5,
    surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=48),
                  SurfaceSeed(wire, circumferentialPoints=24),
                  SurfaceSeed(duct, pointsPerFace=20)),
    inflation=(InflationZone.fromThickness("wire", .00002, 2),),
    refinement=RefinementSettings(iterations=2, maxFlips=300),
)
layers = model.generateMesh(settings)
for layer in layers.layers:
    layer.plot(mode="quality", vmin=0., vmax=1.)
mesh = model.generateMesh(PrismMeshSettings(layers))
mesh.plot(mode="quality", transparentAbove=.3, vmin=0., vmax=1.)
```

`mesh.plot` documents its options: mesh or quality mode, metric, colormap, color limits, colorbar, high-quality cell transparency threshold, alpha, outlines, plotting face budget and axial layer selection. Quality transparency displays the exposed faces of the selected low-quality cell complex, including internal interfaces against omitted cells. A fitted sweep rejects inverted triangles or prisms; low but positive quality is reported against the requested target. no full-turn or general changing-topology 3D CSG guarantee. Mesh sizing targets are not exact final counts.

`gradingLevels` and `sizeGrowth` control the initial distance-based size field. The global target is approached away from locally fine boundary seeds. This sampled field and the adaptation budget are resolution targets, not strict global edge-size guarantees. Every accepted edge collapse is bounded by the specified maximum mesh size.

## Targeted helical sweep

`TargetedSweepSettings` composes `AngularDistribution`, `GapGrading`, `WakeSizing` and `TargetMeshQuality`. `TargetedRing` constructs conforming patch-normal pin and wire strips on shared annular connectivity; the stationary support rings in multi-pin cases are connected by the existing quality-directed Delaunay core with additional geometric gap/wake sizing. This is not a fully independent structured wire O-grid: patch junctions use the same connectivity and offsets can be backtracked. A geometric wake guide is a sizing prior, not a solved wake. The target metric uses prescribed independent wall-normal, circumferential and axial lengths. The physical Jacobian and conventional shape metrics are always recorded. This is an opt-in strategy and does not modify old mesh objects or solver discretizations. Use the mesh-only drivers of benchmarks 008/009 before invoking the separate steady solver. No mesh-only gate is evidence of thermal convergence.

### Staggered targeted rows

The targeted mesher now starts from alternating half-cell angular offsets, keeping the physical wall contour and stationary support interface fixed. Gap and inflation offsets are independent controls. The matched-count candidate search compares aligned, quarter-cell and half-cell offsets without changing the prescribed directional target metric. It rejects inverted sections and nodes inside solid contours; the final entire prism sweep is checked separately. Physical triangles approach equilateral shapes where directional spacings permit it; thin wall-normal layers are deliberately anisotropic. New angle figures show physical and metric minimum internal angles on a common 0–60 degree scale in wire-relative coordinates, at the tip clearance and both pin–wire side pockets. The pin–wire fused contact is not an open fluid gap. Existing quality, inflation, and gap figures are retained.

For curved wire-side pockets, stagger is measured by approximate physical arc distance on each nested offset contour, rather than blindly taking an angular midpoint. Both angular and arc variants are evaluated. Ring connectivity is canonically ordered with a same-row edge first; this makes the equilateral-reference basis consistent for aligned and staggered rings. Mean ratio and determinant are invariant to cyclic reordering, but sampled scaled Jacobian and reference-column nonorthogonality are not. The existing numerical thresholds remain unchanged, and the convention is recorded in the results. Angle-based metrics provide an independent permutation-invariant assessment.

### Constrained transition strips

For bundles, the original radial and axial cell-count targets are retained (a larger minimum transition-row count is optional). Optimization is applied after constructing the original complete sweep, so relocation cannot trigger extra axial subdivision or larger ring counts. The `RingTransition` policy compares the original radial mapping, constrained physical triangle mean-ratio optimization, and Cartesian contour-to-contour interpolation followed by optimization. Wall, all requested inflation rows, stationary support nodes and triangle connectivity are fixed. An inverse-square mean-ratio objective weights poor triangles; steps that invert triangles or materially worsen the minimum are rejected. A five-point axial coherence filter smooths relocation displacements. Candidate selection checks the exact determinant and sampled shape metrics for every prism in each affected ring, using the independent target metric; backtracking rejects harmful displacement amplitudes. The full sweep still requires its original gates. This does not guarantee equilateral triangles or thermal convergence. No CFD solve is needed.

### Phase-coherent contour triangulation

The bundle strategy compares independent reference contour arc-length maps with the original polar mapping. The local density pattern follows the wire phase while the outer support is stationary; the mapping is periodic in azimuth and does not impose a half-turn of shear between a narrow rotating ring and a fixed ring. Cartesian interpolation of the staggered inflation and support contours is tested in the intervening rows. `PhaseStripTopology` selects a monotone closed-loop triangulation by dynamic programming over a narrow band of candidate edges, using mean-ratio scores and exact signed-area minima over every interval of the design phase batch. This fixes the connectivity for the whole prism sweep. It accepts unequal contour counts, but this benchmark integration retains equal counts to isolate the effects of coordinates and connectivity. All actual volume elements are subsequently checked with the original acceptance gates. New figures show the matched-count topology trials and actual node trajectories, including decay of motion to the stationary interface. The arc-aware metric differentiates the contour map and tapered angular density; Cartesian transition directions use an approximate geometric target, not a fitted edge metric. No CFD solution is run.

### Hex-dominant phase-coherent recombination

`QuadRecombination` takes a complete prism sweep and its ring-node addresses. It performs maximum-cardinality, quality-weighted pairing of triangles within each radial strip, using both independent prescribed source metrics and the complete swept-hex determinant. The stationary core and unmatched cells remain wedges. The hybrid candidate preserves section boundary edges, active corner nodes and volume. `sweptHexQuality` uses exact positivity for planar-ended trilinear hexes and sampled shape metrics. `hybridAssembly` compares scalar mass and diffusion CSR assembly with separate homogeneous blocks; it is not the mixed fluid solver. `curvedWallExperiment` evaluates geometry-only quadratic wall faces, with shared projected midpoints, without creating field DOFs. Curved volume Jacobian and mixed pressure/thermal conservation qualification are outstanding. Existing prism mesh and flow execution remain unchanged.

### Direct structured and curved-volume research

`StructuredSweep` independently samples intermediate contours of the retained phase-aware meshes. It preserves wall and stationary interface nodes, generates direct quads at equal row counts when all swept shape gates pass, and otherwise generates phase-consistent triangular strips. It rejects nonnested contours, changed boundary/volume and interior nodes inside solid. The source target metric is sampled by nearest source cell in each strip and axial slab, rather than fitted to the candidate. `CurvedWedgeMap` adds shared edge geometry corrections to the linear wedge interpolation; its T6/Q8 geometry traces retain six field unknowns and are screened at a full-volume sample grid. The concentric exact screw audit independently tests axial coarsening. These experimental tools do not replace the production prism solver; geometry accuracy and scalar AMG-CG timing are not local cooling validation.

### Continuous cubic sweep research

`CubicSweep` retains the transverse geometry nodes and uses cubic axial trajectories. The degree-six planar-wedge determinant is bounded using Bernstein coefficients and local de Casteljau subdivision. `coherentCurvature` projects axial wall samples and propagates displacements into the adjacent radial rows without moving the original geometry planes or stationary support interface. `sweptGeometryAudit` evaluates the unchanged source metric on curved derivatives. The current three-pin geometry has positive determinant bounds and improved wall residual, but fails the independent metric gate. `AxialOrderStudy` provides direct scalar P1/P2 manufactured diffusion assembly over fine geometry, not a production flow solver.


## Research: curved quadratic offset meshes

`offsetContourMesh.buildPinPatch` accepts a Pin with or without a Wire and optional angular bias; `circularOffset.buildCircularSection` builds conforming mixed Q8/T6 in a concentric circular duct, with exact screw sweep via `buildSweptSection`. Independent axial P2 yields 24/18 field-node volume cells. The production linear CFD solver does not yet consume this mesh. See [regression](../../../benchmarks/offsetRegression/README.md).
