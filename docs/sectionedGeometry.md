# Sectioned geometry and meshing API

All lengths are SI metres and clocking angles are degrees. Geometry is independent of the meshing strategy. The common sectioned geometry interface requires `bounds` (xmin,ymin,zmin,xmax,ymax,zmax), `section(z,chordTolerance)` (valid Shapely polygon or multipolygon), and `contains(xy,z)` (vectorized Boolean classification). Any geometry implementing that contract can use these mesh functions, including unwrapped bundles (`wireDiameter=0`). This is not a general CAD/B-rep interface. Existing radial/rectangular and circularBundle APIs are retained unchanged.

```python
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing import meshSection, meshVolume
from numericalResearch.meshing.plotting import (
    plotGeometry, plotSection, plotSectionMesh, plotVolumeMesh
)
from dataclasses import replace

g = HelicalBundle(
    pinDiameter=0.0508, pinPitch=0.0518, rings=1,
    length=2.0, outerShape="circle", outerSize=0.0782,
    outerClockingDeg=0, latticeClockingDeg=0,
    wireDiameter=0.001, wireOverlap=0.0001,
    wrapPitch=0.2, wireClockingDeg=0, handedness=1,
)
# Select/preview the plane before generating a mesh.
z = 0.05
plotGeometry(g, selectedZ=z)
plotSection(g, z)
m = meshSection(g, z, spacing=0.0008, chordTolerance=1e-5)
plotSectionMesh(m)
print(m.metrics)

# Optional 3D prototype over a selected axial range.
v = meshVolume(g, transverseSpacing=0.0005, axialSpacing=0.005,
               zRange=(0, 0.2))
plotVolumeMesh(v, layer=0)
print(v.metrics)
# Smaller cropped 3D visualization; crop coordinates are in metres.
crop = meshVolume(g, transverseSpacing=0.0002, axialSpacing=0.001,
                  zRange=(0, 0.01), xyBounds=(0.023,-0.003,0.029,0.003))
plotVolumeMesh(crop)

# The polygon enclosure uses an apothem, not a circumradius.
hexGeometry = replace(g, outerShape="hexagon", outerSize=0.0782)
triangleGeometry = replace(g, outerShape="triangle", outerSize=0.0782)
plotSection(hexGeometry, z)
plotSection(triangleGeometry, z)
```

## Parameter definitions

| Geometry parameter | Definition |
|---|---|
| pinDiameter, pinPitch | Pin diameter and triangular lattice center spacing |
| rings | Complete hexagonal lattice rings: 0=1 pin, 1=7, 2=19 |
| length | Axial extent |
| outerShape, outerSize | Circle/triangle/hexagon; radius or polygon apothem |
| outerClockingDeg, latticeClockingDeg | First polygon side normal and lattice rotation relative to +x |
| wireDiameter, wireOverlap | Attachment diameter in XY plane, radial overlap into parent |
| wrapPitch, wireClockingDeg, handedness | Axial length per turn, common initial angle, ±1 rotation direction |

The sectioned geometry uses circular transverse wire sections, not the exact normal cross-section of a swept circular solid. Fluid is the enclosure minus the union of pins and attachments at each z. A positive overlap or junction fill is required for robust attached-solid topology; configurations that could close the conservative clearance bound are rejected. See component model and junction simplification below.

## Mesh controls and diagnostics

- `meshSection`: z selects a transverse plane; spacing sets maximum background square side length; chordTolerance approximates curved boundaries; maxGridCells caps allocation.
- `meshVolume`: transverseSpacing and axialSpacing control structured cells independently; zRange and xyBounds optionally crop the volume; maxGridCells caps background cell count.
- `plotGeometry` highlights a selected axial plane on a 3D outline preview; `plotSection` previews the fluid polygon. `plotSectionMesh` displays actual triangles, optionally zoomed with limits in mm. `plotVolumeMesh` displays actual voxel layers or cropped 3D cells. All return Matplotlib figures.
- Section meshes include points, triangle connectivity, boundary edges and area/perimeter/topology/quality metrics. Volume meshes include face arrays, active-cell mask, layerwise node/hex connectivity and face-connected component count.
- 2D meshes conform to polygonal boundaries, but grid clipping may produce severe slivers. No quality guarantee. The 3D mesh is a center-classified staircase approximation, not a body-fitted or cut-cell discretization. It can falsely close or open gaps. Neither method has been qualified for CFD in the helical benchmark; quality-controlled physical boundary representation, mesh quality improvement and body-fitted/cut-cell volume methods remain open. The grid-clipping meshSection method remains transverse; meshFittedSection now supports all three axis-normal planes. Arbitrary oblique cuts are not implemented.

See [Benchmark 010](../benchmarks/010_helical_interstitial_channels/README.md) for executed geometry and mesh diagnostics.


## Object-oriented components and surface queries

The immutable `BundleGeometry` owns a tuple of `Pin` objects and one `Duct`. A pin optionally owns a distinct `Wire`; IDs are stable and unique within the assembly. The `HelicalBundle` class is a convenient lattice factory. For mixed pins, construct `BundleGeometry` explicitly or use `withPinWire` to return a new assembly. An independently clocked wire is allowed only when a conservative all-phase clearance bound is positive; independently phased pairs can require wider spacing.

```python
from numericalResearch.geometry import Pin, Wire, Duct, BundleGeometry, HelicalBundle
from numericalResearch.meshing import meshSection
from numericalResearch.meshing.plotting import plotSurface, plotSurfaceHistory

g = HelicalBundle(.0508, .0518, 1, 2., .0782,
                  wireDiameter=.001, wireOverlap=.0001,
                  wrapPitch=.2, junctionFill=.5)
# No change to g itself; remove a wire from the central pin in a new assembly.
mixed = g.withPinWire(0, None)
p = g.pins[0]
w = p.wire
m = meshSection(g, z=.05, spacing=.0008)
pinPatch = p.surface(m)
wirePatch = w.surface(m)
ductPatch = g.duct.surface(m)
combined = p.surface(m, includeWire=True)
# Alternative selection by multiple component objects or names:
selection = m.surface(p, w, g.duct)
print(pinPatch.nodeIds, pinPatch.facets, pinPatch.coordinates)
plotSurface(m, [p, w])
```

When a solver eventually supplies a global nodal temperature field on this exact mesh, use `pinPatch.values(T)` to get the pin's values or `pinPatch.values(T_history)` for an array shaped (time,node). For vectors use the appropriate nodeAxis. `plotSurface(m,[p,w],T)` colors selected surface nodes. `plotSurfaceHistory(m,[p,w],time,T_history,fluctuation=True)` subtracts the sample mean of each node and plots unweighted nodal mean and min/max versus time. These are postprocessing utilities, not predictions or area-weighted averages.

Geometry has no mutable 'current mesh' pointer. Each mesh owns a read-only map of named component facets. A component queries a specific mesh; refining a mesh does not overwrite the previous association. Combined selections deduplicate shared node IDs. Hidden pin/wire contact faces are excluded from the fluid-side boundary; junction bridge surfaces are assigned to the wire. A 2D selection consists of boundary edges, a 3D voxel selection of exposed quadrilateral faces. The voxel registry also distinguishes inlet, outlet and crop faces. Voxel IDs are approximate (adjacent excluded center); a coarse mesh may not resolve a wire and its patch may be empty. Use `tagSurfaces=False` for a volume geometry-only check. Voxel nodal fields use the full structured background node index space; this is not a fitted wall mesh. Result arrays must originate on the same mesh: matching shape alone does not prove provenance.

## Junction geometry simplification

Each Wire has an independent dimensionless `junctionFill`:
- 0: original circle union, with the original junction.
- 0 < fill < 1: each bridge is tangent to the wire at a swept angular location and terminates at the first intersection of that tangent ray with the pin. Only at full fill is the bridge tangent to both circles.
- 1: full external common-tangent bridge on each side of the wire, eliminating the reentrant pin/wire cusp in the transverse geometry.

The fill factor interpolates the wire contact angle between the original circle intersection and the limiting external common tangent, not added area. The bridge rotates with the wire and extends continuously along the pin. Exact bridge endpoints are inserted into polygon arc discretization to avoid tiny geometric fragments at their junctions. The added material is assigned to the wire. It is not a physical fillet radius, does not change nominal wire diameter or helix pitch, and changes the hydraulic geometry. Compare area, wetted perimeter, pressure loss and temperatures to the unsimplified case before selecting it as a modeling approximation. Fill does not by itself eliminate grid clipping slivers or certify a 3D mesh. A zero-overlap wire may be used only with positive fill and positive conservative clearance.

See the [Benchmark 010 report](../benchmarks/010_helical_interstitial_channels/README.md) for a quantitative area study. Nine targeted tests passed in an isolated local checkout of the geometry and meshing modules, including analytical wire tangency, first pin intersection, monotonic area reduction, ring addressing, pitch preservation and surface tagging. Full repository regression suite not run.


## Hexagonal lattice addresses

Every pin constructed by the triangular-pitch factory carries immutable integer axial coordinates `latticeIndex=(q,r)`. Derived properties `pin.ring` and `pin.position` are one-based. Ring 1 is the center, position 1. Ring 2 position 1 is at +60° (upper right in the XY view with +y up), and the other positions follow counterclockwise. Outer rings follow the same convention, starting at the upper-right corner; ring k has 6(k-1) pins for k > 1. The entire numbering rotates with `latticeClockingDeg`.

```python
pin = g.pinAt(2, 1)
print(pin.ring, pin.position, pin.center, pin.latticeIndex)
for pin in g.pinsInRing(2):  # CCW order
    print(pin.position, pin.name, pin.center)
# Surface extraction still works on the selected pin:
patch = g.pinAt(2, 1).surface(m, includeWire=True)
```

`pinPitch` controls nearest-neighbor center spacing; changing pitch or rotating the lattice does not change integer addresses. Existing component names and legacy tuple/index ordering are preserved; use `pinAt` or `pinsInRing` instead of relying on tuple indices for spatial ordering. The factory's `rings` input still means the number of surrounding rings, so `rings=1` produces ring addresses 1 and 2 (seven pins). Explicitly placed off-lattice pins may have no lattice address (`ring` and `position` are None); manually addressed pins use their supplied axial coordinates. Duplicate addresses are rejected within an assembly.


## Fitted section and cut-volume methods

Benchmark 010 now uses `junctionFill=.5`. For the current pin/wire/duct geometry, use the global fitted triangular method or the interface-cut tetrahedral method in addition to the existing grid-clipping and voxel methods.

```python
from numericalResearch.geometry import HelicalBundle
from numericalResearch.meshing import meshFittedSection, meshCutVolume
from numericalResearch.meshing.plotting import plotSection, plotSectionMesh, plotTetMesh

g = HelicalBundle(.0508,.0518,1,2.,.0782,
                  wireDiameter=.001, wireOverlap=.0001, wrapPitch=.2,
                  junctionFill=.5)
plotSection(g,.05)
m = meshFittedSection(g,coordinate=.05,axis='z',spacing=.0004,chordTolerance=1e-5)
plotSectionMesh(m)
v = meshCutVolume(g,transverseSpacing=.00015,axialSpacing=.00025,
                  zRange=(0,.001),xyBounds=(.024,-.002,.028,.002))
plotTetMesh(v)
print(m.metrics,v.metrics)
```

All dimensions are metres. `meshFittedSection` uses polygon segment recovery, global Delaunay and boundary/area checks; its fixed numerical snapping and near-collinear filtering tolerances are calibrated to the present geometry scale. The 3D method approximates the implicit fluid boundary by linear interpolation on background tetrahedra; it is not a CAD-exact body-fitted method. Use `minQuality` to reject meshes below a specified mean-ratio metric (0 disables); check connected component counts and actual geometry fidelity independently. `maxGridCells` limits allocation before meshing. The 3D default budget is 200,000 background cells; larger requests require explicit changes and adequate memory. The full-length, narrow-gap mesh is not yet qualified. X/Y longitudinal and Z transverse sections are supported; longitudinal geometry uses implicit-field contour sampling.

## Geometry and mesh persistence

```python
from numericalResearch.geometry import exportGeometry, importGeometry
from numericalResearch.meshing import exportMesh, importMesh

exportGeometry(g, "geometry.json")
exportMesh(m, g, "mesh2D")
exportMesh(v, g, "mesh3D")

# Restart in another Python session; no mesher invoked.
g = importGeometry("geometry.json")
m = importMesh("mesh2D", g)
v = importMesh("mesh3D", g)

pin = g.pinAt(2,1)
print(pin.surface(m).nodeIds)
```

Geometry JSON is an expanded `BundleGeometry`: length, duct, individual pin names/centers/diameters/lattice addresses, and optional per-pin wire properties. Import reconstructs the independent objects, not merely the original lattice constructor parameters. Use a new output directory for each export to avoid accidental overwrite of a frozen mesh. For each mesh archive:

| File | Contents |
|---|---|
| mesh.json | schema, SI units, geometry SHA-256, node count, mesh type, surface names, metrics, CSV SHA-256 |
| nodes.csv | x,y,z; zero-based row order is the global node ID |
| elements.csv | triangle or tetrahedron connectivity; zero-based node IDs |
| surfaces.csv | named boundary edges (2D) or faces (3D) and connectivity |
| x.csv, y.csv, z.csv, activeCells.csv | structured grid axes and k,j,i active cells instead of nodes/elements for voxel meshes |

Coordinates are written with 17 significant digits; node/element ordering and surface ownership survive round-trip. Import verifies payload checksums, geometry fingerprint, connectivity ranges, orientation and unstructured boundary partition; it does not re-run geometry generation or mesh algorithms. Geometry fingerprint is strict: export the actual geometry used and re-import it alongside the mesh. A mesh with no surface tags can be saved but cannot support component result queries. Voxel and cut-volume wall associations remain approximate. Checksums detect accidental changes; not an authenticated or adversarial-input file format.

The benchmark verification is recorded in [Benchmark 010](../benchmarks/010_helical_interstitial_channels/README.md). Twelve targeted tests passed in isolated local source modules, including exact triangle, tetrahedron and voxel round trips, mismatched geometry rejection, and CSV modification detection.


## Secondary wire-to-pin junctions

Set `secondaryGapTolerance` [m] and `secondaryJunctionFill` [0–1] on the bundle factory or an individual Wire. Zero fill disables secondary bridges. For every eligible neighboring pin at z, compute the transverse surface separation of its circle and the wire circle. At or below the tolerance, create a second pair of wire-tangent rays terminating on the other pin. For separated circles, the limiting start ray passes through the nearest point on the target pin; the end ray is the external common tangent. This is a transverse distance criterion, not a true 3D minimum-distance computation. Added surfaces belong to the originating wire.

```python
from dataclasses import replace
from numericalResearch.geometry import secondaryBridges
g_contact = replace(g, secondaryGapTolerance=0.00015,
                     secondaryJunctionFill=0.5)
print(list(secondaryBridges(g_contact,0.0)))
plotSection(g_contact,0.0)
```

Near-gap bridging deliberately closes a finite fluid gap: even small positive fill can change topology. Activation at the tolerance is discontinuous in z; resolve it axially or leave the option disabled. Pin-pin interference and potential duct interference remain rejected; bounded secondary wire-to-pin overlaps require explicit enabled fill. Independently phased wires with potentially intersecting conservative envelopes remain rejected. This is not a contact solver. Benchmark 010 retains secondary fill disabled.

## Axis-normal fitted sections and coupling

```python
from numericalResearch.meshing import meshFittedSection, couplePlanes
from numericalResearch.meshing.plotting import plotPlane, plotMeshArchive

plotPlane(g, axis='x', coordinate=.026, sampleSpacing=.001)
mx = meshFittedSection(g, coordinate=.026, axis='x', spacing=.004,
                       sampleSpacing=.001)
my = meshFittedSection(g, coordinate=.001, axis='y', spacing=.004,
                       sampleSpacing=.001)
mz = meshFittedSection(g, coordinate=.01, axis='z', spacing=.002,
                       refinementIterations=2)
coupling = couplePlanes(mx,mz,spacing=.0005)
# coupling: global XYZ samples, nodesA/nodesB, weightsA/weightsB.
# np.einsum('ij,ij->i', coupling['weightsA'], T_x[coupling['nodesA']])
# evaluates the x-plane nodal scalar field on the intersection.
exportMesh(mx,g,'mesh-x')
plotMeshArchive('mesh-x',g)
```

`SectionMesh.points` is a two-coordinate local plane array, ordered by the remaining global axes; `nodeCoordinates(ids)` reconstructs global XYZ. `coordinate` replaces the old `z` member. The archive is now `bundle-mesh-v2` with `axis` and `coordinate`; regenerate earlier v1 archives. X/Y planes sample the implicit geometry and contour the positive fluid domain; `sampleSpacing` independently controls geometry resolution. Z uses polygonal circle Boolean operations. Shared-line weights are provided only for perpendicular planes, not a conservative flux transfer or coupled PDE solver.

## Adaptive refinement and full-length meshing

```python
from numericalResearch.meshing import meshCutVolume, meshPeriodicVolume, refineMesh, qualityDiagnostics
from numericalResearch.meshing.plotting import plotMeshQuality, plotTetMesh

v = meshCutVolume(g,transverseSpacing=.00025,axialSpacing=.0005,
                  xyBounds=(.024,-.002,.028,.002),zRange=(0,.001),
                  geometryRefinementIterations=2,wallSpacing=.0001,
                  wallBand=.8,refinementIterations=2,
                  requireConnected=True)
plotMeshQuality(v,threshold=.1)
print(v.metrics['refinementHistory'])
# Repeat a verified periodic seam across the full length. Coarse diagnostic only.
full = meshPeriodicVolume(g,period=.2,transverseSpacing=.004,
                          axialSpacing=.02,maxElements=5_000_000)
```

Pre-cut adaptation samples newly inserted midpoints using the actual implicit geometry. Each edge star is bisected together; `wallSpacing`, `wallBand`, `geometryRefinementIterations`, and `maxBackgroundTetrahedra` control effort. Post-cut refinement can also be applied to imported simplex meshes with `refineMesh`. `refinementOptions` accepts `targetQuality`, `maxAspectRatio`, `maxSizeRatio`, `maxElementSize`, `maxSplits`, `maxSmooth`, and `minEdge`. Element quality is normalized mean ratio; aspect is longest/shortest edge; neighbor ratio is adjacent area/volume ratio. Interior smoothing and conforming edge-star subdivision preserve positive measures and cannot reduce the local minimum mean ratio. The post-cut geometry stays piecewise linear; refining it cannot restore a missing physical passage. `minQuality` is an optional rejection threshold, and `requireConnected=True` rejects a disconnected 3D fluid mesh. These controls are not universal CFD quality standards.

Periodic stitching requires integral wire turns and an integral number of periods. It checks matching end-face nodes and triangulations before sharing them, validates boundary partition and positive tetrahedron volumes, and caps element allocation. It does not force adaptive seam equivalence; if independent refinement creates unequal seams the stitch rejects it. The coarse full-length trial has 18 disconnected components and is rejected. Local adaptation does not yet deliver a qualified full-length mesh; see the updated benchmark evidence. Sixteen isolated targeted tests passed; the full repository suite was not run.


## Physical mesh seeds and fitted inflation

The independent [Benchmark 011](../benchmarks/011_helical_mesh_quality/README.md) uses a 7.62 mm pin, 1.5 mm wire, 10.944 mm triangular pitch and 101.6 mm wire lead with 50% primary junction fill. The fitted sweep uses explicit wall layers and preserves common z planes, unlike the general cut tetrahedron mesh.

```python
from numericalResearch.geometry import HelicalBundle
from numericalResearch.meshing import BundleSeeds, InflationZone, meshInflatedVolume
from numericalResearch.meshing.plotting import plotInflationLayers
from numericalResearch.meshing.qualityHotspots import plotQualityHotspots

g = HelicalBundle(.00762,.010944,1,.1016,.0185,
                  wireDiameter=.0015,wireOverlap=.00015,
                  wrapPitch=.1016,junctionFill=.5)
seeds = BundleSeeds(pinCircumferentialPoints=96,
                    wireCircumferentialPoints=48,wireBias=2.,
                    minimumGapCells=6,maximumGapCells=10,
                    axialPlanes=17)
zone = InflationZone(g.pinAt(1,1).wire.name,
                     firstHeight=10e-6,layers=3,growth=1.2,
                     tangentialSpacing=.00015)
m = meshInflatedVolume(g,transverseSpacing=.00065,axialSpacing=.00025,
                       zRange=(0,.004),zones=[zone],seeds=seeds,
                       coreRefinementIterations=2,gapCheckStations=3)
plotInflationLayers(m,station=8)
plotQualityHotspots(m,g,threshold=.05)
print(m.metrics['gapStationChecks'])
```

The circumference counts are nominal full-circle densities, not literal node counts on the exposed arc. The geometry chord tolerance, wire junction, local density bias, and boundary recovery may add points. The angular density multiplier is largest in the direction of the wire; wire seed length targets its own circular circumference. Gap seed targets interpolate between smallest and largest *sampled* open paths between adjacent components and duct. The mesh records actual interval counts; no exact global gap subdivision guarantee. The initial core receives eligible interior gap seed points, and the requested refinement iterations improve the core while fixing contour nodes. Axial planes include both endpoints and are uniformly spaced when seeds are supplied; `axialPlanes` overrides `axialSpacing`. By default three stations (first, middle, last) are audited independently using physical gap probes; set `gapCheckStations` to the number of axial planes to audit all of them. This does not enforce counts between stations. The current connected wire/pin contour is inflated as a unit, and distinct wall IDs are retained. Specify several InflationZone objects for separate pin groups or duct, avoiding overlapping layers; secondary bridges are not currently supported by the fitted sweep. Large rotations can invert the harmonic sweep and are rejected. Ordinary post-sweep simplex refinement is rejected on seeded/layered meshes because it would destroy layer or plane indexing.

For the cut-tetrahedron method, `cutMethod='pulling'`, `snapFraction`, `snapMinVolumeRatio`, and `outerPadding` can reduce slivers. Snap moves require positive background-cell orientation and a minimum volume ratio. Geometry error must be checked independently of shape quality. The benchmark includes a parameter study and representative hotspot plots from the actual meshes; `plotQualityHotspots` reports all flagged elements and the worst cell for each controlling component. Mean-ratio quality penalizes intentionally stretched boundary-layer cells, so evaluate layer thickness, orientation and flow resolution as well as generic quality. No CFD qualification or full-turn layered mesh is claimed.


## Primary seeded prism workflow

```python
from numericalResearch.meshing import BundleSeeds, InflationZone, meshSeededSection, meshSeededVolume
seeds = BundleSeeds(fluidGapDivisor=15, axialPlanes=9)
zone = InflationZone.fromThickness(g.pinAt(1,1).wire.name,36.4e-6,3,growth=1.2)
h = seeds.fluidSpacing(g) # conservative positive minimum gap / divisor
m = meshSeededVolume(g,(0,.001),seeds,zones=[zone],coreRefinementIterations=6,
                     coreRefinementOptions=dict(maxSplitFraction=.15,targetQuality=.65))
# independent longitudinal section from geometry, not an extracted volume mesh:
mx = meshSeededSection(g,.004,seeds,axis='x',sampleSpacing=.0005)
```

The default swept cell type is a six-node linear prism; `elementType="tetrahedron"` is available as a comparison. `PrismMesh.prisms` is lower CCW triangle followed by corresponding upper triangle. The prism determinant is a quadratic in the axial natural coordinate, independent of transverse natural coordinates; minimum determinant including the interior extremum is checked, and volume is integrated analytically. Shape quality and scaled Jacobian are sampled at three transverse corner locations on three axial stations; they are not continuous global minima. Named wall quadrilaterals and triangle end faces (repeat final node in CSV) survive restart. No automatic mixed wedge/tetrahedral conversion or high-order geometry mapping. All linear wedge nodes are on prescribed planes. Topology correspondence is required; independently triangulated planes with different topology need transition elements. Core refinements use a disjoint edge-star schedule: each original element is bisected at most once in a pass, with maxSplitFraction optionally limiting the fraction of parents split. The cut mesher has backgroundSplitFraction for pre-cut bisections. Failed quality, inversion or geometry checks reject a mesh rather than silently increasing refinement. Benchmark 011 contains the controlled parameter graphs. Full-turn sweep still fails inversion; short-span prism meshes are not CFD references.


## Architecture review: mesh objects and solver-independent connectivity

Geometry owns the solid components and implicit fluid field (`geometry.fields`, `BundleGeometry.clearance`). The field gives signed lateral clearance and a controlling constraint ID, not an exact distance, a signed distance to axial end caps, or the deterministic solid ownership rule used in overlap regions. Mesh generation uses this shared field, including longitudinal plane contours, cut cells and wall diagnostics. Independent section meshes remain geometry-derived.

All SectionMesh, PrismMesh, TetMesh and VoxelMesh instances expose `cellType`, `cells`, `cellCount`, `nodeCount`, `nodeCoordinates(ids)`, `cellCenters()`, `faceTopology()`, `surface(...)`, `surfaceFaceIds(...)`, `assertGeometry(geometry)` and `fingerprint()`. Geometry components and surface patches are separate: one geometry can have multiple meshes. Face IDs are deterministic from sorted keys; owner-oriented face order assumes correctly oriented cells, and 2D edge order is in local plane coordinates. Boundary neighbor=-1. The topology object is an on-demand snapshot; rebuild it after changing mesh arrays. Cell centers are vertex averages, not exact integrated centroids. Voxel topology materializes the active hexes, so use structured operations for very large preview grids.

```python
from numericalResearch.meshing import CellTopology, MeshField, PeriodicPair

topology = mesh.faceTopology()
interior = topology.internalIds
owner = topology.owner[interior]
neighbor = topology.neighbor[interior]
pinFaces = topology.faceIds(mesh.surface(geometry.pinAt(1,1)).facets, boundaryOnly=True)

# T_history is supplied by a future solver, with shape (time, node).
temperature = MeshField.fromMesh(mesh, T_history)
wallHistory = temperature.onSurface(mesh, geometry.pinAt(1,1))
# For matching full-domain end faces only; no assumption about flow periodicity:
pair = PeriodicPair.fromMesh(mesh, 'inlet', 'outlet', (0.,0.,geometry.length))
```

Topology/adjacency routines are reused by prism/tetrahedral meshing, refinement, import validation and periodic stitching. The geometry fingerprint checks physical geometry identity; a separate mesh fingerprint checks ordered nodes, cells and surface facets, and detects reordered or changed meshes even when sizes agree. MeshField copies the values and records node/cell association and entity axis. Cell-centered wall reconstruction belongs to the future solver; no interpolation of cell values onto a wall is implied. Fingerprints are recomputed on demand; no stale cache is retained. PeriodicPair only matches translated nodes and faces one-to-one; it neither imposes a boundary condition nor makes the solution periodic.

This refactor does not implement finite-volume face quadrature, conservative transfer, multigrid coarsening, subchannel networks, turbulence, heat transport, or time integration. Geometry and connectivity interfaces are the inputs to those future modules. Axially perturbed geometries require a future component profile abstraction and validated interpolation rather than silently assuming rigid circular pins. Full-turn wedge inversion and high-order geometry remain open. See architecture review in `docs/meshArchitecture.md`.


## Compact object-oriented construction

The canonical data classes now live in `meshing.mesh`, quality calculations in `meshing.quality`, axis-normal physical geometry in `geometry.planes`, and mesh interpolation in `meshing.planes`. Generators consume these objects rather than owning their types. Meshers use the geometry object's `clearance(xyz)` method, so a future compatible geometry can implement its own field. Use public package imports instead of relying on incidental imports in implementation modules.

```python
from dataclasses import replace
from numericalResearch.geometry import BundleGeometry, Pin, Duct, AxisPlane
from numericalResearch.meshing import BundleSeeds, SeededMesher, RefinementSettings, SectionMesh

g = BundleGeometry((Pin("pin",(0.,0.),.004),), Duct(.005), .01)
settings = SeededMesher(BundleSeeds(fluidGapDivisor=6,axialPlanes=9),
                        refinement=RefinementSettings(iterations=2))
a = settings.section(g, AxisPlane("z",0.))
g2 = g.withPin(replace(g.component("pin"),diameter=.0038))
b = settings.section(g2)
# Unit test without geometry or mesh generator:
synthetic = SectionMesh.fromArrays([[0,0],[1,0],[0,1]],[[0,1,2]])
```

`withPin` and `withWire` create new validated assemblies; old meshes are not silently attached to modified geometry. `SeededMesher` is a reusable immutable settings object (not a geometry container or solver); `RefinementSettings` validates the controls and delegates to the existing algorithms. Use a strategy without transverse inflation for independent longitudinal cuts. Direct array constructors for sections, wedges and tetrahedra check coordinates, connectivity and positive cell measure/Jacobian, and derive boundary facets; they do not infer physical component IDs. The ordinary mesh constructors remain for efficient internal generator and archive reconstruction. No axial profile or full-turn deformation algorithm was added.


## Periodic fixed-ray prism mesh (current Benchmark 011)

The earlier harmonic-sweep full-turn inversion limitation applies to that strategy, not to the new `RadialPrismMesher`. The new strategy uses stationary disjoint circular support neighborhoods and radial intersections of strictly star-shaped pin/wire polygons. It uses a common axial triangle topology with fixed angular addresses. The wire passes through the angular mesh; it does not carry nodes around the pin. This gives exact matching over a common pitch and can repeat that unit with shared seam nodes using `volume(g, period=...)`. Independent X/Y/Z solver-plane meshing remains geometry-derived, not extracted from the prism mesh.

```python
from numericalResearch.meshing import RadialPrismMesher, BundleSeeds, RefinementSettings, plotPrismLayer
s = BundleSeeds(wireBias=1,pinCircumferentialPoints=192,wireCircumferentialPoints=8,
                fluidGapDivisor=3,axialPlanes=129,minimumGapCells=4,maximumGapCells=6)
strategy = RadialPrismMesher(seeds=s,angularPoints=48,radialCells=2,
                            refinement=RefinementSettings(iterations=2,targetQuality=.7,
                                maxFlips=300,maxSmooth=500,maxSplits=100))
mesh = strategy.volume(g,period=.1016)
plotPrismLayer(mesh,metric='prism')
```

Uniform angular rays require wireBias=1. Wire circumference sets a uniform angular density floor, while core gap divisor sets exterior spacing. The min/max gap cell inputs are audit targets for this strategy; not exact seed counts. Optional InflationZone thicknesses are radial (not exact wall-normal); currently only isolated pin/wire groups are supported. No secondary bridges or duct inflation in this strategy. Tight geometry lacking a disjoint circular support or a strictly star-shaped contour is rejected. Named wall tags are approximate and may vary axially. The primary seeded harmonic method remains available for short spans and independent section meshing.

RefinementSettings.maxFlips enables conforming 2-to-2 transverse edge flips in addition to node smoothing and capped bisection; `meshFittedSection(..., interiorPattern="triangular")` seeds staggered equilateral sites. The radial strategy chooses each strip's diagonal against the worst sampled plane and uses the same connectivity at all stations. Plotting functions `prismLayerQuality`, `plotPrismLayer`, and `plotTriangleQuality` expose triangle IDs and adjacent prism quality. Read-only visualization does not create solver discretizations. `coreElements` in radial mesh metadata means the stationary exterior core prefix, not all non-inflation cells; use layer range masks to separate inflation. The full-turn candidate passes provisional shape checks but geometry fidelity needs convergence. See the rewritten [Benchmark 011](../benchmarks/011_helical_mesh_quality/README.md); older benchmark reports and plots were superseded and removed from its directory.
