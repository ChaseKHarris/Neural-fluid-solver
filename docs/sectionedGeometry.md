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
- 2D meshes conform to polygonal boundaries, but grid clipping may produce severe slivers. No quality guarantee. The 3D mesh is a center-classified staircase approximation, not a body-fitted or cut-cell discretization. It can falsely close or open gaps. Neither method has been qualified for CFD in the helical benchmark; quality-controlled physical boundary representation, mesh quality improvement and body-fitted/cut-cell volume methods remain open. Only XY transverse plane cuts are supported at present; arbitrary oblique planes are not implemented.

See [Benchmark 010](../benchmarks/010_helical_interstitial_channels/README.md) for executed geometry and mesh diagnostics.


## Object-oriented components and surface queries

The immutable `BundleGeometry` owns a tuple of `Pin` objects and one `Duct`. A pin optionally owns a distinct `Wire`; IDs are stable and unique within the assembly. The existing `HelicalBundle` class is a convenient backwards-compatible lattice factory. For mixed pins, construct `BundleGeometry` explicitly or use `withPinWire` to return a new assembly. An independently clocked wire is allowed only when a conservative all-phase clearance bound is positive; independently phased pairs can require wider spacing.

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
- 0 < fill < 1: line bridges between pin and wire arc points; the endpoints advance from the circle intersection toward external common tangency.
- 1: full external common-tangent bridge on each side of the wire, eliminating the reentrant pin/wire cusp in the transverse geometry.

The bridge rotates with the wire and extends continuously along the pin. Exact bridge endpoints are inserted into polygon arc discretization to avoid tiny geometric fragments at their junctions. The added material is assigned to the wire. It is not a physical fillet radius, does not change nominal wire diameter or helix pitch, and changes the hydraulic geometry. Compare area, wetted perimeter, pressure loss and temperatures to the unsimplified case before selecting it as a modeling approximation. Fill does not by itself eliminate grid clipping slivers or certify a 3D mesh. A zero-overlap wire may be used only with positive fill and positive conservative clearance.

See the [Benchmark 010 report](../benchmarks/010_helical_interstitial_channels/README.md) for a quantitative area study. Six isolated targeted tests (existing geometry/mesh tests and new component/surface tests) passed. Full repository regression suite not run.
