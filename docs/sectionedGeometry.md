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

The sectioned geometry uses circular transverse wire sections, not the exact normal cross-section of a swept circular solid. Fluid is the enclosure minus the union of pins and attachments at each z. A positive overlap is required for robust attached-solid topology; configurations that could close the conservative clearance bound are rejected.

## Mesh controls and diagnostics

- `meshSection`: z selects a transverse plane; spacing sets maximum background square side length; chordTolerance approximates curved boundaries; maxGridCells caps allocation.
- `meshVolume`: transverseSpacing and axialSpacing control structured cells independently; zRange and xyBounds optionally crop the volume; maxGridCells caps background cell count.
- `plotGeometry` highlights a selected axial plane on a 3D outline preview; `plotSection` previews the fluid polygon. `plotSectionMesh` displays actual triangles, optionally zoomed with limits in mm. `plotVolumeMesh` displays actual voxel layers or cropped 3D cells. All return Matplotlib figures.
- Section meshes include points, triangle connectivity, boundary edges and area/perimeter/topology/quality metrics. Volume meshes include face arrays, active-cell mask, layerwise node/hex connectivity and face-connected component count.
- 2D meshes conform to polygonal boundaries, but grid clipping may produce severe slivers. No quality guarantee. The 3D mesh is a center-classified staircase approximation, not a body-fitted or cut-cell discretization. It can falsely close or open gaps. Neither method has been qualified for CFD in the helical benchmark; boundary patch labeling, quality-controlled meshing and body-fitted/cut-cell volume methods remain open. Only XY transverse plane cuts are supported at present; arbitrary oblique planes are not implemented.

See [Benchmark 010](../benchmarks/010_helical_interstitial_channels/README.md) for executed geometry and mesh diagnostics.
