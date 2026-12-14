# Geometry

**Purpose:** immutable physical components, sections and clearance; no mesh generation or solver state. SI metres; angles in degrees unless returned by angle methods.

![Component assembly](figures/assembly.svg)

## Objects

| Object | Responsibility |
|---|---|
| Pin | Named circular solid, center, diameter, optional Wire, lattice address |
| Wire | Transverse circular exclusion swept helically; junction bridges |
| Duct | Circular / triangular / hexagonal fluid enclosure |
| BundleGeometry | Validated assembly, Boolean sections, ownership and clearance |
| HelicalBundle | Factory for triangular-pitch arrays of pins |
| AxisPlane | X/Y/Z-normal physical slice and coordinate transforms |

**Geometry = duct interior minus union of solid components.** Stable component names identify physical walls across separately generated meshes.

## Inputs

| Parameter | Meaning |
|---|---|
| pinDiameter, pinPitch | Pin diameter, nearest-neighbor center spacing |
| rings | Surrounding rings: 0 → 1 pin, 1 → 7, 2 → 19; numbered center is ring 1, position 1 |
| length | Axial extent |
| outerSize, outerShape | Circle radius or polygon apothem; circle, triangle, hexagon |
| outerClockingDeg, latticeClockingDeg | Enclosure normal / lattice orientation |
| wireDiameter, wireOverlap | Transverse wire diameter, radial penetration; zero diameter disables wire |
| wrapPitch, wireClockingDeg, handedness | Lead per revolution, initial phase, rotation sign ±1 |
| junctionFill | 0–1 wire-tangent bridge to parent; interpolates tangent angle, not added area |
| secondaryGapTolerance, secondaryJunctionFill | Neighbor gap activation and separate bridge factor; zero fill disables |
| chordTolerance | Polygonal approximation tolerance, not an element size |

![Wire geometry](figures/helix.svg)

Secondary bridging can close real fluid paths and changes topology; activation is based on transverse clearance, not exact 3D distance. Wires use transverse circular sections, not circles in planes perpendicular to the helix. Component profiles are currently constant axially except wire phase; axially varying pin perturbations are future work.

## Queries and persistence

![Geometry queries](figures/queries.svg)

| API | Result |
|---|---|
| g.section(z, chordTolerance) | Physical fluid polygon |
| AxisPlane(axis, coordinate).polygon(g, ...) | Independent physical section; X/Y use sampled implicit contours |
| g.clearance(xyz) | Signed implicit lateral field and controlling component; not Euclidean distance |
| g.solidOwners(xy,z), g.contains(xy,z) | Ownership / fluid membership |
| g.minimumGap, g.minimumOuterGap | Conservative clearance bounds; not sampled exact gap extrema |
| g.pinAt(ring,position), g.component(name) | Stable component lookup |
| g.withPin(pin), g.withWire(pinName,wire) | New validated assembly, original unchanged |
| exportGeometry / importGeometry | Expanded JSON components and geometry fingerprint |

## Source map

| File | Responsibility |
|---|---|
| __init__.py | Public geometry imports |
| components.py | Pin, Wire, Duct, BundleGeometry and tangent geometry |
| helicalBundle.py | Lattice-based assembly factory |
| lattice.py | Ring and position addressing |
| secondary.py | Neighbor wire-to-pin bridges and field |
| fields.py | Shared implicit clearance classification |
| planes.py | AxisPlane, independent contour sections |
| geometryIO.py | JSON serialization and fingerprints |
| domains.py | Immutable named fluid/structural CSG expression |
| domainProfiles.py | Specialized profile recognition (annulus, pipe, bundle) |
| shapes.py | Shape primitives and circular polygon construction |
| rectangle.py | Cartesian rectangular grid |
| circularBundle.py | Earlier circular-bundle preview mesher / geometry utility |

## Specialized bundle research example

~~~python
from dataclasses import replace
from numericalResearch.geometry import (
    HelicalBundle, AxisPlane, exportGeometry, importGeometry
)
from numericalResearch.meshing.plotting import plotSection, plotPlane

g = HelicalBundle(pinDiameter=.00762, pinPitch=.010944, rings=0,
                  length=.1016, outerSize=.008,
                  wireDiameter=.0015, wireOverlap=.00015,
                  wrapPitch=.1016, junctionFill=.5)
pin = g.pinAt(1, 1)
plotSection(g, 0.)
plotPlane(g, "x", .004, sampleSpacing=.00025)
section = AxisPlane("z", .0254).polygon(g)

modified = g.withPin(replace(pin, diameter=.0077))
annulus = g.withWire(pin.name, None)
path = exportGeometry(g, "geometry.json")
restored = importGeometry(path)
~~~

For low-level bundle junction/tangency research, instantiate Pin, Wire, Duct and BundleGeometry directly. For new `Model` implementations, construct typed domains as shown below. See [meshing](../meshing/README.md) for physical surface selection and mesh restart.


## Axially varying concentric domains

`AnnularDomain` is the exact numerical profile consumed by specialized annular algorithms. `domainProfiles.annularProfile` derives it from the Boolean region; the public Model retains the original expression.

## Shape composition

| File | Contents |
|---|---|
| `shapes.py` | `Cylinder`, `PolygonSurface`, `HelicalWire`, `Rectangle`; physical section and plotting operations |
| `annularDomain.py` | Arbitrary concentric piecewise axial radius profile |

Use `geometry.plot()` for `BundleGeometry`, `AnnularDomain`, `PipeDomain` and `Rectangle`. For sectioned geometry use `geometry.plot(z=0.)` for a physical transverse section. These figures are geometric previews, not mesh representations.


## Public physical-domain example

~~~python
from numericalResearch.geometry import (
    FluidDomain, StructuralDomain, Cylinder, PolygonSurface, HelicalWire,
)

duct = FluidDomain("duct", PolygonSurface(0.008, 6), 0.1016)
pin = StructuralDomain("pin", Cylinder(0.00381), 0.1016)
wire = StructuralDomain(
    "wire",
    HelicalWire(orbitRadius=0.00441, diameter=0.0015, pitchLength=0.1016),
    0.1016,
)
structure = pin + wire
fluid = duct - structure
fluid.plot(z=0.0)
structure.plot()
~~~

A role belongs to the occupied domain, not the mathematical shape. The same Cylinder can be fluid or structural. Primitive names are unique; optional surfaceName groups leaves into one physical patch. A Boolean expression keeps the role of its left operand. Union requires equal roles, so fluid and structure cannot accidentally become one homogeneous material region. Export/import preserves the expression, names, shapes and physical roles. Polygonal sections approximate curved surfaces according to chord tolerance.
