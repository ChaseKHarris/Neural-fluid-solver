"""Recognize geometric subsets accepted by specialized meshing/flow algorithms.

These are exact topology/shape restrictions, not approximations of arbitrary
CSG. The public model retains its Boolean expression as geometry provenance.
"""
import numpy as np

from .domains import Domain, DomainKind, PrimitiveDomain, BooleanDomain
from .shapes import Cylinder, PolygonSurface, HelicalWire, Rectangle
from .annularDomain import AnnularDomain
from .components import BundleGeometry, Duct, Pin, Wire


def _unionLeaves(region: Domain) -> tuple[PrimitiveDomain, ...]:
    if isinstance(region, PrimitiveDomain):
        return (region,)
    if region.operation != "union":
        raise ValueError("Specialized mesh requires a union of primitives")
    return _unionLeaves(region.left) + _unionLeaves(region.right)


def subtractionParts(region: Domain) -> tuple[PrimitiveDomain, tuple[PrimitiveDomain, ...]]:
    """Recognize a single envelope minus one or more unions of solids."""
    if isinstance(region, PrimitiveDomain):
        return region, ()
    if region.operation != "difference":
        raise ValueError("Specialized mesh requires an envelope minus obstructions")
    outer, solids = subtractionParts(region.left)
    return outer, solids + _unionLeaves(region.right)


def pipeProfile(region: Domain) -> PrimitiveDomain:
    """Require a centered fluid cylinder with named wall and z=0 inlet."""
    if not isinstance(region, PrimitiveDomain) or region.kind != DomainKind.FLUID or not isinstance(region.shape, Cylinder) or region.shape.center != (0., 0.) or region.z0 != 0 or region.patch != "wall":
        raise ValueError("Radial pipe requires a centered fluid cylinder with patch 'wall'")
    return region


def rectangleProfile(region: Domain) -> Rectangle:
    """Require an uncut planar rectangle for Cartesian triangulation."""
    if not isinstance(region, PrimitiveDomain) or not isinstance(region.shape, Rectangle) or region.length != 0 or region.z0 != 0:
        raise ValueError("Structured rectangle mesh requires a planar rectangle")
    return region.shape


def annularProfile(region: Domain, *, innerPatch: str = "heated") -> AnnularDomain:
    """Extract the exact maximum concentric solid radius on each axial interval."""
    outer, solids = subtractionParts(region)
    if region.kind != DomainKind.FLUID or not isinstance(outer.shape, Cylinder) or outer.shape.center != (0., 0.) or outer.z0 != 0 or outer.patch != "outer" or not solids:
        raise ValueError("Annular mesh requires a centered fluid cylinder named 'outer'")
    for solid in solids:
        if solid.kind != DomainKind.STRUCTURAL or not isinstance(solid.shape, Cylinder) or solid.shape.center != (0., 0.) or solid.z0 < 0 or solid.z1 > outer.z1 or solid.patch != innerPatch:
            raise ValueError(f"Annular solids must be concentric cylinders grouped as '{innerPatch}'")
    stations = sorted({0., outer.z1, *(s.z0 for s in solids), *(s.z1 for s in solids)})
    resultStations = [0.]
    radii = []
    for lo, hi in zip(stations[:-1], stations[1:]):
        mid = (lo+hi)/2
        radius = max((s.shape.radius for s in solids if s.z0 <= mid <= s.z1), default=0.)
        if radius <= 0 or radius >= outer.shape.radius:
            raise ValueError("Annular solid must leave an open positive-radius annulus over the entire span")
        if radii and radius == radii[-1]:
            resultStations[-1] = hi
        else:
            radii.append(radius)
            resultStations.append(hi)
    return AnnularDomain(outer.shape.radius, tuple(resultStations), tuple(radii))


def bundleProfile(region: Domain) -> BundleGeometry:
    """Recognize a circular/polygon duct minus full-length pins and attached helices.

    Existing conforming sweep algorithms require each wire to attach to one pin
    by overlap or tangent fill. Disconnected obstacles, partial axial extent and
    arbitrary unions are not supported. The primitive's tangent fill is retained.
    """
    outer, solids = subtractionParts(region)
    if region.kind != DomainKind.FLUID or outer.z0 != 0 or not solids:
        raise ValueError("Bundle sweep requires a fluid envelope with full-length obstructions")
    if isinstance(outer.shape, Cylinder) and outer.shape.center == (0., 0.):
        duct = Duct(outer.shape.radius, "circle", name=outer.patch)
    elif isinstance(outer.shape, PolygonSurface) and outer.shape.sides in (3, 6):
        duct = Duct(outer.shape.apothem, "triangle" if outer.shape.sides == 3 else "hexagon",
                    outer.shape.clockingDeg, outer.patch)
    else:
        raise ValueError("Bundle mesher supports centered circular, triangular or hexagonal ducts")
    if any(s.kind != DomainKind.STRUCTURAL or s.z0 != 0 or s.z1 != outer.z1 for s in solids):
        raise ValueError("Bundle obstructions must be structural and span the full length")
    cylinders = [s for s in solids if isinstance(s.shape, Cylinder)]
    wires = [s for s in solids if isinstance(s.shape, HelicalWire)]
    if len(cylinders)+len(wires) != len(solids) or not cylinders:
        raise ValueError("Bundle mesher supports cylindrical pins and attached helical wires")
    pins = []
    consumed = set()
    for pin in cylinders:
        attached = [w for w in wires if np.allclose(w.shape.axisCenter, pin.shape.center, rtol=0, atol=1e-12)]
        if len(attached) > 1:
            raise ValueError("Only one helical wire per pin is supported by the bundle mesher")
        wire = None
        if attached:
            leaf = attached[0]
            w = leaf.shape
            overlap = pin.shape.radius+w.diameter/2-w.orbitRadius
            if abs(overlap) < 1e-14:
                overlap = 0.
            if not 0 <= overlap < w.diameter/2 or (overlap == 0 and not w.junctionFill):
                raise ValueError("Bundle meshing requires pin-wire overlap or tangent fill")
            if w.junctionFill and not np.isclose(w.pinRadius, pin.shape.radius, rtol=0, atol=1e-12):
                raise ValueError("Tangent fill pin radius must match the attached cylinder")
            wire = Wire(leaf.patch, w.diameter, w.pitchLength, w.clockingDeg,
                        overlap, w.handedness, junctionFill=w.junctionFill)
            consumed.add(leaf.name)
        pins.append(Pin(pin.patch, pin.shape.center, 2*pin.shape.radius, wire))
    if len(consumed) != len(wires):
        raise ValueError("Every helical wire must be attached to a supported pin")
    return BundleGeometry(tuple(pins), duct, outer.length)
