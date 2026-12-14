"""Named physical regions and constructive solid geometry (CSG), in SI units.

Shapes describe geometry only. Domain leaves assign a physical role and an
axial interval; immutable Boolean expressions preserve the original leaves.
Operations evaluate actual planar polygon sets, not bounding boxes.
"""
from abc import ABC, abstractmethod
from dataclasses import dataclass
from enum import Enum
from functools import cached_property

import numpy as np
import shapely as sh
from shapely.geometry import Polygon, box

from .shapes import Cylinder, PolygonSurface, HelicalWire, Rectangle, circle


class DomainKind(str, Enum):
    FLUID = "fluid"
    STRUCTURAL = "structural"


Shape = Cylinder | PolygonSurface | HelicalWire | Rectangle


class Domain(ABC):
    """Physical region with a role and Boolean set operations."""

    @property
    @abstractmethod
    def kind(self) -> DomainKind:
        """Physical role of the occupied region."""

    @abstractmethod
    def section(self, z: float, chordTolerance: float = 1e-5):
        """Return the occupied polygonal set at an axial coordinate."""

    @property
    @abstractmethod
    def bounds(self) -> tuple[float, ...]:
        """Axis-aligned enclosing bounds, including axial extent."""

    @abstractmethod
    def leaves(self) -> tuple["PrimitiveDomain", ...]:
        """Return the named primitive regions that define this expression."""

    def __add__(self, other: "Domain") -> "BooleanDomain":
        """Union two regions of the same physical role."""
        return BooleanDomain("union", self, other)

    def __sub__(self, other: "Domain") -> "BooleanDomain":
        """Subtract occupied volume; preserve the left-hand physical role."""
        return BooleanDomain("difference", self, other)

    @property
    def length(self) -> float:
        return self.bounds[5] - self.bounds[2]

    @property
    def components(self) -> tuple["PrimitiveDomain", ...]:
        """Original named leaves, including potentially hidden surfaces."""
        return self.leaves()

    def component(self, name: str) -> "PrimitiveDomain":
        for component in self.leaves():
            if component.name == name:
                return component
        raise KeyError(name)

    def surfaceNames(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(leaf.patch for leaf in self.leaves()))

    def _primitiveSections(self, z: float, chordTolerance: float) -> dict:
        """Resolve section polygons with matching tangent endpoints on attached pins."""
        leaves = self.leaves()
        polygons = {leaf.name: leaf.section(z, chordTolerance) for leaf in leaves}
        active_wires = [
            leaf for leaf in leaves if isinstance(leaf.shape, HelicalWire)
            and leaf.shape.junctionFill and leaf.z0 <= z <= leaf.z1
        ]
        for leaf in leaves:
            shape = leaf.shape
            if not isinstance(shape, Cylinder) or not leaf.z0 <= z <= leaf.z1:
                continue
            points = []
            for wire in active_wires:
                w = wire.shape
                if (leaf.kind == wire.kind
                    and np.allclose(shape.center, w.axisCenter, rtol=0, atol=1e-12)
                    and np.isclose(shape.radius, w.pinRadius, rtol=0, atol=1e-12)):
                    points.extend(w.bridge(z-wire.z0)[[0, 3]])
            if points:
                polygons[leaf.name] = circle(shape.center, shape.radius,
                                             chordTolerance, points)
        return polygons

    def boundaryOwners(self, xy: np.ndarray, z: float, chordTolerance: float) -> np.ndarray:
        """Attribute exposed section edges to their original primitive boundary.

        At coincident boundaries, the first leaf is the deterministic owner.
        Interior faces of the Boolean expression never become mesh patches.
        """
        xy = np.asarray(xy, dtype=float)
        if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
            raise ValueError('Expected finite (n,2) section coordinates')
        pts = sh.points(xy)
        sections = self._primitiveSections(z, chordTolerance)
        candidates = [(leaf.patch, sections[leaf.name]) for leaf in self.leaves()]
        candidates = [(name, poly.boundary) for name, poly in candidates if not poly.is_empty]
        if not candidates:
            raise ValueError("No active physical boundary at this station")
        distances = np.stack([sh.distance(pts, boundary) for _, boundary in candidates])
        ix = np.argmin(distances, axis=0)
        return np.asarray([name for name, _ in candidates])[ix]

    def contains(self, xy: np.ndarray, z: float, chordTolerance: float = 1e-5) -> np.ndarray:
        """Test inclusion in the actual Boolean section."""
        xy = np.asarray(xy, dtype=float)
        return sh.contains_xy(self.section(z, chordTolerance), xy[..., 0], xy[..., 1])

    def clearance(self, xyz: np.ndarray, chordTolerance: float = 1e-5) -> tuple[np.ndarray, np.ndarray]:
        """Signed transverse polygon distance and nearest surface name.

        This is a section-wise distance, not a 3D Euclidean wall distance.
        """
        xyz = np.asarray(xyz, dtype=float)
        if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
            raise ValueError('Expected finite (n,3) coordinates')
        if np.any(xyz[:, 2] < self.bounds[2]) or np.any(xyz[:, 2] > self.bounds[5]):
            raise ValueError('Coordinates outside axial domain bounds')
        values = np.empty(len(xyz))
        tags = np.empty(len(xyz), dtype=f"U{max(map(len, self.surfaceNames()))}")
        # Constant sections share one polygon and one vectorized query.
        groups = [np.arange(len(xyz))] if self.constantSection else [
            np.flatnonzero(xyz[:, 2] == z) for z in np.unique(xyz[:, 2])
        ]
        for ids in groups:
            if not len(ids):
                continue
            z = float(xyz[ids[0], 2])
            polygon = self.section(z, chordTolerance)
            if polygon.is_empty:
                raise ValueError("Clearance query outside occupied axial span")
            xy = xyz[ids, :2]
            distance = sh.distance(sh.points(xy), polygon.boundary)
            values[ids] = np.where(sh.contains_xy(polygon, xy[:, 0], xy[:, 1]), distance, -distance)
            # Classify at the nearest exposed point, not at hidden primitive boundaries.
            lines = sh.shortest_line(sh.points(xy), polygon.boundary)
            nearest = sh.get_point(lines, 1)
            tags[ids] = self.boundaryOwners(sh.get_coordinates(nearest), z, chordTolerance)
        return values, tags

    @property
    def constantSection(self) -> bool:
        """True only when every operand spans the same axial interval unchanged."""
        lo, hi = self.bounds[2], self.bounds[5]
        return all(not isinstance(leaf.shape, HelicalWire) and
                   leaf.z0 == lo and leaf.z1 == hi for leaf in self.leaves())

    def plot(self, *, z: float | None = None, stations: int = 12, chordTolerance: float = 1e-5):
        """Plot the occupied region, including Boolean holes."""
        from numericalResearch.meshing.plotting import plotSection, plotGeometry
        if z is not None or self.length == 0:
            return plotSection(self, self.bounds[2] if z is None else z, chordTolerance)
        return plotGeometry(self, stations=stations, chordTolerance=chordTolerance)


@dataclass(frozen=True)
class PrimitiveDomain(Domain):
    """Named shape with physical role and axial interval.

    The optional surfaceName groups multiple leaves into a single mesh BC patch.
    A planar rectangle has zero length; axial cylinders and polygons require
    positive length. A rectangle with positive length is a rectangular prism.
    """
    name: str
    shape: Shape
    role: DomainKind
    z0: float = 0.
    z1: float = 0.
    surfaceName: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "role", DomainKind(self.role))
        if not isinstance(self.name, str) or not self.name or not isinstance(self.patch, str) or not self.patch or self.patch in ("inlet", "outlet", "crop"):
            raise ValueError("Invalid or reserved region/surface name")
        if not isinstance(self.shape, (Cylinder, PolygonSurface, HelicalWire, Rectangle)):
            raise TypeError("Expected an axial or planar shape")
        if not np.isfinite([self.z0, self.z1]).all() or self.z1 < self.z0:
            raise ValueError("Invalid axial interval")
        if not isinstance(self.shape, Rectangle) and self.z1 <= self.z0:
            raise ValueError("Axial shapes require positive length")

    @property
    def kind(self) -> DomainKind:
        return self.role

    @property
    def patch(self) -> str:
        return self.surfaceName if self.surfaceName is not None else self.name

    def leaves(self) -> tuple["PrimitiveDomain", ...]:
        return (self,)

    def section(self, z: float, chordTolerance: float = 1e-5):
        """Return this primitive's section, or an empty polygon outside its span."""
        if not self.z0 <= z <= self.z1:
            return Polygon()
        shape = self.shape
        if isinstance(shape, Cylinder):
            return shape.section(chordTolerance)
        if isinstance(shape, PolygonSurface):
            return shape.section()
        if isinstance(shape, HelicalWire):
            return shape.section(z - self.z0, chordTolerance)
        return box(0., 0., shape.width, shape.height)

    @cached_property
    def bounds(self) -> tuple[float, ...]:
        shape = self.shape
        if isinstance(shape, Cylinder):
            x, y = shape.center
            r = shape.radius
            xy = (x-r, y-r, x+r, y+r)
        elif isinstance(shape, HelicalWire):
            x, y = shape.axisCenter
            r = shape.orbitRadius + shape.diameter/2
            xy = (x-r, y-r, x+r, y+r)
        else:
            xy = self.section(self.z0).bounds
        return (xy[0], xy[1], self.z0, xy[2], xy[3], self.z1)


@dataclass(frozen=True)
class BooleanDomain(Domain):
    """Immutable binary CSG expression; union or subtraction."""
    operation: str
    left: Domain
    right: Domain

    def __post_init__(self) -> None:
        if not isinstance(self.left, Domain) or not isinstance(self.right, Domain):
            raise TypeError("Boolean operands must be physical domains")
        if self.operation not in ("union", "difference"):
            raise ValueError("Unsupported Boolean operation")
        if self.operation == "union" and self.left.kind != self.right.kind:
            raise ValueError("Union requires matching physical roles; subtract solids from fluid instead")
        planar = [region.length == 0 for region in (self.left, self.right)]
        if all(planar) and self.left.bounds[2] != self.right.bounds[2]:
            raise ValueError('Planar operands must occupy the same plane')
        if planar[0] != planar[1]:
            raise ValueError("Cannot combine a planar region and a volume")
        names = [leaf.name for leaf in self.leaves()]
        if len(set(names)) != len(names):
            raise ValueError("Primitive region names must be unique")

    @property
    def kind(self) -> DomainKind:
        return self.left.kind

    def leaves(self) -> tuple[PrimitiveDomain, ...]:
        return self.left.leaves() + self.right.leaves()

    def section(self, z: float, chordTolerance: float = 1e-5):
        """Evaluate the exact Boolean operation on polygonal sections."""
        sections = self._primitiveSections(z, chordTolerance)

        def evaluate(region):
            if isinstance(region, PrimitiveDomain):
                return sections[region.name]
            a, b = evaluate(region.left), evaluate(region.right)
            result = a.union(b) if region.operation == "union" else a.difference(b)
            return sh.union_all([p for p in sh.get_parts(result) if p.geom_type == "Polygon"])

        return evaluate(self)

    @cached_property
    def bounds(self) -> tuple[float, ...]:
        a = self.left.bounds
        b = self.right.bounds
        if self.operation == "difference":
            return a
        return tuple(min(a[i], b[i]) if i < 3 else max(a[i], b[i]) for i in range(6))


def FluidDomain(name: str, shape: Shape, length: float = 0., *,
                z0: float = 0., surfaceName: str | None = None) -> PrimitiveDomain:
    """Create a named fluid-filled primitive."""
    return PrimitiveDomain(name, shape, DomainKind.FLUID, z0, z0+length, surfaceName)


def StructuralDomain(name: str, shape: Shape, length: float = 0., *,
                     z0: float = 0., surfaceName: str | None = None) -> PrimitiveDomain:
    """Create a named structural primitive, without assigning a material."""
    return PrimitiveDomain(name, shape, DomainKind.STRUCTURAL, z0, z0+length, surfaceName)
