"""Reusable axial shapes; sections are actual planar geometry, not mesh data."""
from dataclasses import dataclass
import numpy as np
from shapely.geometry import Point, Polygon


@dataclass(frozen=True)
class Cylinder:
    radius: float
    center: tuple[float, float] = (0., 0.)

    def __post_init__(self) -> None:
        object.__setattr__(self, 'center', tuple(self.center))
        if not np.isfinite([self.radius, *self.center]).all() or self.radius <= 0 or len(self.center) != 2:
            raise ValueError('Invalid cylindrical dimensions')

    def section(self, tolerance: float = 1e-5) -> Polygon:
        """Circular section with a bounded chord error."""
        from .components import circle
        return circle(self.center, self.radius, tolerance)

    def plot(self, length: float, stations: int = 12):
        """Plot a cylindrical surface with axial outlines."""
        return plotAxialShape(lambda z: self.section(), length, stations)


@dataclass(frozen=True)
class PolygonSurface:
    apothem: float
    sides: int
    clockingDeg: float = 0.

    def __post_init__(self) -> None:
        if not np.isfinite([self.apothem, self.clockingDeg]).all() or self.apothem <= 0 or not isinstance(self.sides, int) or self.sides < 3:
            raise ValueError('Invalid regular polygon')

    @property
    def normals(self) -> np.ndarray:
        """Outward unit normals, ordered counterclockwise."""
        angle = np.deg2rad(self.clockingDeg) + np.arange(self.sides) * 2 * np.pi / self.sides
        return np.column_stack((np.cos(angle), np.sin(angle)))

    def section(self) -> Polygon:
        """Exact regular polygon section."""
        angle = np.deg2rad(self.clockingDeg) + (np.arange(self.sides) + .5) * 2 * np.pi / self.sides
        return Polygon(self.apothem / np.cos(np.pi / self.sides) * np.column_stack((np.cos(angle), np.sin(angle))))

    def plot(self, length: float, stations: int = 12):
        return plotAxialShape(lambda z: self.section(), length, stations)


@dataclass(frozen=True)
class HelicalWire:
    """Circular transverse wire section whose center follows a helix."""
    orbitRadius: float
    diameter: float
    pitchLength: float
    clockingDeg: float = 0.
    handedness: int = 1
    axisCenter: tuple[float, float] = (0., 0.)

    def __post_init__(self) -> None:
        object.__setattr__(self, 'axisCenter', tuple(self.axisCenter))
        if not np.isfinite([self.orbitRadius, self.diameter, self.pitchLength, self.clockingDeg, *self.axisCenter]).all() or min(self.diameter, self.pitchLength) <= 0 or self.orbitRadius < 0 or self.handedness not in (-1, 1):
            raise ValueError('Invalid helical shape')

    def angle(self, z: float) -> float:
        return np.deg2rad(self.clockingDeg) + self.handedness * 2 * np.pi * z / self.pitchLength

    def center(self, z: float) -> np.ndarray:
        angle = self.angle(z)
        return np.asarray(self.axisCenter) + self.orbitRadius * np.array([np.cos(angle), np.sin(angle)])

    def section(self, z: float, tolerance: float = 1e-5) -> Polygon:
        return Cylinder(self.diameter / 2, tuple(self.center(z))).section(tolerance)

    def plot(self, length: float, stations: int = 48):
        return plotAxialShape(self.section, length, stations)


def plotAxialShape(section, length: float, stations: int):
    """Plot physical section outlines at axial stations."""
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(7, 5))
    ax = fig.add_subplot(111, projection="3d")
    for z in np.linspace(0, length, stations):
        xy = np.asarray(section(float(z)).exterior.coords) * 1000
        ax.plot(xy[:, 0], xy[:, 1], np.full(len(xy), z * 1000))
    ax.set(xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)")
    return fig


@dataclass(frozen=True)
class Rectangle:
    width: float
    height: float

    def __post_init__(self) -> None:
        if not np.isfinite([self.width, self.height]).all() or min(self.width, self.height) <= 0:
            raise ValueError('Invalid rectangle dimensions')

    def plot(self):
        """Plot the physical rectangular domain."""
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        ax.add_patch(plt.Rectangle((0, 0), self.width * 1000, self.height * 1000, fill=False))
        ax.autoscale()
        ax.set_aspect("equal")
        ax.set(xlabel="x (mm)", ylabel="y (mm)")
        return fig


@dataclass(frozen=True)
class PipeDomain:
    """Straight circular fluid domain, composed of a cylindrical shape and length."""
    cylinder: Cylinder
    length: float

    def __post_init__(self) -> None:
        if not np.isfinite(self.length) or self.length <= 0:
            raise ValueError("Positive pipe length required")

    def plot(self, stations: int = 12):
        return self.cylinder.plot(self.length, stations)
