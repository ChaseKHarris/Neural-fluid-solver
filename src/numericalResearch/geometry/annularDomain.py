"""Composable concentric annular geometry, with piecewise-constant axial radius."""
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


@dataclass(frozen=True)
class AnnularDomain:
    """One circular duct with a piecewise-constant inner wall, in SI units.

    Stations include zero and the full axial length. Each interval has one
    radius. Discontinuities define radial shoulders rather than ramps.
    """

    outerRadius: float
    axialStations: tuple[float, ...]
    innerRadii: tuple[float, ...]

    def __post_init__(self) -> None:
        stations = np.asarray(self.axialStations)
        radii = np.asarray(self.innerRadii)
        if len(stations) != len(radii) + 1 or len(radii) < 1:
            raise ValueError("One inner radius per axial interval is required")
        if not np.isfinite(stations).all() or stations[0] != 0 or np.any(np.diff(stations) <= 0):
            raise ValueError("Stations must increase strictly from zero")
        if not np.isfinite(self.outerRadius) or not np.isfinite(radii).all():
            raise ValueError("Finite radii required")
        if np.any(radii <= 0) or np.any(radii >= self.outerRadius):
            raise ValueError("Inner radii must be inside the outer wall")

    @property
    def bounds(self) -> tuple[float, ...]:
        return (-self.outerRadius, -self.outerRadius, 0., self.outerRadius, self.outerRadius, self.length)

    def section(self, z: float, chordTolerance: float = 1e-5):
        """Physical annular cross-section at an axial coordinate."""
        from .shapes import Cylinder
        return Cylinder(self.outerRadius).section(chordTolerance).difference(
            Cylinder(float(self.innerRadiusAt(z))).section(chordTolerance))

    def plot(self, *, z: float | None = None, stations: int = 12):
        """Plot a section or axial geometry outline."""
        from numericalResearch.meshing.plotting import plotGeometry, plotSection
        return plotGeometry(self, stations=stations) if z is None else plotSection(self, z)

    @property
    def length(self) -> float:
        return self.axialStations[-1]

    @property
    def a(self) -> float:
        """Inlet inner radius, for annular flow operators."""
        return self.innerRadii[0]

    @property
    def b(self) -> float:
        """Outer radius, for annular flow operators."""
        return self.outerRadius

    @property
    def area(self) -> float:
        """Exact circular inlet flow area."""
        return float(np.pi * (self.b**2 - self.a**2))

    @property
    def volume(self) -> float:
        """Exact fluid volume, including all axial intervals."""
        areas = np.pi * (self.b**2 - np.asarray(self.innerRadii)**2)
        return float(areas @ np.diff(self.axialStations))

    @property
    def heatedArea(self) -> float:
        """Exposed inner cylindrical walls and radial shoulders."""
        radii = np.asarray(self.innerRadii)
        cylindrical = 2 * np.pi * np.dot(radii, np.diff(self.axialStations))
        shoulders = np.pi * np.abs(np.diff(radii**2)).sum()
        return float(cylindrical + shoulders)

    def innerRadiusAt(self, z: ArrayLike) -> NDArray[np.float64]:
        """Local radius in interval interiors; larger radius on shoulder planes."""
        z = np.asarray(z, dtype=float)
        if not np.isfinite(z).all() or np.any(z < 0) or np.any(z > self.length):
            raise ValueError("Axial coordinate outside domain")
        stations = np.asarray(self.axialStations)
        right = np.minimum(np.searchsorted(stations, z, side="right") - 1, len(self.innerRadii) - 1)
        left = np.maximum(np.searchsorted(stations, z, side="left") - 1, 0)
        radii = np.asarray(self.innerRadii)
        return np.maximum(radii[left], radii[right])

    def wallDistance(self, r: ArrayLike, z: ArrayLike) -> NDArray[np.float64]:
        """Shortest distance to outer duct or finite inner wall segments."""
        r, z = np.broadcast_arrays(np.asarray(r, dtype=float), np.asarray(z, dtype=float))
        distance = np.maximum(self.outerRadius - r, 0)

        # Cylindrical wall segments, limited to their axial intervals.
        for a, z0, z1 in zip(self.innerRadii, self.axialStations[:-1], self.axialStations[1:]):
            dz = np.maximum(np.maximum(z0 - z, z - z1), 0)
            distance = np.minimum(distance, np.hypot(r - a, dz))

        # Radial shoulders connecting neighboring wall segments.
        for a, b, station in zip(self.innerRadii[:-1], self.innerRadii[1:], self.axialStations[1:-1]):
            dr = np.maximum(np.maximum(min(a, b) - r, r - max(a, b)), 0)
            distance = np.minimum(distance, np.hypot(dr, z - station))
        return distance


def annularDomain(
    innerRadius: float,
    outerRadius: float,
    length: float,
    radiusChanges: tuple[tuple[float, float], ...] = (),
) -> AnnularDomain:
    """Build an annulus from its initial radius and (axial position, new radius).

    A straight annulus requires no changes. A localized constriction is a
    radius increase followed by a return to the initial radius.
    """
    stations = (0.0, *(float(z) for z, _ in radiusChanges), float(length))
    radii = (float(innerRadius), *(float(r) for _, r in radiusChanges))
    return AnnularDomain(float(outerRadius), stations, radii)
