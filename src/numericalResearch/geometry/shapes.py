"""Reusable axial shapes; sections are actual planar geometry, not mesh data."""
from dataclasses import dataclass
import numpy as np
from shapely.geometry import Point, Polygon


def circle(center, radius, tol, extra=None):
    if not np.isfinite(tol) or tol <= 0: raise ValueError('Positive chord tolerance required')
    a=np.arccos(1-min(tol/radius,.5))
    n=max(8,int(np.ceil(np.pi/(4*a))))
    if extra is None: return Point(center).buffer(radius,quad_segs=n)
    # Insert exact bridge endpoints into arc discretization, avoiding artificial tiny tangent slivers.
    center=np.asarray(center); extra=np.unique(np.asarray(extra),axis=0)
    theta=np.arange(4*n)*2*np.pi/(4*n); t=np.mod(np.arctan2((extra-center)[:,1],(extra-center)[:,0]),2*np.pi)
    keep=np.all(np.abs(np.angle(np.exp(1j*(theta[:,None]-t))))>1e-10,axis=1)
    angles=np.r_[theta[keep],t]; vertices=np.vstack((center+radius*np.column_stack((np.cos(theta[keep]),np.sin(theta[keep]))),extra))
    return Polygon(vertices[np.argsort(angles)])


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
    pinRadius: float | None = None
    junctionFill: float = 0.

    def __post_init__(self) -> None:
        object.__setattr__(self, 'axisCenter', tuple(self.axisCenter))
        if not np.isfinite([self.orbitRadius, self.diameter, self.pitchLength, self.clockingDeg, *self.axisCenter]).all() or min(self.diameter, self.pitchLength) <= 0 or self.orbitRadius < 0 or self.handedness not in (-1, 1):
            raise ValueError('Invalid helical shape')
        if not np.isfinite(self.junctionFill) or not 0 <= self.junctionFill <= 1:
            raise ValueError("Junction fill must lie between zero and one")
        if self.pinRadius is not None and (not np.isfinite(self.pinRadius) or self.pinRadius <= 0):
            raise ValueError("Positive finite pin radius required")
        if self.junctionFill:
            if self.pinRadius is None:
                raise ValueError("Tangent fill requires pinRadius")
            overlap = self.pinRadius + self.diameter / 2 - self.orbitRadius
            if overlap < -1e-14 or overlap >= self.diameter / 2:
                raise ValueError("Tangent fill requires a touching or partially overlapping pin")

    def angle(self, z: float) -> float:
        return np.deg2rad(self.clockingDeg) + self.handedness * 2 * np.pi * z / self.pitchLength

    def center(self, z: float) -> np.ndarray:
        angle = self.angle(z)
        return np.asarray(self.axisCenter) + self.orbitRadius * np.array([np.cos(angle), np.sin(angle)])

    def bridge(self, z: float) -> np.ndarray | None:
        """Rotating wire-tangent quadrilateral; one means a common external tangent.

        Fill interpolates the wire contact angle, not the filled volume fraction.
        The two pin endpoints are the first intersections of the tangent rays.
        """
        if not self.junctionFill:
            return None
        R, r, d = self.pinRadius, self.diameter / 2, self.orbitRadius
        xi = (d*d + R*R - r*r) / (2*d)
        yi = np.sqrt(max(0., R*R - xi*xi))
        start = np.arctan2(yi, xi-d)
        limit = np.arccos(np.clip((R-r)/d, -1., 1.))
        beta = (1-self.junctionFill)*start + self.junctionFill*limit
        n = np.array([np.cos(beta), np.sin(beta)])
        t = np.array([-n[1], n[0]])
        W = np.array([d, 0.]) + r*n
        h = d*n[0] + r
        P = R*n if self.junctionFill == 1 else h*n - np.sqrt(max(0., (R-h)*(R+h)))*t
        vertices = np.array([P, W, W*[1, -1], P*[1, -1]])
        a = self.angle(z)
        rotation = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
        return vertices @ rotation + self.axisCenter

    def section(self, z: float, tolerance: float = 1e-5) -> Polygon:
        """Wire circle plus optional tangent bridge, belonging to the wire."""
        bridge = self.bridge(z)
        wire = circle(self.center(z), self.diameter/2, tolerance,
                      None if bridge is None else bridge[[1, 2]])
        return wire if bridge is None else wire.union(Polygon(bridge))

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

