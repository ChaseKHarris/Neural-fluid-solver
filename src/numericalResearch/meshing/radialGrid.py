"""Uniform axisymmetric annular control volumes, per radian and unit length."""
from dataclasses import dataclass
from numericalResearch.geometry.domains import Domain
import numpy as np

@dataclass(frozen=True)
class RadialGrid:
    radius: float
    cells: int
    domain: Domain | None = None

    def __post_init__(self):
        if not np.isfinite(self.radius) or self.radius <= 0 or not isinstance(self.cells, int) or self.cells < 4:
            raise ValueError('Positive radius and at least four cells required')

    @property
    def spacing(self):
        return self.radius / self.cells

    @property
    def faces(self):
        return np.linspace(0, self.radius, self.cells + 1)

    @property
    def centers(self):
        f = self.faces
        return (f[1:] + f[:-1]) / 2

    @property
    def weights(self):
        return np.diff(self.faces**2) / 2


    @property
    def surfaceNames(self) -> tuple[str, ...]:
        """Wall plus analytical inlet/outlet planes of the reduced pipe model."""
        return ("wall", "inlet", "outlet")

    def plot(self):
        """Plot radial control-volume boundaries and their cell centers."""
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        for radius in self.faces[1:]:
            ax.add_patch(plt.Circle((0, 0), radius * 1000, fill=False, linewidth=.6))
        ax.scatter(self.centers * 1000, np.zeros(self.cells), s=6)
        ax.autoscale()
        ax.set_aspect("equal")
        ax.set(xlabel="x (mm)", ylabel="y (mm)")
        return fig


@dataclass(frozen=True)
class RadialMesh:
    """Reduced one-dimensional radial finite-volume mesh request."""
    cells: int

    def generate(self, geometry, mesher=None) -> RadialGrid:
        from numericalResearch.geometry.domainProfiles import pipeProfile
        if mesher is not None:
            raise TypeError('Radial mesh uses its own cell count')
        profile = pipeProfile(geometry)
        return RadialGrid(profile.shape.radius, self.cells, geometry)
