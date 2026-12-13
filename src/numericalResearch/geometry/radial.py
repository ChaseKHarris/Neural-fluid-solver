"""Uniform axisymmetric annular control volumes, per radian and unit length."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class RadialGrid:
    radius: float
    cells: int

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
