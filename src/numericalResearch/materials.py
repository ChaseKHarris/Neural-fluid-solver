"""Constant-property material definitions in SI units.

Presets are illustrative reference properties, not temperature correlations
or qualified design allowables. Override values for a particular experiment.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Material:
    """Shared thermal and inertial properties."""
    density: float
    conductivity: float
    specificHeat: float

    def __post_init__(self) -> None:
        values = (self.density, self.conductivity, self.specificHeat)
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("Positive finite material properties required")

    @property
    def alpha(self) -> float:
        return self.conductivity / (self.density * self.specificHeat)


@dataclass(frozen=True, init=False)
class Liquid(Material):
    """Newtonian incompressible liquid with dynamic viscosity in Pa s."""
    viscosity: float

    def __init__(self, density: float = 1000., viscosity: float = .001,
                 conductivity: float = .6, specificHeat: float = 4180.) -> None:
        for name, value in (("density", density), ("viscosity", viscosity),
                            ("conductivity", conductivity), ("specificHeat", specificHeat)):
            object.__setattr__(self, name, float(value))
        self.__post_init__()

    def __post_init__(self) -> None:
        super().__post_init__()
        if not np.isfinite(self.viscosity) or self.viscosity <= 0:
            raise ValueError("Positive finite viscosity required")

    @property
    def nu(self) -> float:
        return self.viscosity / self.density


class Water(Liquid):
    """Nominal room-temperature benchmark water (approximately 20 C)."""


class LiquidSodium(Liquid):
    """Illustrative constant properties near 400 C; not a validated correlation."""
    def __init__(self, density: float = 856., viscosity: float = .00028,
                 conductivity: float = 69., specificHeat: float = 1270.) -> None:
        super().__init__(density, viscosity, conductivity, specificHeat)


@dataclass(frozen=True)
class Solid(Material):
    """Linear isotropic elastic material with thermal properties."""
    youngModulus: float
    poissonRatio: float
    thermalExpansion: float

    def __post_init__(self) -> None:
        super().__post_init__()
        values = (self.youngModulus, self.poissonRatio, self.thermalExpansion)
        if not np.isfinite(values).all() or self.youngModulus <= 0 or not -1 < self.poissonRatio < .5:
            raise ValueError("Invalid isotropic elastic properties")


class Steel(Solid):
    """Illustrative room-temperature carbon steel, not grade-specific allowables."""
    def __init__(self, density: float = 7850., conductivity: float = 45.,
                 specificHeat: float = 470., youngModulus: float = 200e9,
                 poissonRatio: float = .3, thermalExpansion: float = 12e-6) -> None:
        super().__init__(density, conductivity, specificHeat, youngModulus, poissonRatio, thermalExpansion)
