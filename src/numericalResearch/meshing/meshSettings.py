"""Public dimension-specific requests for typed physical domains.

The request chooses an existing numerical meshing strategy. Specialized
profiles are recognized exactly; arbitrary Boolean expressions are never
silently replaced by a simpler shape.
"""
from dataclasses import dataclass, replace
import numpy as np

from numericalResearch.geometry import AxisPlane, Domain
from numericalResearch.geometry.domainProfiles import annularProfile, rectangleProfile, bundleProfile
from numericalResearch.geometry.shapes import Cylinder
from .structuredTriangles import rectangleTriangles
from .annularPrisms import annularPrisms
from .steppedMesh import GradedAnnulusMesher
from .settings import SeededMesher
from .radialPrisms import RadialPrismMesher
from .csgMesh import CSGMesher
from .mesh import Mesh
from .axisymmetricGrid import AxisymmetricGrid


def _bind(mesh, geometry: Domain):
    if isinstance(mesh, Mesh):
        mesh.bindDomain(geometry)
    return mesh


def _bundleMesher(geometry: Domain, mesher):
    """Translate explicit primitive identities to the specialized bundle patches."""
    profile = bundleProfile(geometry)
    seeds = mesher.seeds
    named = tuple(replace(seed, surface=geometry.component(seed.surface).patch)
                  for seed in seeds.surfaceSeeds)
    return profile, replace(mesher, seeds=replace(seeds, surfaceSeeds=named))


def _gradedMesher(geometry: Domain, mesher: GradedAnnulusMesher, dimension: int) -> GradedAnnulusMesher:
    """Resolve per-cylinder targets to shared angular and axial subdivisions."""
    angular = mesher.angularPoints
    axial = mesher.axialSpacing
    for seed in mesher.surfaceSeeds:
        leaf = geometry.component(seed.surface)
        if not isinstance(leaf.shape, Cylinder) or seed.pointsPerFace is not None:
            raise ValueError("Graded annular seeds require circular primitive surfaces")
        if dimension == 2 and seed.circumferentialPoints is not None:
            raise ValueError("Circumferential counts require a 3D mesh")
        if seed.circumferentialPoints is not None:
            angular = max(angular, seed.circumferentialPoints)
        if seed.surfaceSpacing is not None:
            axial = min(axial or seed.surfaceSpacing, seed.surfaceSpacing)
            if dimension == 3:
                angular = max(angular, int(np.ceil(2*np.pi*leaf.shape.radius/seed.surfaceSpacing)))
        if seed.axialSpacing is not None:
            axial = min(axial or seed.axialSpacing, seed.axialSpacing)
    if mesher.symmetricDiagonals and angular % 2 and angular != mesher.angularPoints:
        angular += 1
    return replace(mesher, angularPoints=angular, axialSpacing=axial, surfaceSeeds=())


@dataclass(frozen=True)
class Mesh2D:
    """A physical transverse section, rectangle or meridional annular mesh."""
    plane: AxisPlane = AxisPlane()
    cellsX: int | None = None
    cellsY: int | None = None
    radialCells: int | None = None
    axialCells: int | None = None

    def generate(self, geometry: Domain, mesher=None) -> Mesh | AxisymmetricGrid:
        if not isinstance(geometry, Domain):
            raise TypeError("Mesh requests require a named physical Domain")
        counts = (self.cellsX, self.cellsY, self.radialCells, self.axialCells)
        if isinstance(mesher, CSGMesher):
            if any(n is not None for n in counts):
                raise ValueError("Set sizing on CSGMesher")
            return _bind(mesher.section(geometry, self.plane), geometry)
        if self.radialCells is not None or self.axialCells is not None:
            if mesher is not None or self.plane.axis != "y" or self.plane.coordinate != 0 or self.radialCells is None or self.axialCells is None or self.cellsX is not None or self.cellsY is not None:
                raise ValueError("Orthogonal annular FV requires radial/axial counts and y=0")
            mesh = AxisymmetricGrid(annularProfile(geometry), self.radialCells, self.axialCells)
            mesh.domain = geometry
            return mesh
        if self.cellsX is not None or self.cellsY is not None:
            if mesher is not None or self.cellsX is None or self.cellsY is None or self.plane != AxisPlane():
                raise ValueError("Structured rectangle requires two counts and z=0")
            shape = rectangleProfile(geometry)
            return _bind(rectangleTriangles(shape.width, shape.height, self.cellsX, self.cellsY), geometry)
        if isinstance(mesher, GradedAnnulusMesher):
            if self.plane.axis != "y" or self.plane.coordinate != 0:
                raise ValueError("Graded meridional mesh requires y=0")
            profile = annularProfile(geometry)
            return _bind(_gradedMesher(geometry, mesher, 2).mesh(profile, 2), geometry)
        if isinstance(mesher, (SeededMesher, RadialPrismMesher)):
            profile, strategy = _bundleMesher(geometry, mesher)
            if any(seed.axialSpacing is not None for seed in strategy.seeds.surfaceSeeds):
                raise ValueError("Axial surface spacing requires a 3D mesh request")
            if isinstance(strategy, RadialPrismMesher):
                if self.plane.axis != "z":
                    raise ValueError("Radial meshing is transverse only")
                return _bind(strategy.section(profile, self.plane.coordinate), geometry)
            return _bind(strategy.section(profile, self.plane), geometry)
        raise TypeError("Unsupported 2D meshing request; choose a mesher")


@dataclass(frozen=True)
class Mesh3D:
    """Volume request with explicit element and periodicity choices."""
    radialCells: int | None = None
    angularCells: int | None = None
    axialCells: int | None = None
    periodicStencil: bool = False
    compact: bool = True
    elementType: str = "prism"

    def generate(self, geometry: Domain, mesher=None):
        if not isinstance(geometry, Domain):
            raise TypeError("Mesh requests require a named physical Domain")
        counts = (self.radialCells, self.angularCells, self.axialCells)
        if mesher is None:
            if self.periodicStencil or self.elementType != "prism" or any(n is None for n in counts):
                raise ValueError("Straight annulus requires three prism subdivision counts")
            profile = annularProfile(geometry, innerPatch="inner")
            if len(set(profile.innerRadii)) != 1:
                raise ValueError("Use a graded annulus mesher for changing radii")
            mesh = annularPrisms(profile.a, profile.b, profile.length, *counts)[0]
            return _bind(mesh, geometry)
        if any(n is not None for n in counts):
            raise ValueError("Set counts on the selected mesher, not the volume request")
        if isinstance(mesher, GradedAnnulusMesher):
            if self.elementType != "prism":
                raise ValueError("Graded annulus supports prisms")
            profile = annularProfile(geometry)
            strategy = _gradedMesher(geometry, mesher, 3)
            if self.periodicStencil:
                return replace(strategy.periodicStencil(profile, compact=self.compact), domain=geometry)
            mesh = strategy.mesh(profile, 3)
            mesh.radialStations = strategy._partition(sorted(set((*profile.innerRadii, profile.outerRadius))), "radial")
            mesh.axialStations = strategy._partition(profile.axialStations, "axial")
            return _bind(mesh, geometry)
        if self.periodicStencil:
            raise ValueError("Compact stencil requires a graded concentric annulus")
        if isinstance(mesher, CSGMesher):
            if self.elementType != "prism":
                raise ValueError("General CSG extrusion supports prisms")
            return _bind(mesher.volume(geometry), geometry)
        if isinstance(mesher, (SeededMesher, RadialPrismMesher)):
            profile, strategy = _bundleMesher(geometry, mesher)
            if isinstance(strategy, RadialPrismMesher):
                if self.elementType != "prism":
                    raise ValueError("Radial sweep supports prisms")
                return _bind(strategy.volume(profile), geometry)
            return _bind(strategy.volume(profile, elementType=self.elementType), geometry)
        raise TypeError("Unsupported 3D meshing request; choose a mesher")
