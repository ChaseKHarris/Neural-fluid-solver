"""Model-facing mesh settings: all sizing, inflation and topology controls."""
from dataclasses import dataclass, field, replace
import numpy as np
from numericalResearch.geometry import AxisPlane, Domain
from numericalResearch.geometry.domainProfiles import bundleProfile, annularProfile
from .settings import RefinementSettings
from .seeds import SurfaceSeed, BundleSeeds
from .inflation import InflationZone, meshInflatedLayers
from .seededMesh import meshSeededSection
from .csgMesh import CSGMesher
from .meshLayers import MeshLayerStack, matchingLayers
from .axisymmetricGrid import AxisymmetricGrid
from numericalResearch.geometry.domainProfiles import rectangleProfile
from numericalResearch.geometry.shapes import Cylinder
from .mesh import Mesh
from .structuredTriangles import rectangleTriangles
from .annularPrisms import annularPrisms
from .steppedMesh import GradedAnnulusMesher

def _bind(mesh, geometry: Domain):
    if isinstance(mesh, Mesh):
        mesh.bindDomain(geometry)
    return mesh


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
class MeshSizing:
    """Common SI sizing and refinement controls.

    surfaceSeeds identify named geometry primitives. Inflation is independently
    applied to each named exposed surface and accepted seeds remain fixed.
    """
    size: float
    surfaceSeeds: tuple[SurfaceSeed, ...] = ()
    inflation: tuple[InflationZone, ...] = ()
    refinement: RefinementSettings = field(default_factory=RefinementSettings)
    chordTolerance: float = 5e-6
    minQuality: float = 0.
    maxElements: int = 2_000_000
    minimumGapCells: int = 3
    maximumGapCells: int = 6
    wireBias: float = 1.
    gradingLevels: int = 2
    sizeGrowth: float = 1.5

    def __post_init__(self):
        object.__setattr__(self, "surfaceSeeds", tuple(self.surfaceSeeds))
        object.__setattr__(self, "inflation", tuple(self.inflation))
        if not np.isfinite([self.size, self.chordTolerance]).all() or min(self.size, self.chordTolerance) <= 0:
            raise ValueError("Positive finite size and chord tolerance required")
        if not 0 <= self.minQuality <= 1 or self.maxElements < 1:
            raise ValueError("Invalid mesh quality or element budget")
        if not isinstance(self.gradingLevels,int) or not 0<=self.gradingLevels<=6 or not np.isfinite(self.sizeGrowth) or self.sizeGrowth<=1:
            raise ValueError("Invalid graded seeding settings")

    def bundleControls(self, geometry, *, axialPlanes=2):
        profile = bundleProfile(geometry)
        seeds = tuple(replace(seed, surface=geometry.component(seed.surface).patch)
                      for seed in self.surfaceSeeds)
        zones = tuple(replace(zone, surface=geometry.component(zone.surface).patch)
                      for zone in self.inflation)
        return profile, BundleSeeds(
            fluidSize=self.size, axialPlanes=axialPlanes,
            pinCircumferentialPoints=16, wireCircumferentialPoints=8,
            wireBias=self.wireBias, minimumGapCells=self.minimumGapCells,
            maximumGapCells=self.maximumGapCells, surfaceSeeds=seeds,
        ), zones


@dataclass(frozen=True)
class PlanarMeshSettings(MeshSizing):
    """Independent 2D triangles on a specified physical plane.

    algorithm='boolean' meshes arbitrary transverse CSG without inflation;
    'fitted' generates protected normal offset seeds on selected surfaces.
    """
    plane: AxisPlane = AxisPlane()
    algorithm: str = "boolean"

    def generate(self, geometry):
        if self.algorithm == "boolean":
            if self.inflation:
                raise ValueError("Select fitted algorithm for contour inflation")
            mesh = CSGMesher(size=self.size, surfaceSeeds=self.surfaceSeeds,
                             refinement=replace(self.refinement,maxElementSize=min(self.size,self.refinement.maxElementSize)), chordTolerance=self.chordTolerance,
                             minQuality=0., maxElements=self.maxElements, gradingLevels=self.gradingLevels, sizeGrowth=self.sizeGrowth).section(geometry, self.plane)
        elif self.algorithm == "fitted":
            profile, seeds, zones = self.bundleControls(geometry)
            if self.plane.axis != "z" or any(seed.axialSpacing is not None for seed in seeds.surfaceSeeds):
                raise ValueError("Fitted planar settings require z plane and transverse seeds")
            mesh = meshSeededSection(profile, self.plane.coordinate, seeds, zones,
                chordTolerance=self.chordTolerance,
                coreRefinementIterations=self.refinement.iterations,
                coreRefinementOptions=self.refinement.options(), minQuality=self.minQuality,
                gradingLevels=self.gradingLevels, sizeGrowth=self.sizeGrowth)
        else:
            raise ValueError("Unknown planar algorithm")
        if mesh.cellCount > self.maxElements:
            raise MemoryError("Planar mesh element budget exceeded")
        mesh.metrics.update(requestedMinimumQuality=self.minQuality,
                            qualityTargetMet=bool(mesh.metrics["minimumTriangleQuality"]>=self.minQuality))
        return _bind(mesh, geometry)


@dataclass(frozen=True)
class AxisymmetricMeshSettings:
    """Orthogonal axisymmetric finite volumes; shoulders must align with faces."""
    radialCells: int
    axialCells: int

    def generate(self, geometry):
        mesh = AxisymmetricGrid(annularProfile(geometry), self.radialCells, self.axialCells)
        mesh.domain = geometry
        return mesh


@dataclass(frozen=True)
class MeshLayerSettings(MeshSizing):
    """Generate an axial stack of matching triangular mesh layers.

    axialPlanes includes both endpoints; axialSpacing and axial surface seeds
    can increase the uniform station count. Fitted harmonic mapping preserves
    protected inflation seeds and rejects inverted triangles; it is not a full-turn guarantee.
    """
    axialPlanes: int = 5
    axialSpacing: float | None = None
    algorithm: str = "fitted"
    maxSweepSubdivisions: int = 8
    angularPoints: int = 96
    radialCells: int = 3
    supportFraction: float = .8
    optimizeAxialQuality: bool = False
    gapTarget: int | None = None
    coreSizeFactor: float = 1.

    def generate(self, geometry):
        if (self.gapTarget is not None and (not isinstance(self.gapTarget,int) or self.gapTarget<2)) or not np.isfinite(self.coreSizeFactor) or self.coreSizeFactor<1:
            raise ValueError('Invalid gap/core resolution controls')
        if self.algorithm not in ("fitted","radial","qualityRadial"):
            raise ValueError("Select fitted or radial matching layer algorithm")
        if self.axialPlanes < 2 or (self.axialSpacing is not None and self.axialSpacing <= 0):
            raise ValueError("Invalid axial layer settings")
        if self.axialSpacing is not None and not np.isfinite(self.axialSpacing):
            raise ValueError("Finite axial spacing required")
        if geometry.bounds[2] != 0:
            raise ValueError("Fitted sweep requires zero-origin geometry")
        count = max(self.axialPlanes, 1+int(np.ceil(geometry.length/self.axialSpacing))
                    if self.axialSpacing is not None else 2)
        profile, seeds, zones = self.bundleControls(geometry, axialPlanes=count)
        seeds = seeds.forSpan(profile, geometry.length)
        if self.algorithm == 'qualityRadial':
            from .qualityRadial import qualityRadialLayers
            s, sections, z = qualityRadialLayers(profile,seeds,zones,self.refinement,
                self.chordTolerance,self.angularPoints,self.radialCells,self.supportFraction,
                self.minQuality,self.maxElements,self.gradingLevels,self.sizeGrowth,self.optimizeAxialQuality,self.gapTarget,self.coreSizeFactor)
            return matchingLayers(geometry,profile,s,sections,z)
        if self.algorithm == 'radial':
            from .radialPrisms import radialMeshLayers
            s, sections, z = radialMeshLayers(profile,seeds,zones,self.refinement,
                self.chordTolerance,self.angularPoints,self.radialCells,self.supportFraction,
                self.minQuality,self.maxElements,self.gradingLevels,self.sizeGrowth)
            return matchingLayers(geometry, profile, s, sections, z)
        s, sections, z = meshInflatedLayers(
            profile, self.size, geometry.length/(seeds.axialPlanes-1),
            (0., geometry.length), zones, chordTolerance=self.chordTolerance,
            minQuality=self.minQuality, maxElements=self.maxElements, seeds=seeds,
            coreRefinementIterations=self.refinement.iterations,
            coreRefinementOptions=self.refinement.options(), elementType="prism",
            maxSweepSubdivisions=self.maxSweepSubdivisions, gradingLevels=self.gradingLevels,
            sizeGrowth=self.sizeGrowth,
        )
        return matchingLayers(geometry, profile, s, sections, z)


@dataclass(frozen=True)
class PrismMeshSettings:
    """Connect previously generated, matching axial triangle layers."""
    layers: MeshLayerStack
    minQuality: float = 0.
    maxElements: int = 2_000_000

    def generate(self, geometry):
        if self.layers.geometry != geometry:
            raise ValueError("Layer stack belongs to a different model geometry")
        return self.layers.connect(minQuality=self.minQuality, maxElements=self.maxElements)


@dataclass(frozen=True)
class VolumeMeshSettings(MeshLayerSettings):
    """3D volume settings: fitted prisms or constant-section Boolean prisms.

    For explicit review of every axial layer, use MeshLayerSettings followed by
    PrismMeshSettings instead. No arbitrary nonconforming layer connection.
    """
    elementType: str = "prism"

    def generate(self, geometry):
        if self.elementType != "prism":
            raise ValueError("This settings object currently supports prisms")
        if self.algorithm == "boolean":
            if self.inflation:
                raise ValueError("Boolean extrusion does not support inflation")
            dz = min(self.axialSpacing or self.size, geometry.length/(self.axialPlanes-1))
            mesh = CSGMesher(size=self.size, surfaceSeeds=self.surfaceSeeds,
                axialSpacing=dz, refinement=replace(self.refinement,maxElementSize=min(self.size,self.refinement.maxElementSize)),
                chordTolerance=self.chordTolerance, minQuality=0., maxElements=self.maxElements,
                gradingLevels=self.gradingLevels, sizeGrowth=self.sizeGrowth).volume(geometry)
            mesh.metrics.update(requestedMinimumQuality=self.minQuality,
                                qualityTargetMet=bool(mesh.metrics["minimumPrismQuality"]>=self.minQuality))
            return _bind(mesh, geometry)
        layers = super().generate(geometry)
        return layers.connect(minQuality=self.minQuality, maxElements=self.maxElements)


@dataclass(frozen=True)
class StructuredPlanarMeshSettings:
    """Cartesian triangles with explicit subdivisions on a rectangular domain."""
    cellsX: int
    cellsY: int

    def generate(self, geometry):
        shape = rectangleProfile(geometry)
        return _bind(rectangleTriangles(shape.width, shape.height, self.cellsX, self.cellsY), geometry)


@dataclass(frozen=True)
class AnnularPrismMeshSettings:
    """Straight concentric annulus, uniform radial, angular and axial counts."""
    radialCells: int
    angularCells: int
    axialCells: int

    def generate(self, geometry):
        profile = annularProfile(geometry, innerPatch="inner")
        if len(set(profile.innerRadii)) != 1:
            raise ValueError("Changing annulus radii require graded mesh settings")
        mesh = annularPrisms(profile.a, profile.b, profile.length,
                             self.radialCells, self.angularCells, self.axialCells)[0]
        return _bind(mesh, geometry)


@dataclass(frozen=True)
class GradedMeshSettings:
    """Graded concentric meridional triangles or 3D prisms including shoulders."""
    coreSpacing: float = .001
    layers: int = 2
    totalThickness: float = .0004
    growth: float = 1.25
    angularPoints: int = 16
    symmetricDiagonals: bool = True
    axialSpacing: float | None = None
    surfaceSeeds: tuple[SurfaceSeed, ...] = ()
    dimension: int = 3
    periodicStencil: bool = False
    compact: bool = True

    def generate(self, geometry):
        if self.dimension not in (2,3) or self.dimension == 2 and self.periodicStencil:
            raise ValueError("Invalid graded mesh dimension or periodicity")
        profile = annularProfile(geometry)
        strategy = _gradedMesher(geometry, GradedAnnulusMesher(
            coreSpacing=self.coreSpacing, layers=self.layers,
            totalThickness=self.totalThickness, growth=self.growth,
            angularPoints=self.angularPoints, symmetricDiagonals=self.symmetricDiagonals,
            axialSpacing=self.axialSpacing, surfaceSeeds=self.surfaceSeeds,
        ), self.dimension)
        if self.periodicStencil:
            return replace(strategy.periodicStencil(profile, compact=self.compact), domain=geometry)
        mesh = strategy.mesh(profile, self.dimension)
        if self.dimension == 3:
            mesh.radialStations = strategy._partition(sorted(set((*profile.innerRadii, profile.outerRadius))), "radial")
            mesh.axialStations = strategy._partition(profile.axialStations, "axial")
        return _bind(mesh, geometry)
