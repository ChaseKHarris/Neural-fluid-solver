"""Model-facing mesh settings: all sizing, inflation and topology controls."""
from dataclasses import dataclass, field, replace
import numpy as np
from numericalResearch.geometry import AxisPlane
from numericalResearch.geometry.domainProfiles import bundleProfile, annularProfile
from .settings import RefinementSettings
from .seeds import SurfaceSeed, BundleSeeds
from .inflation import InflationZone, meshInflatedLayers
from .seededMesh import meshSeededSection
from .csgMesh import CSGMesher
from .meshLayers import MeshLayerStack, matchingLayers
from .axisymmetricGrid import AxisymmetricGrid
from .meshSettings import _bind


@dataclass(frozen=True)
class MeshSizing:
    """Common SI sizing and refinement controls.

    surfaceSeeds identify named geometry primitives. Inflation on a wire
    covers its connected pin/wire contour; distinct wall tags are retained.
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

    def __post_init__(self):
        object.__setattr__(self, "surfaceSeeds", tuple(self.surfaceSeeds))
        object.__setattr__(self, "inflation", tuple(self.inflation))
        if not np.isfinite([self.size, self.chordTolerance]).all() or min(self.size, self.chordTolerance) <= 0:
            raise ValueError("Positive finite size and chord tolerance required")
        if not 0 <= self.minQuality <= 1 or self.maxElements < 1:
            raise ValueError("Invalid mesh quality or element budget")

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
    'fitted' reserves conforming wall strips around supported pin/wire contours.
    """
    plane: AxisPlane = AxisPlane()
    algorithm: str = "boolean"

    def generate(self, geometry):
        if self.algorithm == "boolean":
            if self.inflation:
                raise ValueError("Select fitted algorithm for contour inflation")
            mesh = CSGMesher(size=self.size, surfaceSeeds=self.surfaceSeeds,
                             refinement=self.refinement, chordTolerance=self.chordTolerance,
                             minQuality=self.minQuality, maxElements=self.maxElements).section(geometry, self.plane)
        elif self.algorithm == "fitted":
            profile, seeds, zones = self.bundleControls(geometry)
            if self.plane.axis != "z" or any(seed.axialSpacing is not None for seed in seeds.surfaceSeeds):
                raise ValueError("Fitted planar settings require z plane and transverse seeds")
            mesh = meshSeededSection(profile, self.plane.coordinate, seeds, zones,
                chordTolerance=self.chordTolerance,
                coreRefinementIterations=self.refinement.iterations,
                coreRefinementOptions=self.refinement.options(), minQuality=self.minQuality)
        else:
            raise ValueError("Unknown planar algorithm")
        if mesh.cellCount > self.maxElements:
            raise MemoryError("Planar mesh element budget exceeded")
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
    wall strips and rejects inverted triangles; it is not a full-turn guarantee.
    """
    axialPlanes: int = 5
    axialSpacing: float | None = None
    algorithm: str = "fitted"

    def generate(self, geometry):
        if self.algorithm != "fitted":
            raise ValueError("Matching layer algorithm currently supports fitted sweep")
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
        s, sections, z = meshInflatedLayers(
            profile, self.size, geometry.length/(seeds.axialPlanes-1),
            (0., geometry.length), zones, chordTolerance=self.chordTolerance,
            minQuality=self.minQuality, maxElements=self.maxElements, seeds=seeds,
            coreRefinementIterations=self.refinement.iterations,
            coreRefinementOptions=self.refinement.options(), elementType="prism",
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
            return _bind(CSGMesher(size=self.size, surfaceSeeds=self.surfaceSeeds,
                axialSpacing=dz, refinement=self.refinement, chordTolerance=self.chordTolerance,
                minQuality=self.minQuality, maxElements=self.maxElements).volume(geometry), geometry)
        layers = super().generate(geometry)
        return layers.connect(minQuality=self.minQuality, maxElements=self.maxElements)
