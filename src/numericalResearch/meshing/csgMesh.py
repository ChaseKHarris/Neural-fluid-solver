"""General Boolean-section triangles and constant-section prism sweeps."""
from dataclasses import dataclass, field
from numbers import Integral

import numpy as np

from numericalResearch.geometry import Domain, AxisPlane
from numericalResearch.geometry.shapes import Cylinder, PolygonSurface, HelicalWire
from numericalResearch.geometry.geometryIO import geometryFingerprint
from .seeds import SurfaceSeed
from .settings import RefinementSettings
from .fittedSection import meshFittedSection
from .prisms import buildPrismMesh
from .mesh import SectionMesh, PrismMesh


@dataclass(frozen=True)
class CSGMesher:
    """Mesh a named CSG section or extrude a constant section.

    Sizes and counts are resolution targets. The boundary recovery algorithm
    may add points. A varying-section 3D CSG must use a supported specialized
    mesher, not an unvalidated linear interpolation of unrelated sections.
    """
    size: float
    surfaceSeeds: tuple[SurfaceSeed, ...] = ()
    axialSpacing: float | None = None
    refinement: RefinementSettings = field(default_factory=RefinementSettings)
    chordTolerance: float = 5e-6
    minQuality: float = 0.
    maxElements: int = 2_000_000
    gradingLevels: int = 0
    sizeGrowth: float = 1.5

    def __post_init__(self) -> None:
        object.__setattr__(self, "surfaceSeeds", tuple(self.surfaceSeeds))
        if not np.isfinite([self.size, self.chordTolerance]).all() or min(self.size, self.chordTolerance) <= 0:
            raise ValueError("Positive finite size and chord tolerance required")
        if self.axialSpacing is not None and (not np.isfinite(self.axialSpacing) or self.axialSpacing <= 0):
            raise ValueError("Positive axial spacing required")
        if not 0 <= self.minQuality <= 1 or not isinstance(self.maxElements, Integral) or self.maxElements < 1:
            raise ValueError("Invalid quality or element budget")
        names = [seed.surface for seed in self.surfaceSeeds]
        if len(names) != len(set(names)):
            raise ValueError("Duplicate surface seeds")

    def _targets(self, geometry: Domain, *, volume: bool) -> dict[str, float]:
        """Convert each primitive-specific target to an actual segment length."""
        targets = {patch: self.size for patch in geometry.surfaceNames()}
        for seed in self.surfaceSeeds:
            leaf = geometry.component(seed.surface)
            shape = leaf.shape
            if seed.axialSpacing is not None and not volume:
                raise ValueError("Axial seeds require a volume mesh")
            h = targets[leaf.patch]
            if seed.surfaceSpacing is not None:
                h = min(h, seed.surfaceSpacing)
            if seed.circumferentialPoints is not None:
                if not isinstance(shape, (Cylinder, HelicalWire)):
                    raise ValueError("Circumferential seeds require a circular shape")
                radius = shape.radius if isinstance(shape, Cylinder) else shape.diameter / 2
                h = min(h, 2 * np.pi * radius / seed.circumferentialPoints)
            if seed.pointsPerFace is not None:
                if not isinstance(shape, PolygonSurface):
                    raise ValueError("Per-face seeds require a regular polygon")
                h = min(h, 2 * shape.apothem * np.tan(np.pi / shape.sides) / seed.pointsPerFace)
            targets[leaf.patch] = h
        return targets

    def _section(self, geometry: Domain, z: float, *, volume: bool) -> SectionMesh:
        targets = self._targets(geometry, volume=volume)
        if geometry.section(z, self.chordTolerance).is_empty:
            raise ValueError("Requested section is empty")
        # Assign target lengths to the exposed Boolean boundary segments.
        def spacing(midpoints: np.ndarray) -> np.ndarray:
            names = geometry.boundaryOwners(midpoints, z, self.chordTolerance)
            return np.asarray([targets[name] for name in names])
        mesh = meshFittedSection(
            geometry, z, self.size, chordTolerance=self.chordTolerance,
            minQuality=self.minQuality, boundarySpacing=spacing,
            refinementIterations=self.refinement.iterations,
            refinementOptions=self.refinement.options(), interiorPattern="triangular",
            gradingLevels=self.gradingLevels,sizeGrowth=self.sizeGrowth,
        )
        if mesh.cellCount > self.maxElements:
            raise MemoryError("CSG section exceeds element budget")
        mesh.metrics["surfaceTargetSpacing"] = targets
        mesh.metrics["surfaceSeedCounts"] = {
            name: len(mesh.surface(name).nodeIds) for name in mesh.surfaceNames
        }
        return mesh

    def section(self, geometry: Domain, plane: AxisPlane = AxisPlane()) -> SectionMesh:
        """Generate a transverse mesh directly from Boolean geometry."""
        if plane.axis != "z":
            raise ValueError("General CSG meshing currently supports transverse sections")
        if self.axialSpacing is not None:
            raise ValueError("Axial spacing requires a volume mesh")
        return self._section(geometry, plane.coordinate, volume=False)

    def volume(self, geometry: Domain) -> PrismMesh:
        """Extrude an unchanged Boolean section into a conforming prism mesh."""
        if geometry.length <= 0 or not geometry.constantSection:
            raise ValueError("General CSG volume sweep requires a positive-length constant section")
        lo, hi = geometry.bounds[2], geometry.bounds[5]
        section = self._section(geometry, lo, volume=True)
        spacing = min([self.axialSpacing or self.size] + [
            seed.axialSpacing for seed in self.surfaceSeeds if seed.axialSpacing is not None
        ])
        z = np.linspace(lo, hi, int(np.ceil((hi-lo)/spacing))+1)
        if section.cellCount * (len(z)-1) > self.maxElements:
            raise MemoryError("CSG volume mesh exceeds element budget")
        points = np.vstack([np.column_stack((section.points, np.full(section.nodeCount, t))) for t in z])
        section.metrics["inflationZones"] = []
        section.metrics["coreElements"] = section.cellCount
        mesh = buildPrismMesh(geometry, section, points, z, self.minQuality)
        mesh.geometryFingerprint = geometryFingerprint(geometry)
        mesh.metrics["surfaceTargetSpacing"] = section.metrics["surfaceTargetSpacing"]
        return mesh
