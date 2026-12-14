"""Dimension-specific mesh generation requests; incompatible controls fail explicitly."""
from dataclasses import dataclass
from numericalResearch.geometry import AxisPlane, Rectangle, AnnularDomain, BundleGeometry
from .structuredTriangles import rectangleTriangles
from .annularPrisms import annularPrisms
from .steppedMesh import GradedAnnulusMesher
from .settings import SeededMesher
from .radialPrisms import RadialPrismMesher
from .mesh import Mesh
from .axisymmetricGrid import AxisymmetricGrid


@dataclass(frozen=True)
class Mesh2D:
    """Physical 2D mesh request; rectangle grid, section or meridional mesh."""
    plane: AxisPlane = AxisPlane()
    cellsX: int | None = None
    cellsY: int | None = None
    radialCells: int | None = None
    axialCells: int | None = None

    def generate(self, geometry, mesher=None) -> Mesh | AxisymmetricGrid:
        """Dispatch to the selected 2D meshing algorithm."""
        if self.radialCells is not None or self.axialCells is not None:
            if not isinstance(geometry, AnnularDomain) or mesher is not None or self.plane.axis != 'y' or self.plane.coordinate != 0 or self.radialCells is None or self.axialCells is None or self.cellsX is not None or self.cellsY is not None:
                raise ValueError('Orthogonal annular FV requires radial/axial counts and y=0')
            return AxisymmetricGrid(geometry, self.radialCells, self.axialCells)
        if isinstance(geometry, Rectangle):
            if mesher is not None or self.cellsX is None or self.cellsY is None:
                raise ValueError("Rectangle requires cellsX and cellsY")
            return rectangleTriangles(geometry.width, geometry.height, self.cellsX, self.cellsY)
        if self.cellsX is not None or self.cellsY is not None:
            raise ValueError("Cartesian cell counts apply only to rectangles")
        if isinstance(geometry, AnnularDomain) and isinstance(mesher, GradedAnnulusMesher):
            if self.plane.axis != "y" or self.plane.coordinate != 0:
                raise ValueError("Graded meridional mesh requires y=0")
            return mesher.mesh(geometry, 2)
        if isinstance(geometry, BundleGeometry) and isinstance(mesher, (SeededMesher, RadialPrismMesher)):
            if any(seed.axialSpacing is not None for seed in mesher.seeds.surfaceSeeds):
                raise ValueError('Axial surface spacing requires a 3D mesh request')
        if isinstance(geometry, BundleGeometry) and isinstance(mesher, SeededMesher):
            return mesher.section(geometry, self.plane)
        if isinstance(geometry, BundleGeometry) and isinstance(mesher, RadialPrismMesher):
            if self.plane.axis != "z":
                raise ValueError("Radial meshing is transverse only")
            return mesher.section(geometry, self.plane.coordinate)
        raise TypeError("Unsupported 2D geometry/mesher combination")


@dataclass(frozen=True)
class Mesh3D:
    """3D request, with optional straight-annulus counts or periodic stencil."""
    radialCells: int | None = None
    angularCells: int | None = None
    axialCells: int | None = None
    periodicStencil: bool = False
    compact: bool = True
    elementType: str = "prism"

    def generate(self, geometry, mesher=None):
        """Return a volume mesh or an explicitly requested local periodic stencil."""
        counts = (self.radialCells, self.angularCells, self.axialCells)
        if isinstance(geometry, AnnularDomain) and mesher is None:
            if self.periodicStencil or self.elementType != "prism" or any(n is None for n in counts):
                raise ValueError("Straight annulus requires three prism subdivision counts")
            if len(set(geometry.innerRadii)) != 1:
                raise ValueError("Use a graded annulus mesher for changing radii")
            return annularPrisms(geometry.a, geometry.b, geometry.length, *counts)[0]
        if any(n is not None for n in counts):
            raise ValueError("Set counts on the selected mesher, not the volume request")
        if isinstance(geometry, AnnularDomain) and isinstance(mesher, GradedAnnulusMesher):
            if self.elementType != "prism":
                raise ValueError("Graded annulus supports prisms")
            return mesher.periodicStencil(geometry, compact=self.compact) if self.periodicStencil else mesher.mesh(geometry, 3)
        if self.periodicStencil:
            raise ValueError("Compact stencil requires a graded concentric annulus")
        if isinstance(geometry, BundleGeometry) and isinstance(mesher, RadialPrismMesher):
            if self.elementType != "prism":
                raise ValueError("Radial sweep supports prisms")
            return mesher.volume(geometry)
        if isinstance(geometry, BundleGeometry) and isinstance(mesher, SeededMesher):
            return mesher.volume(geometry, elementType=self.elementType)
        raise TypeError("Unsupported 3D geometry/mesher combination")
