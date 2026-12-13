"""Geometry and mesh construction tests independent of a benchmark."""
import numpy as np

from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.meshing.structuredTriangles import rectangleTriangles
from numericalResearch.meshing.annularPrisms import annularPrisms


def test_piecewise_radius_profile() -> None:
    g = annularDomain(.003, .008, .020, ((.004, .005), (.010, .004), (.015, .003)))
    assert np.allclose(g.innerRadiusAt([.002, .006, .012, .018]), [.003, .005, .004, .003])
    assert np.isclose(g.wallDistance(.005, .004), 0)
    assert np.isclose(g.wallDistance(.006, .006), .001)
    mesh = GradedAnnulusMesher(coreSpacing=.001, layers=1, totalThickness=.0001, angularPoints=12).mesh(g, 3)
    assert mesh.faceTopology().componentCount == 1
    assert mesh.metrics["minimumQuality"] > 0


def test_straight_annulus_and_rectangle() -> None:
    g = annularDomain(.003, .008, .020)
    assert np.isclose(g.heatedArea, 2 * np.pi * .003 * .020)
    mesh, section, z = annularPrisms(.003, .008, .020, 3, 12, 4)
    assert mesh.cellCount == section.cellCount * 4
    assert len(z) == 5
    rectangle = rectangleTriangles(.01, .02, 3, 4)
    assert rectangle.cellCount == 24
    assert set(rectangle.surfaceNames) == {"left", "right", "bottom", "top"}
