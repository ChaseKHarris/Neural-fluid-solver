"""Boolean domain geometry, seeded meshes and model-level physical typing."""
from pathlib import Path

import numpy as np
import pytest
import matplotlib.pyplot as plt

from numericalResearch import Model, Water, Steel
from numericalResearch.geometry import (
    FluidDomain, StructuralDomain, DomainKind, Cylinder, PolygonSurface,
    HelicalWire, Rectangle, AxisPlane, exportGeometry, importGeometry, geometryFingerprint,
)
from numericalResearch.geometry.domainProfiles import annularProfile
from numericalResearch.meshing import (
    CSGMesher, Mesh2D, Mesh3D, SurfaceSeed, BundleSeeds, SeededMesher,
    GradedAnnulusMesher, RefinementSettings, exportMesh, importMesh,
)
from numericalResearch.diagnostics.progress import SolverProgress


def test_boolean_sets_and_identity(tmp_path: Path) -> None:
    envelope = FluidDomain("duct", PolygonSurface(.01, 6), .02)
    pin = StructuralDomain("pin", Cylinder(.002), .02)
    wire = StructuralDomain("wire", HelicalWire(.0023, .0008, .04), .02)
    result = envelope - pin - wire
    alternative = envelope - (pin + wire)
    for z in (0., .005, .01, .02):
        assert result.section(z).symmetric_difference(alternative.section(z)).area < 1e-14
        assert result.section(z).area < envelope.section(z).area
        assert not result.contains(np.array([[0., 0.]]), z)[0]
    assert result.kind == DomainKind.FLUID
    assert (pin + wire).kind == DomainKind.STRUCTURAL
    assert result.component("wire") is wire
    assert envelope.section(0.).area == pytest.approx(6 * .01**2 * np.tan(np.pi/6))
    with pytest.raises(ValueError):
        envelope + pin
    with pytest.raises(TypeError):
        Model(pin, Water())
    with pytest.raises(TypeError):
        Model(result, Steel())
    Model(pin, Steel())
    path = exportGeometry(result, tmp_path / "domain.json")
    restored = importGeometry(path)
    assert restored == result
    assert geometryFingerprint(restored) == geometryFingerprint(result)
    plt.close(result.plot(z=.005))


def test_csg_seeded_section_and_extrusion(tmp_path: Path) -> None:
    envelope = FluidDomain("duct", PolygonSurface(.01, 6), .004)
    pin = StructuralDomain("pin", Cylinder(.002), .004)
    geometry = envelope - pin
    model = Model(geometry, Water(), progress=SolverProgress(console=False))
    base = CSGMesher(.0015, chordTolerance=.00005, refinement=RefinementSettings(iterations=0))
    coarse = model.generateMesh(Mesh2D(), base)
    strategy = CSGMesher(.0015, chordTolerance=.00005,
                         refinement=RefinementSettings(iterations=0),
                         surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=96),
                                       SurfaceSeed(envelope, pointsPerFace=30)))
    mesh = model.generateMesh(Mesh2D(), strategy)
    assert len(mesh.surface(pin).nodeIds) > len(coarse.surface(pin).nodeIds)
    assert len(mesh.surface(envelope).nodeIds) >= 180
    assert mesh.metrics["meshArea"] == pytest.approx(geometry.section(0., .00005).area, rel=1e-8)
    assert mesh.geometryFingerprint == geometryFingerprint(geometry)
    path = exportMesh(mesh, geometry, tmp_path / "mesh")
    restored = importMesh(path, geometry)
    assert np.array_equal(restored.surface(pin).facets, mesh.surface(pin).facets)
    plt.close(mesh.plot())
    strategy3d = CSGMesher(.0015, chordTolerance=.00005,
                           surfaceSeeds=(SurfaceSeed(pin, axialSpacing=.001),),
                           refinement=RefinementSettings(iterations=0))
    mesh3d = model.generateMesh(Mesh3D(), strategy3d)
    assert set(mesh3d.surfaceNames) == {"duct", "pin", "inlet", "outlet"}
    assert mesh3d.metrics["volume"] == pytest.approx(geometry.section(0., .00005).area * .004, rel=1e-8)
    assert np.max(np.diff(mesh3d.metrics["axialPlaneCoordinates"])) <= .001 + 1e-14
    assert mesh3d.faceTopology().componentCount == 1


def test_wrapped_pin_named_mesh() -> None:
    envelope = FluidDomain("duct", PolygonSurface(.01, 6), .001)
    pin = StructuralDomain("pin", Cylinder(.002), .001)
    wire = StructuralDomain("wire", HelicalWire(.0023, .0008, .04), .001)
    fluid = envelope - (pin + wire)
    model = Model(fluid, Water(), progress=SolverProgress(console=False))
    strategy = SeededMesher(
        seeds=BundleSeeds(fluidSize=.001, axialPlanes=5,
                          surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=48),
                                        SurfaceSeed(wire, circumferentialPoints=24),
                                        SurfaceSeed(envelope, pointsPerFace=20))),
        refinement=RefinementSettings(iterations=0),
    )
    mesh = model.generateMesh(Mesh2D(), strategy)
    assert set(mesh.surfaceNames) == {"duct", "pin", "wire"}
    assert len(mesh.surface(wire).nodeIds) > 0
    assert len(mesh.surface(envelope).nodeIds) >= 120
    assert mesh.geometryFingerprint == geometryFingerprint(fluid)
    mesh3d = model.generateMesh(Mesh3D(), strategy)
    assert mesh3d.faceTopology().componentCount == 1
    assert len(mesh3d.surface(wire).nodeIds) > 0
    assert mesh3d.geometryFingerprint == geometryFingerprint(fluid)


def test_shoulder_profile_and_seed_resolution() -> None:
    envelope = FluidDomain("outer", Cylinder(.008), .01)
    pin = StructuralDomain("pin", Cylinder(.003), .01, surfaceName="heated")
    collar = StructuralDomain("collar", Cylinder(.004), .002, z0=.004, surfaceName="heated")
    fluid = envelope - (pin + collar)
    profile = annularProfile(fluid)
    assert profile.innerRadii == (.003, .004, .003)
    assert np.allclose(profile.axialStations, [0., .004, .006, .01])
    assert profile.heatedArea == pytest.approx(2*np.pi*(.003*.008+.004*.002+.004**2-.003**2))
    model = Model(fluid, Water(), progress=SolverProgress(console=False))
    mesh = model.generateMesh(Mesh3D(periodicStencil=True), GradedAnnulusMesher(
        coreSpacing=.002, layers=1, totalThickness=.0001, angularPoints=12,
        surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=24, axialSpacing=.0005),),
    ))
    assert mesh.angularPoints == 24
    assert np.max(np.diff(mesh.axialStations)) <= .0005 + 1e-14
    assert mesh.domain == fluid
    assert mesh.geometryFingerprint == geometryFingerprint(fluid)
    with pytest.raises(ValueError):
        model.generateMesh(Mesh3D(), CSGMesher(.001))


def test_structural_mesh_and_boundary_transaction() -> None:
    from numericalResearch.solvers import Boundary
    core = StructuralDomain("core", Cylinder(.002), .004)
    wire = StructuralDomain("wire", HelicalWire(.0023, .0008, .04), .004)
    structure = core + wire
    solid = Model(structure, Steel(), progress=SolverProgress(console=False))
    mesh = solid.generateMesh(Mesh2D(), CSGMesher(
        .0005, chordTolerance=.00001,
        surfaceSeeds=(SurfaceSeed(core, circumferentialPoints=48),
                      SurfaceSeed(wire, circumferentialPoints=24)),
        refinement=RefinementSettings(iterations=0),
    ))
    assert mesh.metrics["meshArea"] == pytest.approx(structure.section(0., .00001).area, rel=1e-8)
    assert len(mesh.surface(wire).nodeIds) > 0
    with pytest.raises(KeyError):
        solid.setBoundaries({"core": Boundary.noSlip(2), "missing": Boundary.noSlip(2)})
    assert not solid.boundaries


@pytest.mark.parametrize("overlap", [0., .0001])
def test_csg_tangent_fill(overlap, tmp_path):
    from numericalResearch.geometry.domainProfiles import bundleProfile
    R, r, length = .002, .0004, .001
    duct = FluidDomain("duct", PolygonSurface(.01, 6), length)
    pin = StructuralDomain("pin", Cylinder(R), length)
    areas = []
    for fill in (.25, .5, 1.):
        shape = HelicalWire(R+r-overlap, 2*r, .04, pinRadius=R, junctionFill=fill)
        wire = StructuralDomain("wire", shape, length)
        fluid = duct - (pin + wire)
        profile = bundleProfile(fluid)
        for z in (0., length/2, length):
            actual = fluid.section(z, 1e-6)
            expected = profile.section(z, 1e-6)
            assert actual.is_valid and len(actual.interiors) == 1
            assert actual.symmetric_difference(expected).area < 1e-12
            bridge = shape.bridge(z)
            midpoints = np.array([(bridge[0]+bridge[1])/2, (bridge[2]+bridge[3])/2])
            assert np.all(fluid.boundaryOwners(midpoints, z, 1e-6) == "wire")
        areas.append(fluid.section(0., 1e-6).area)
    assert np.all(np.diff(areas) < 0)
    assert importGeometry(exportGeometry(fluid, tmp_path/"filled.json")) == fluid
    model = Model(fluid, Water(), progress=SolverProgress(console=False))
    mesh = model.generateMesh(Mesh2D(), CSGMesher(
        .001, chordTolerance=1e-5, refinement=RefinementSettings(iterations=0),
        surfaceSeeds=(SurfaceSeed(wire, circumferentialPoints=24),),
    ))
    assert len(mesh.surface(wire).nodeIds) > 0
    assert mesh.metrics["meshArea"] == pytest.approx(fluid.section(0., 1e-5).area)
    sweep = SeededMesher(
        seeds=BundleSeeds(fluidSize=.001, axialPlanes=4, wireBias=1.,
                          surfaceSeeds=(SurfaceSeed(wire, circumferentialPoints=24),)),
        chordTolerance=1e-5, refinement=RefinementSettings(iterations=0),
    )
    volume = model.generateMesh(Mesh3D(), sweep)
    assert volume.metrics["minimumJacobian"] > 0
    assert len(volume.surface(wire).nodeIds) > 0
