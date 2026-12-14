"""Model lifecycle, shape/material primitives, mesh options and progress."""
import numpy as np
import pytest
import matplotlib.pyplot as plt

from numericalResearch import Model, Water, Liquid, Steel, Solid, LiquidSodium, DevelopedInlet, ProjectionSettings
from numericalResearch.geometry import Rectangle, Cylinder, PolygonSurface, HelicalWire, FluidDomain, StructuralDomain, AxisPlane, BundleGeometry, Pin, Duct
from numericalResearch.meshing import StructuredPlanarMeshSettings, PlanarMeshSettings, RadialMesh, BundleSeeds, SurfaceSeed, RefinementSettings, GradedMeshSettings
from numericalResearch.solvers import Boundary, Laminar, FlowSettings
from numericalResearch.solvers.fullyDevelopedPipe import PipeSettings
from numericalResearch.diagnostics.progress import SolverProgress


def test_materials_and_shapes() -> None:
    assert isinstance(Water(), Liquid) and isinstance(LiquidSodium(), Liquid)
    assert isinstance(Steel(), Solid)
    assert Water().nu == pytest.approx(1e-6)
    assert Steel().youngModulus > 0
    assert PolygonSurface(1., 6).section().area == pytest.approx(6 * np.tan(np.pi / 6))
    assert np.allclose(HelicalWire(1., .1, 2.).center(.5), [0., 1.])
    with pytest.raises(ValueError):
        Cylinder(-1.)


def test_model_flow_and_invalidation(tmp_path) -> None:
    progress = SolverProgress(console=False)
    model = Model(FluidDomain('cavity', Rectangle(.01, .02)), Water(), progress=progress)
    mesh = model.generateMesh(StructuredPlanarMeshSettings(cellsX=4, cellsY=4))
    with pytest.raises(KeyError):
        model.setBoundary("missing", Boundary.noSlip(2))
    model.setBoundaries({name: Boundary.noSlip(2, temperature=300.) for name in mesh.surfaceNames})
    model.configureFlow(Laminar(), FlowSettings(), initial=dict(temperature=300.))
    result = model.step(.1)
    assert result.state.time == pytest.approx(.1)
    assert np.allclose(model.results.field("temperature"), 300.)
    assert any(event.stage == "Picard" and event.iteration is not None for event in progress.events)
    assert any(event.metric == "relative algebraic residual" for event in progress.events)
    model.results.saveProgress(tmp_path)
    assert (tmp_path / "progress.csv").is_file()
    assert (tmp_path / "progress.svg").is_file()
    plt.close(mesh.plot())
    plt.close(model.geometry.plot())
    model.setMaterial(Water(viscosity=.002))
    assert model.solver is None and model.results.latest is None
    model.generateMesh(StructuredPlanarMeshSettings(cellsX=5, cellsY=5))
    assert not model.boundaries
    model.setGeometry(FluidDomain('cavity', Rectangle(.02, .02)))
    assert model.mesh is None


def test_pipe_model() -> None:
    model = Model(FluidDomain('wall', Cylinder(.0005), .2), Water(), progress=SolverProgress(console=False))
    model.generateMesh(RadialMesh(64))
    model.setBoundaries({
        "inlet": DevelopedInlet(.1),
        "outlet": Boundary.outlet(),
        "wall": Boundary.noSlip(3, heatFlux=500.),
    })
    model.configurePipe(PipeSettings())
    assert model.steady()["pressureDrop"] == pytest.approx(640., abs=.2)
    assert any(event.stage == "momentum" for event in model.progress.events)


def test_named_surface_seeds() -> None:
    g = BundleGeometry((Pin("pin", (0., 0.), .004),), Duct(.01, "hexagon"), .02)
    seeds = BundleSeeds(fluidSize=.0015, surfaceSeeds=(
        SurfaceSeed("pin", circumferentialPoints=48),
        SurfaceSeed("duct", pointsPerFace=20, axialSpacing=.001),
    ))
    assert seeds.fluidSpacing(g) == .0015
    assert seeds.forSpan(g, g.length).axialPlanes == 21
    assert seeds.ductSpacing(g.duct, .1) == pytest.approx(2 * .01 * np.tan(np.pi / 6) / 20)
    domain = FluidDomain('duct', PolygonSurface(.01, 6), .02) - StructuralDomain('pin', Cylinder(.002), .02)
    model = Model(domain, Water(), progress=SolverProgress(console=False))
    settings = PlanarMeshSettings(size=.0015, algorithm="fitted", surfaceSeeds=(
        SurfaceSeed("pin", circumferentialPoints=48),
        SurfaceSeed("duct", pointsPerFace=20),
    ), refinement=RefinementSettings(iterations=0))
    mesh = model.generateMesh(settings)
    assert mesh.metrics["surfaceSeedCounts"]["duct"] >= 120
    assert mesh.metrics["surfaceSeedCounts"]["pin"] >= 48
    plt.close(g.plot(z=0.))


def test_periodic_model_plot() -> None:
    g = FluidDomain('outer', Cylinder(.008), .01) - (
        StructuralDomain('pin', Cylinder(.003), .01, surfaceName='heated') +
        StructuralDomain('collar', Cylinder(.004), .002, z0=.004, surfaceName='heated'))
    model = Model(g, Water(), progress=SolverProgress(console=False))
    mesh = model.generateMesh(GradedMeshSettings(periodicStencil=True,
        coreSpacing=.002, layers=1, totalThickness=.0001, angularPoints=12,
    ))
    plt.close(mesh.plot())
    model.setBoundaries({
        "inlet": DevelopedInlet(.02),
        "outlet": Boundary.outlet(),
        "heated": Boundary.noSlip(3, heatFlux=100.),
        "outer": Boundary.noSlip(3),
    })
    model.configureProjection(Laminar(), ProjectionSettings(dt=.01))
    result = model.step()
    assert result["t"] == pytest.approx(.01)
    assert np.isfinite(model.results.field("temperature")).all()
    assert any(event.stage == "pressure" for event in model.progress.events)
