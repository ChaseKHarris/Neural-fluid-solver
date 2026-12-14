import numpy as np
import pytest
from numericalResearch.geometry import annularDomain
from numericalResearch.meshing import AxisymmetricGrid
from numericalResearch.solvers.axisymmetric import AxisymmetricSolver
from numericalResearch.materials import Water

GEOMETRY = annularDomain(.00762, .0127, .0254, ((.01016, .01016), (.01524, .00762)))


def test_exact_geometry() -> None:
    mesh = AxisymmetricGrid(GEOMETRY, 8, 40)
    assert np.isclose(mesh.V.sum(), GEOMETRY.volume, rtol=1e-13, atol=0)
    assert np.isclose(mesh.A[mesh.hot].sum(), GEOMETRY.heatedArea, rtol=1e-13, atol=0)
    assert np.all(mesh.V > 0) and np.all(mesh.distance > 0)
    with pytest.raises(ValueError):
        AxisymmetricGrid(GEOMETRY, 7, 40)


@pytest.mark.parametrize("mode", ["laminar", "sst"])
def test_transport(mode: str) -> None:
    mesh = AxisymmetricGrid(GEOMETRY, 8, 40)
    solver = AxisymmetricSolver(mesh, mode, .05, 5000., Water(), 293.15, .01)
    for _ in range(10):
        solver.step()
    result = solver.metrics()
    assert result["massResidual"] < 1e-12 and abs(result["energyError"]) < 1e-10
    assert abs(result["outletU"] - .05) < 1e-12
    assert np.all(solver.T >= 0) and np.all(np.isfinite(solver.u))
    assert np.all(solver.k >= 0) and np.all(solver.w > 0)
