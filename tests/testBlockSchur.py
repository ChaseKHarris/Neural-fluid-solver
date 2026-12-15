"""Verify the original constrained equations and block factorization."""
import numpy as np
import pytest
from scipy.sparse import bmat, diags, eye
from scipy.sparse.linalg import spsolve
from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings, SchurSettings
from numericalResearch.solvers.blockSchur import BlockSchurPreconditioner


@pytest.mark.parametrize("pressureMethod", ["ilu", "amg"])
def test_block_schur_with_constraints_and_reuse(pressureMethod):
    if pressureMethod == "amg":
        pytest.importorskip("pyamg")
    n = 20
    a = diags([-np.ones(n-1), 4*np.ones(n), -.7*np.ones(n-1)], [-1, 0, 1])
    g = diags([np.ones(n), -np.ones(n-1)], [0, 1])
    d = -g.T + .03*eye(n)
    c = .1*eye(n)
    fixed = np.array([0, n-1, n])
    values = np.array([.7, -.2, .1])
    free = np.setdiff1d(np.arange(2*n), fixed)
    rng = np.random.default_rng(25)
    solver = ReusedLinearSystems(
        ReuseSettings(method="schur-gmres", restart=30, maxCycles=10,
                      schur=SchurSettings(pressureMethod=pressureMethod)),
        velocityUnknowns=n)
    for scale in (1., 1.001):
        A = bmat([[scale*a, g], [d, c]], format="csr")
        b = rng.normal(size=2*n)
        x = solver.solve(A, b, fixed, values, 1e-8, field="momentum")
        reference = spsolve(A[free][:, free], b[free]-A[free][:, fixed]@values)
        np.testing.assert_array_equal(x[fixed], values)
        np.testing.assert_allclose(x[free], reference, rtol=1e-6, atol=1e-7)
        assert np.linalg.norm((A@x-b)[free]) < 1e-7
    stat = solver.diagnostics()["systems"]["momentum"]
    assert stat["velocityUnknowns"] == n-2 and stat["pressureUnknowns"] == n-1
    assert stat["warmStarts"] == 1 and stat["reusedSolves"] == 1
    assert stat["maximumResidual"] <= 1e-8


def test_exact_block_factorization_for_diagonal_velocity():
    n = 5
    a = diags(np.arange(1., n+1))
    g = eye(n)
    d = -.7*eye(n)
    c = .2*eye(n)
    A = bmat([[a, g], [d, c]], format="csc")
    pre = BlockSchurPreconditioner(A, n).asPreconditioner()
    b = np.arange(2*n, dtype=float)
    np.testing.assert_allclose(A @ (pre @ b), b, atol=1e-12)


def test_scalar_dispatch_and_missing_split():
    A = eye(6, format="csr")
    b = np.ones(6)
    fixed = np.array([0])
    values = np.array([2.])
    solver = ReusedLinearSystems(ReuseSettings(method="schur-gmres"))
    np.testing.assert_allclose(solver.solve(A, b, fixed, values, 1e-8, field="k"),
                               [2., 1., 1., 1., 1., 1.])
    with pytest.raises(ValueError, match="velocity DOF count"):
        solver.solve(A, b, fixed, values, 1e-8, field="momentum")
