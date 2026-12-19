import numpy as np
import pytest
from scipy.sparse import csr_matrix

from numericalResearch.solvers.pardisoSymbolic import balanceCSR
from numericalResearch.solvers.sparseSystems import ReusedLinearSystems, ReuseSettings, equilibrate


def test_csr_balancing_matches_original_scaling():
    A = csr_matrix([[8., 1e-4, 0.], [2., 0., -9.], [0., 1e4, 2.]])
    b = np.array([4., 0.5, -2.])
    C, r, c = balanceCSR(A, 4)
    expected, d, column = equilibrate(A, b, 4)
    np.testing.assert_allclose(C.toarray(), expected.toarray(), rtol=2e-15)
    np.testing.assert_allclose(r*b, d, rtol=2e-15)
    np.testing.assert_allclose(c, column, rtol=2e-15)
    with pytest.raises(ValueError, match="empty row"):
        balanceCSR(csr_matrix([[1., 0.], [0., 0.]]), 4)


def test_numeric_refactor_pattern_guard_and_original_residual():
    pytest.importorskip("pypardiso")
    solver = ReusedLinearSystems(ReuseSettings(method="pardiso-symbolic", reuse=False,
                                               equilibrationPasses=4))
    b = np.array([4., 0.5, -2.])
    try:
        for A in (
            [[8., 1e-4, 0.], [2., 0., -9.], [0., 1e4, 2.]],
            [[16., 0.1, 0.], [5., 0., -3.], [0., 10., 4.]],
            [[16., 0.1, 0.], [5., 1., -3.], [0., 10., 4.]],
        ):
            M = csr_matrix(A)
            x = solver.solve(M, b, [], [], 1e-9, field="momentum")
            np.testing.assert_allclose(M@x, b, atol=1e-10, rtol=0)
        stats = solver.statistics["momentum"]
        assert stats["symbolicAnalyses"] == 2
        assert stats["symbolicReuses"] == 1
        assert stats["setups"] == 3
        assert stats["directFallbacks"] == 0
    finally:
        solver.clear()


def test_falls_back_if_symbolic_backend_rejects_factor(monkeypatch):
    pytest.importorskip("pypardiso")
    solver = ReusedLinearSystems(ReuseSettings(method="pardiso-symbolic", reuse=False,
                                               equilibrationPasses=4))
    def reject(*args):
        raise RuntimeError("simulated symbolic factor error")
    monkeypatch.setattr(solver.symbolic, "factor", reject)
    b = np.array([2., 3.])
    M = csr_matrix([[3., 1.], [2., 5.]])
    x = solver.solve(M, b, [], [], 1e-9, field="momentum")
    np.testing.assert_allclose(M@x, b, atol=1e-12, rtol=0)
    assert solver.statistics["momentum"]["directFallbacks"] == 1


def test_prior_pardiso_factors_only_precondition_new_system():
    pytest.importorskip("pypardiso")
    s=ReusedLinearSystems(ReuseSettings(method="pardiso-symbolic",reuse=False,
       symbolicPreconditioner=True,equilibrationPasses=4,absoluteTolerance=0.))
    x=np.array([2.,-1.,3.]); A=csr_matrix([[4.,1.,0.],[2.,6.,-1.],[0.,0.,2.]])
    B=A+csr_matrix(np.diag([.2,-.02,.03]))
    try:
        for M in (A,B):
            b=M@x
            v=s.solve(M,b,[],[],1e-9,field="momentum")
            np.testing.assert_allclose(M@v,b,rtol=0.,atol=1e-9)
        q=s.statistics["momentum"]
        assert q["setups"]==1 and q["reusedSolves"]==1 and q["directFallbacks"]==0
    finally:
        s.clear()


def test_pardiso_transpose_reuses_scaled_factor_and_restores_mode():
    pytest.importorskip("pypardiso")
    from numericalResearch.solvers.pardisoSymbolic import PardisoSymbolic
    A=csr_matrix([[8.,.001,0.],[2.,0.,-9.],[0.,100.,2.]])
    b=np.array([4.,.5,-2.])
    solver=PardisoSymbolic()
    try:
        solver.factor(A,4)
        xt=solver.solveTranspose(b)
        np.testing.assert_allclose(A.T@xt,b,atol=1e-11)
        x=solver.solve(b)
        np.testing.assert_allclose(A@x,b,atol=1e-11)
        assert solver.factorizations==1
    finally:
        solver.close()
