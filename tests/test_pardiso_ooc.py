"""Run with the optional MKL binding installed; check original residuals."""
import pytest
import numpy as np
from scipy.sparse import diags

def test_pardiso_ooc_full_original_system():
    pytest.importorskip("pypardiso")
    from numericalResearch.solvers.sparseSystems import ReusedLinearSystems,ReuseSettings
    A=diags([-np.ones(19),4*np.ones(20),2*np.ones(19)],[-1,0,1],format='csr')
    b=np.arange(1.,21.)
    solver=ReusedLinearSystems(ReuseSettings(method="pardiso-ooc",equilibrationPasses=4,relativeTolerance=1e-9))
    try:
        for rhs in (b,2*b):
            x=solver.solve(A,rhs,np.array([],dtype=int),np.array([]),1e-9,field="momentum")
            assert np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs)<1e-9
        assert solver.statistics["momentum"]["maximumStrictResidual"]<1e-9
        assert solver.reuses==1
    finally:
        solver.clear()


def test_pardiso_ooc_fresh_factors():
    pytest.importorskip("pypardiso")
    from numericalResearch.solvers.sparseSystems import ReusedLinearSystems,ReuseSettings
    b=np.arange(1.,21.)
    solver=ReusedLinearSystems(ReuseSettings(method="pardiso-ooc",equilibrationPasses=4,relativeTolerance=1e-9,reuse=False))
    try:
        for shift in (0.,1.,.1,.5):
            A=diags([-np.ones(19),(4+shift)*np.ones(20),2*np.ones(19)],[-1,0,1],format='csr')
            x=solver.solve(A,b,np.array([],dtype=int),np.array([]),1e-9,field="momentum")
            assert np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-9
            assert not solver.cache
        assert solver.statistics["momentum"]["maximumStrictResidual"]<1e-9
        assert solver.reuses==0 and solver.factorizations==4
    finally:
        solver.clear()


def test_damped_defect_correction_keeps_best_original_residual():
    from scipy.sparse import eye
    from numericalResearch.solvers.sparseSystems import _refineDirectDefect
    class OvershootingFactor:
        def solve(self,b):
            return 3.*b
    b=np.array([1.,2.,3.])
    x,h=_refineDirectDefect(eye(3,format="csr"),b,np.zeros(3),OvershootingFactor(),1.e-12)
    assert np.linalg.norm(x-b)<1.e-12
    assert all(a>b for a,b in zip(h,h[1:]))
