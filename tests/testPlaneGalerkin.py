"""Verify projected equations, boundary lifting and conservation enrichment."""
import numpy as np
from scipy.sparse import diags
from numericalResearch.reduction.planeGalerkin import PlaneGalerkin,fitPlaneBasis

def test_pod_linear_projection():
    rng=np.random.default_rng(17);n=8
    basis=fitPlaneBasis(rng.normal(size=(20,n)),np.ones(n),.5,constant=np.ones(n))
    reducer=PlaneGalerkin(3,n,{"temperature":basis})
    A=diags([np.full(23,-.2),np.full(24,2.),np.full(23,-.2)],[-1,0,1],format="csr")
    b=rng.normal(size=24);fixed=np.arange(n);values=np.full(n,2.)
    x=reducer.solve(A,b,fixed,values,1e-9,field="temperature")
    P=reducer.projection("temperature",fixed);r=A@x-b
    assert np.array_equal(x[fixed],values)
    assert np.linalg.norm(P.T@r)<1e-10
    assert abs(r[n:].sum())<1e-10
    assert reducer.diagnostics()["linearSystems"]["temperature"]["reducedUnknowns"]<16

def test_pod_homogeneous_wall_modes():
    n=9;wall=np.zeros(n,bool);wall[[0,3]]=True
    basis=fitPlaneBasis(np.random.default_rng(4).normal(size=(20,n)),np.ones(n),.25,wall,np.ones(n))
    assert np.all(basis.modes[wall]==0)
    assert np.allclose(basis.modes.T@basis.modes,np.eye(basis.modes.shape[1]))
