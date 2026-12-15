import numpy as np
from scipy.sparse import diags
from numericalResearch.solvers import ReusedLinearSystems
from numericalResearch.reduction.globalGalerkin import GlobalGalerkin, GlobalPODSettings
from numericalResearch.reduction.planeGalerkin import fitPlaneBasis

def test_reuse_actual_residual():
    solver=ReusedLinearSystems()
    n=12;b=np.arange(n,dtype=float);fixed=np.array([0]);values=np.array([2.])
    for d in (3.,3.01,4.):
        A=diags([np.full(n-1,-.2),np.full(n,d),np.full(n-1,-.2)],[-1,0,1],format="csr")
        x=solver.solve(A,b,fixed,values,1e-9,field="temperature")
        assert x[0]==2. and np.linalg.norm((A@x-b)[1:])<1e-7
    assert solver.factorizations>=1 and solver.reuses>=1

def test_global_pod_lifting_and_energy_equation():
    n=12;rng=np.random.default_rng(2);mask=np.zeros(n,bool);mask[0]=True
    basis=fitPlaneBasis(rng.normal(size=(8,n)),np.ones(n),.5,mask,np.ones(n))
    reducer=GlobalGalerkin({"temperature":basis},GlobalPODSettings())
    A=diags([np.full(n-1,-.2),np.full(n,3.),np.full(n-1,-.2)],[-1,0,1],format="csr")
    b=rng.normal(size=n);fixed=np.array([0]);x=reducer.solve(A,b,fixed,np.array([2.]),1e-9,field="temperature")
    P=reducer.projection("temperature",fixed,n)
    assert x[0]==2. and np.linalg.norm(P.T@(A@x-b))<1e-10
    assert abs((A@x-b)[1:].sum())<1e-10
