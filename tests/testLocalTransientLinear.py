import numpy as np
from scipy.sparse import diags
from numericalResearch.reduction.globalGalerkin import ReusedLinearSystems,ReuseSettings
def test_iterative_reuse_true_residual():
    n=40;b=np.arange(n,dtype=float);fixed=np.array([0]);values=np.array([2.])
    s=ReusedLinearSystems(ReuseSettings(method="ilu-gmres",maxCycles=4,restart=20))
    for d in (3.,3.01):
        A=diags([np.full(n-1,-.2),np.full(n,d),np.full(n-1,-.2)],[-1,0,1],format="csr")
        x=s.solve(A,b,fixed,values,1e-9,field="temperature")
        assert x[0]==2. and np.linalg.norm((A@x-b)[1:])<1e-7
