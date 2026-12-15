"""Short recurrence accelerated solver must solve the unchanged equations."""
import numpy as np
import pytest
from scipy.sparse import diags, bmat, eye
from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings, SchurSettings

@pytest.mark.parametrize("method",["ilu-bicgstab","schur-bicgstab"])
def testBiCGSTABReuse(method):
    n=30
    D=diags([np.full(n-1,-.2),np.full(n,2.),np.full(n-1,-.1)],[-1,0,1],format="csr")
    G=.2*eye(n,format="csr")
    A=bmat([[D,G],[-G,.1*eye(n,format="csr")]],format="csr")
    fixed=np.array([0]); values=np.array([.1])
    x=np.sin(np.arange(2*n)); x[fixed]=values
    backend=ReusedLinearSystems(ReuseSettings(method=method,restart=50,maxCycles=6),velocityUnknowns=n)
    for delta in (0.,.001):
        C=A+delta*eye(2*n,format="csr")
        y=backend.solve(C,C@x,fixed,values,1e-9,field="momentum")
        np.testing.assert_allclose(y,x,atol=1e-7,rtol=1e-7)
    assert backend.diagnostics()["systems"]["momentum"]["reusedSolves"]==1
