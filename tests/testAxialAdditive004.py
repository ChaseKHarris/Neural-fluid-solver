"""The optional additive axial preconditioner leaves the global equation intact."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import gmres
from numericalResearch.solvers.axialSchwarz import AxialSchwarz

def test_additive_fixed_linear_and_global_residual():
    n=36
    A=diags([-np.ones(n-1),3*np.ones(n),-.8*np.ones(n-1)],[-1,0,1],format="csr")
    p=AxialSchwarz(A,np.repeat(np.arange(12),3),blockPlanes=2,overlap=1,
                   localDrop=1.e-5,localFill=8,additive=True)
    rng=np.random.default_rng(2);a,b=rng.random(n),rng.random(n)
    assert np.allclose(p.apply(a+b),p.apply(a)+p.apply(b),rtol=1.e-12,atol=1.e-12)
    x,info=gmres(A,b,M=p.asPreconditioner(),rtol=1.e-11,atol=0.)
    assert info==0 and np.linalg.norm(A@x-b)/np.linalg.norm(b)<1.e-11
    assert all(block[2] is None for block in p.blocks)
