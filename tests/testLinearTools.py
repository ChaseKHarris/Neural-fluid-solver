import numpy as np
import pytest
from scipy.sparse import diags, csr_matrix
from scipy.sparse.linalg import aslinearoperator
from numericalResearch.solvers.linear import solveLinear, SparseFactorization, jacobiPreconditioner
from numericalResearch.solvers.multigrid import AlgebraicMultigrid
from numericalResearch.reduction.basis import fitBasis
from numericalResearch.diagnostics.convergence import relativeError, observedOrder
from numericalResearch.diagnostics.performance import arrayStorageBytes, timeCalls, mapIndependent, profileCall

def matrix():
    return diags([-np.ones(11), 3*np.ones(12), -np.ones(11)],[-1,0,1],format="csr")

@pytest.mark.parametrize("method",["cg","gmres","lu"])
def testLinearSolvers(method):
    a=matrix(); exact=np.arange(12,dtype=float); b=a@exact
    result=solveLinear(a,b,method=method)
    assert result.converged and result.relativeResidual < 1e-9
    np.testing.assert_allclose(result.solution,exact,atol=1e-7)

def testMatrixFreeAndJacobi():
    a=matrix(); b=np.ones(12)
    result=solveLinear(aslinearoperator(a),b,preconditioner=jacobiPreconditioner(a))
    assert result.converged

def testNonsymmetricGmres():
    a=csr_matrix([[3.,2.],[0.,4.]])
    np.testing.assert_allclose(solveLinear(a,a@np.array([2.,3.]),method="gmres").solution,[2.,3.])

def testReusedFactorization():
    a=matrix(); factor=SparseFactorization(a)
    assert factor.storedBytes>0 and factor.setupSeconds>=0
    for scale in (1.,2.):
        b=np.arange(12,dtype=float)*scale
        assert factor.solve(b).converged

def testFailureAndZero():
    a=matrix()
    r=solveLinear(a,np.zeros(12))
    assert r.converged and r.relativeResidual==0
    with pytest.raises(RuntimeError):
        solveLinear(a,np.arange(12,dtype=float),maxIterations=1)
    r=solveLinear(a,np.arange(12,dtype=float),maxIterations=1,raiseOnFailure=False)
    assert not r.converged

def testInvalidInputs():
    a=matrix()
    with pytest.raises(ValueError): solveLinear(a,[1.,2.])
    with pytest.raises(TypeError): SparseFactorization(aslinearoperator(a))
    with pytest.raises(ValueError): solveLinear(a,np.ones(12),rtol=-1)
    with pytest.raises(ValueError): jacobiPreconditioner(np.diag([1.,0.]))

def testOptionalAmg():
    pytest.importorskip("pyamg")
    a=diags([-np.ones(127), 2*np.ones(128), -np.ones(127)],[-1,0,1],format="csr")
    amg=AlgebraicMultigrid(a)
    assert amg.levelSizes[0]==128 and amg.operatorComplexity>=1
    assert solveLinear(a,np.ones(128),preconditioner=amg.asPreconditioner()).converged

def testBasis():
    rng=np.random.default_rng(5); data=rng.normal(size=(30,3))@rng.normal(size=(3,10))
    model=fitBasis(data[:20],rank=3)
    assert model.rank==3 and model.retainedEnergyFraction > .999
    np.testing.assert_allclose(model.reconstruct(data[20:]),data[20:],atol=1e-12)
    assert fitBasis(data,energyFraction=.99).rank<=3
    np.testing.assert_allclose(fitBasis(data,rank=3,center=False).reconstruct(data),data,atol=1e-12)
    with pytest.raises(ValueError): fitBasis(data,rank=3,energyFraction=.99)

def testDiagnostics():
    assert relativeError([2.,2.],[1.,1.])==1.
    assert observedOrder(.04,.01,2)==2.
    with pytest.raises(ValueError): relativeError([1.],[0.])
    assert arrayStorageBytes(np.ones(12))==96
    assert arrayStorageBytes(matrix())>0
    result=timeCalls(lambda: sum(range(10)),warmups=0,repeats=2)
    assert len(result.samplesSeconds)==2 and result.medianSeconds>=0
    assert mapIndependent(abs,[-1,-3],workers=1)==[1,3]
    assert mapIndependent(abs,[-1,-3],workers=2)==[1,3]

def testProfile():
    result=profileCall(lambda: sum(range(20)))
    assert result.value==190
    assert result.wallSeconds>=0 and result.pythonPeakBytes>=0
    assert "function calls" in result.statistics
