import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from numericalResearch.solvers.thermalLocalDiffusion import localDiffusion, solveLocalDiffusion


def testLocalDiffusionConservesAndStabilizesAssembledRows():
    A=csr_matrix([[2.,1.],[-1.,2.]])
    q=np.array([0.,1.])
    baseline=spsolve(A,q)
    assert baseline[0]<0
    T,D,report=solveLocalDiffusion(A,q,baseline,np.ones(2,bool),lambda M:spsolve(M,q))
    assert report['targetMet']
    assert T.min()>=0
    np.testing.assert_allclose(D.toarray(),[[1.,-1.],[-1.,1.]])
    np.testing.assert_allclose(np.asarray(D.sum(axis=0)),0.)
    np.testing.assert_allclose(D@np.ones(2),0.)
    np.testing.assert_allclose((A+D)@T,q,atol=1.e-14)
    assert np.linalg.norm(A@T-q)>0
    assert np.isclose((D@T).sum(),0.)


def testLocalDiffusionLeavesAdmissibleStateUnchanged():
    A=csr_matrix([[2.,-1.],[-1.,2.]])
    q=np.ones(2)
    baseline=spsolve(A,q)
    T,D,report=solveLocalDiffusion(A,q,baseline,np.ones(2,bool),lambda M:spsolve(M,q))
    np.testing.assert_array_equal(T,baseline)
    assert D.nnz==0 and not report['history']
