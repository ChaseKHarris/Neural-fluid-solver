"""Nonuniform retained-geometry axial reduction regression."""
import numpy as np
from numericalResearch.reduction.axialFieldReduction import AxialFieldReduction

def testDirectAxialReductionMatchesProjectedFineOperators():
    z=np.array([0.,.17,.4,.6,1.]);xy=np.array([[0.,0.],[1.,0.],[0.,1.]])
    p=np.vstack([np.column_stack((xy+np.array([.1*t*t,0.]),np.full(3,t))) for t in z])
    c=np.arange(6)[None,:]+np.arange(4)[:,None]*3
    f=AxialFieldReduction(p,c,1);local=f.localOperators();_,MF,KF=f.benchmark(local,repeats=1)
    for k in (2,3,4):
        b=AxialFieldReduction(p,c,k);_,M,K=b.benchmark(local,repeats=1);P=b.prolongation()
        np.testing.assert_allclose(M.toarray(),(P.T@MF@P).toarray(),atol=1e-13)
        np.testing.assert_allclose(K.toarray(),(P.T@KF@P).toarray(),atol=1e-13)
