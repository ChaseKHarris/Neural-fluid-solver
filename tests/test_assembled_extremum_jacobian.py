import numpy as np
from scipy.sparse import csr_matrix,diags,triu
from numericalResearch.solvers.extremumSUPG import _detectorJacobian

def test_assembled_extremum_jacobian_matches_matrix_free():
    H=csr_matrix([[1., .2, -.7, -.5],[-.2, .8, .1,-.7],[-.3,-.2,.4,.1],[-.5,-.3,.2,.6]])
    G=(abs(H)+abs(H.T)).tocsr(); G-=diags(G.diagonal());G.eliminate_zeros()
    edges=triu(G,k=1).tocoo();i,j,w=edges.row,edges.col,edges.data
    hij=np.asarray(H[i,j]).ravel();hji=np.asarray(H[j,i]).ravel()
    for x in (np.array([0.,.2,.3,.9]),np.array([0.,0.,.8,.8]),np.zeros(4)):
        for eps in (0.,1e-4,1e-8):
            args=(H,x,i,j,w,hij,hji,2,eps)
            mf=_detectorJacobian(*args);assembled=_detectorJacobian(*args,assembled=True)
            for v in np.eye(4):
                np.testing.assert_allclose(assembled@v,mf(v),rtol=1e-12,atol=1e-12)


def test_globalization_compares_tiny_accepted_newton_step(monkeypatch):
    import numericalResearch.solvers.extremumSUPG as m
    import numericalResearch.solvers.outOfCore as ooc
    x=np.ones(2)
    q=np.ones(2)
    J=csr_matrix([[1.,1.],[1.e-3,-1.e-3]])
    def residual(v):
        diff=v[0]-v[1]
        return np.array([v.sum()-3.,.1+1.e-3*diff+diff**2])
    def corrected(v):
        A=diags((q+residual(v))/v).tocsr()
        return A,np.zeros(2),np.zeros(0)
    monkeypatch.setattr(m,"_detectorJacobian",
        lambda *args,assembled=False,**kwargs: J if assembled else lambda v:J@v)
    class Direct:
        def __init__(self,A,*args):self.A=A.toarray()
        def solve(self,r):return np.linalg.solve(self.A,r)
        def close(self):pass
    monkeypatch.setattr(ooc,"EquilibratedPardiso",Direct)
    args=(J,q,np.array([],dtype=int),x,(),corrected,1.e-8,1.e-9,2)
    baseline=m._newtonDetectorCorrection(*args,maximumIterations=1,directNewton=True)
    improved=m._newtonDetectorCorrection(*args,maximumIterations=1,directNewton=True,globalize=True)
    assert baseline[5][0]["step"]<.0625
    assert improved[5][0]["direction"] in ("damped least squares","scaled Cauchy")
    assert improved[4]<.2*baseline[4]
    np.testing.assert_allclose(improved[4],np.linalg.norm(residual(improved[0]))/np.linalg.norm(q))
