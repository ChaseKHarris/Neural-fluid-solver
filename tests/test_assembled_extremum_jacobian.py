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
