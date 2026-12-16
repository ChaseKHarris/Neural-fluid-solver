"""Conservation of the candidate Galerkin + streamline matrix on a P1 line."""
from types import SimpleNamespace
import numpy as np
from scipy.sparse import csr_matrix
from numericalResearch.solvers.conservativeSUPG import assembleConservativeSUPG


def test_weak_transport_keeps_physical_boundary_flux_identity():
    # Unit segment, two-point Gauss rule. Deliberately non-solenoidal discrete
    # velocity; strong-form volume advection does not conserve its flux.
    t = (1 + np.array([-1, 1])/np.sqrt(3))/2
    N = np.stack([1-t, t], axis=1)[None]
    G = np.broadcast_to(np.array([-1.,1.])[None,None,:,None], (1,2,2,1))
    W = np.full((1,2),.5)
    class Element:
        n=2
        shape=N
        def at(self, x): return np.einsum('eqa,ad->eqd',N,x)
        def grad(self, x): return np.einsum('eqad,ak->eqkd',G,x)
        def bilinear(self,a,b): return csr_matrix(np.einsum('eq,eqa,eqb->ab',W,a,b))
        def diffusion(self,d): return csr_matrix(np.einsum('eq,eq,eqad,eqbd->ab',W,d,G,G))
        def tau(self,*args): return np.full((1,2),.12)
    Element.G=G
    rules=[(np.array([0]),np.ones(1),None,np.array([-1.])),
           (np.array([1]),np.ones(1),None,np.array([1.]))]
    s=SimpleNamespace(fe=Element(),bc=SimpleNamespace(patches=[(SimpleNamespace(wall=False),None,rules)]),
                      settings=SimpleNamespace(stabilization=.5))
    A, flux, defect=assembleConservativeSUPG(s,np.array([[1.],[2.]]),np.full((1,2),.01))
    np.testing.assert_allclose(flux,[-1,2])
    assert defect < 1e-12
    np.testing.assert_allclose(np.ones(2) @ A.toarray(),flux,atol=1e-12)
    C=s.fe.bilinear(N,np.einsum('eqad,eqd->eqa',G,s.fe.at(np.array([[1.],[2.]]))))
    assert not np.allclose(np.ones(2) @ C.toarray(),flux)
