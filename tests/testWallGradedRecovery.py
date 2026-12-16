import numpy as np
from scipy.sparse import csr_matrix,csc_matrix
from numericalResearch.solvers.projectedSUPG import projectSkewTransport
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems
from numericalResearch.meshing.linearWallSection import linearWallSection


def test_projected_fe_transport_mass_and_energy_identity():
    C=csr_matrix([[-2.,2.,0.],[-.4,-1.,1.4],[0.,-.6,.6]])
    D=csr_matrix([[1.,-1.,0.],[-1.,2.,-1.],[0.,-1.,1.]])
    B=csr_matrix(np.diag([-1.,0.,1.]))
    H,flux,d=projectSkewTransport(C,D,B)
    np.testing.assert_allclose(H@np.ones(3),0.,atol=1e-12)
    np.testing.assert_allclose(np.ones(3)@H.toarray(),flux,atol=1e-12)
    # Projection is antisymmetric; physical boundary controls convective energy.
    np.testing.assert_allclose((H+H.T).toarray(),B.toarray(),atol=1e-12)
    assert d['projectionRelativeCorrection']>0


def test_balanced_lu_reuse_true_residual():
    A=csc_matrix([[1e-8,2e-5,0.],[1e-4,3.,.1],[0.,5.,1e3]])
    b=A@np.array([1.,.2,.3])
    s=ReusedLinearSystems(ReuseSettings(method='lu',equilibrationPasses=4,absoluteTolerance=0.,relativeTolerance=1e-9))
    for rhs in (b,2*b):
        v=s.solve(A,rhs,np.array([],int),np.array([]),1e-9,field='test')
        assert np.linalg.norm(A@v-rhs)/np.linalg.norm(rhs)<=1e-9


def test_linear_wall_section_preserves_boundary_tags_and_corners():
    s=dict(points=np.array([[0.,0.],[2.,0.],[2.,1.],[0.,1.],[1.,0.],[2.,.5],[1.,1.],[0.,.5]]),
           quads=np.array([[0,1,2,3,4,5,6,7]]),tri=np.empty((0,6),int),
           edges=np.array([[0,1,4],[1,2,5],[2,3,6],[3,0,7]]),tags=np.array(['pin','wire','duct','pin']),pitch=.05)
    t=linearWallSection(s)
    np.testing.assert_allclose(t['points'],s['points'][:4])
    np.testing.assert_array_equal(t['tags'],s['tags'])
    assert t['tri'].shape==(2,3)
