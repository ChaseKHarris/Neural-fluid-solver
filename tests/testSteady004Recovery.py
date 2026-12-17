"""Focused numerical regressions for candidate solver improvements."""
import numpy as np
from scipy.sparse import csc_matrix
from numericalResearch.solvers.blockSchur import velocityBlockInverse,SchurSettings
from numericalResearch.solvers.sparseSystems import equilibrate,ReuseSettings,ReusedLinearSystems
from numericalResearch.solvers.limitedSUPG import edgeDiffusion


def test_same_node_velocity_inverse():
    # Two nodes, 3 components, component-major storage.
    a=np.zeros((6,6)); blocks=[np.array([[4.,.7,-.5],[.7,2.,.2],[-.5,.2,3.]]),np.array([[2.,.2,.1],[.2,3.,.3],[.1,.3,4.]])]
    for k,b in enumerate(blocks):
        ids=np.arange(3)*2+k
        a[np.ix_(ids,ids)]=b
    inv=velocityBlockInverse(csc_matrix(a),3)
    np.testing.assert_allclose(inv.toarray()@a,np.eye(6),atol=1e-13)


def test_equilibration_and_krylov_original_residual():
    a=csc_matrix(np.array([[2e-4,2e-2,0.],[1e-3,3.,1.],[-1e-2,1.,25.]]) @ np.diag([1e-2,1,1e2]))
    known=np.array([2.,.2,-.03]); b=a@known
    C,d,S=equilibrate(a,b,4)
    np.testing.assert_allclose(C@(known/S),d,rtol=1e-13,atol=1e-13)
    for method in ('ilu-gmres','ilu-bicgstab'):
        settings=ReuseSettings(method=method,equilibrationPasses=4,relativeTolerance=1e-9,absoluteTolerance=0.)
        solver=ReusedLinearSystems(settings)
        for rhs in (b,2*b):
            x=solver.solve(a,rhs,np.array([],int),np.array([]),1e-9,field='test')
            assert np.linalg.norm(a@x-rhs)/np.linalg.norm(rhs)<=1e-9


def test_edge_diffusion_conservative_and_recoverable():
    H=csc_matrix([[3.,.4,-.8],[-.5,2.,.1],[.2,-.6,1.]])
    edge,L=edgeDiffusion(H)
    lo=(H+L).toarray()
    assert np.max(lo-np.diag(np.diag(lo)))<1e-15
    np.testing.assert_allclose(np.asarray(L.sum(axis=0)).ravel(),0.,atol=1e-15)
    v=np.array([1.,3.,2.])
    np.testing.assert_allclose(lo@v-L@v,H@v,atol=1e-14)


def test_block_schur_three_components_with_balancing():
    a=np.array([[3.,.2,.1,.4],[.2,4.,.3,.1],[.1,.3,2.,.3],[-.4,-.1,-.3,.5]])
    a=csc_matrix(a@np.diag([1e-2,1.,1e2,1.]))
    expected=np.array([1.,.2,-.01,.3]); b=a@expected
    opts=ReuseSettings(method="schur-gmres",equilibrationPasses=3,relativeTolerance=1e-9,absoluteTolerance=0.,schur=SchurSettings(schurVelocityBlockSize=3))
    solver=ReusedLinearSystems(opts,velocityUnknowns=3)
    x=solver.solve(a,b,np.array([],int),np.array([]),1e-9,field='momentum')
    assert np.linalg.norm(a@x-b)/np.linalg.norm(b)<=1e-9


def test_pardiso_equilibrated_constrained_saddle_point():
    import pytest

    pytest.importorskip("pypardiso")
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.sparseSystems import ReuseSettings, ReusedLinearSystems

    matrix = csr_matrix([
        [1.0e-3, 0., 1.0e-3, 0.],
        [1., 2.0e3, -1., 2.],
        [0., 3., 4., 1.],
        [0., 2., 1., 0.],
    ])
    fixed = np.array([0])
    solver = ReusedLinearSystems(ReuseSettings(
        method="pardiso", equilibrationPasses=4, relativeTolerance=1e-9,
        absoluteTolerance=0., reuse=False,
    ))
    expected = np.array([1., -2., 3., 4.])
    result = solver.solve(matrix, matrix @ expected, fixed, expected[fixed], 1e-9,
                          field="momentum")
    np.testing.assert_allclose(result, expected, atol=1e-10, rtol=1e-10)
    assert solver.statistics["momentum"]["maximumStrictResidual"] <= 1e-9
