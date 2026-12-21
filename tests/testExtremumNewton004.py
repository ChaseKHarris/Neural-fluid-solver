"""Check the exact nonlinear scalar residual and optional recovery derivative."""
import numpy as np
from scipy.sparse import csr_matrix, triu
from numericalResearch.solvers.extremumSUPG import (
    _detectorJacobian, solveExtremumLimited,
)


def fixture():
    rng = np.random.default_rng(0)
    n = 10
    H = np.zeros((n, n))
    for i in range(n):
        for off in (-2, -1, 1, 2):
            H[i, (i+off)%n] = (-1-rng.random() if abs(off)==1
                              else rng.uniform(-.4,.6))
    H[np.arange(n), np.arange(n)] = -H.sum(axis=1)
    q = rng.random(n)
    q[0] = 0.
    return csr_matrix(H), q


def test_detector_directional_derivative_and_conservation():
    H, q = fixture()
    edges = triu(abs(H)+abs(H.T), k=1).tocoo()
    i,j,w = edges.row,edges.col,edges.data
    hij,hji = np.asarray(H[i,j]).ravel(),np.asarray(H[j,i]).ravel()
    rng = np.random.default_rng(17)
    x,v = rng.random(len(q)),rng.normal(size=len(q))
    def residual(y):
        jump = w*(y[i]-y[j])
        def scatter(t):
            return np.bincount(i,weights=t,minlength=len(q))-np.bincount(j,weights=t,minlength=len(q))
        den = np.bincount(i,weights=abs(jump),minlength=len(q))+np.bincount(j,weights=abs(jump),minlength=len(q))
        a = (abs(scatter(jump))/den)**2
        d = np.maximum(np.maximum(a[i]*hij,a[j]*hji),0.)
        return H@y+scatter(d*(y[i]-y[j]))-q
    JV = _detectorJacobian(H,x,i,j,w,hij,hji,2)(v)
    eps = 1e-6
    fd = (residual(x+eps*v)-residual(x-eps*v))/(2*eps)
    assert np.linalg.norm(JV-fd)/np.linalg.norm(fd)<1e-8
    assert abs(np.sum(JV-H@v))<1e-12


def test_recovery_strict_residual_and_unchanged_dirichlet():
    H,q = fixture()
    x,A,d = solveExtremumLimited(H,q,np.array([0]),1e-9,maximumIterations=1)
    assert d['extremumNewtonHistory']
    assert d['extremumConverged']
    assert x[0]==0. and x.min()>=-1e-12
    assert np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8
    assert np.max(abs(np.asarray((A-H).sum(axis=0))))<1e-12
    assert np.max(abs(np.asarray((A-H).sum(axis=1))))<1e-12
    assert all(h['trialResidual']<h['residual'] and h['linearResidual']<=h['forcing']<=.2
               for h in d['extremumNewtonHistory'])


def test_bad_direction_cannot_qualify():
    from unittest.mock import patch
    H,q = fixture()
    def failed_direction(J, rhs, **kwargs):
        return np.zeros_like(rhs), 1
    with patch("numericalResearch.solvers.extremumSUPG.gmres", failed_direction):
        x,A,d = solveExtremumLimited(H,q,np.array([0]),1e-9,maximumIterations=1)
    assert not d["extremumConverged"]
    assert d["extremumResidual"] >= 1e-8
    assert d["extremumNewtonDiagnostics"][-1]["reason"] == "direction defect"
    assert x[0] == 0.
