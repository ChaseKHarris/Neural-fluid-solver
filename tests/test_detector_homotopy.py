"""Test artificial-viscosity continuation derivative and exact final equation."""
import numpy as np
from scipy.sparse import triu
from numericalResearch.solvers.extremumSUPG import _detectorJacobian, solveExtremumLimited
from testExtremumNewton004 import fixture

def test_blended_derivative():
    H,q=fixture()
    e=triu(abs(H)+abs(H.T),k=1).tocoo()
    i,j,w=e.row,e.col,e.data
    hij,hji=np.asarray(H[i,j]).ravel(),np.asarray(H[j,i]).ravel()
    rng=np.random.default_rng(12)
    x=rng.random(len(q));v=rng.normal(size=len(q))
    def scatter(z):
        return np.bincount(i,weights=z,minlength=len(q))-np.bincount(j,weights=z,minlength=len(q))
    for blend in (0.,.35,1.):
        for sm in (0.,1.e-4):
            def residual(y):
                jump=w*(y[i]-y[j])
                mag=np.hypot(jump,w*sm)
                den=np.bincount(i,weights=mag,minlength=len(q))+np.bincount(j,weights=mag,minlength=len(q))
                a=1-blend+blend*(abs(scatter(jump))/den)**2
                left,right=a[i]*np.maximum(hij,0.),a[j]*np.maximum(hji,0.)
                d=.5*(left+right+np.hypot(left-right,sm*(np.maximum(hij,0.)+np.maximum(hji,0.))))
                return H@y+scatter(d*(y[i]-y[j]))-q
            jv=_detectorJacobian(H,x,i,j,w,hij,hji,2,sm,blend=blend)(v)
            J=_detectorJacobian(H,x,i,j,w,hij,hji,2,sm,assembled=True,blend=blend)
            fd=(residual(x+1e-7*v)-residual(x-1e-7*v))/2e-7
            assert np.linalg.norm(jv-fd)/np.linalg.norm(fd)<1e-7
            assert np.allclose(J@v,jv,rtol=1e-12,atol=1e-12)

def test_homotopy_returns_exact():
    H,q=fixture()
    x,A,d=solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=np.zeros(len(q)),detectorHomotopy=True)
    assert d['extremumBlendHistory']
    assert d['extremumConverged']
    assert d['extremumResidual']<1e-8
    assert x[0]==0.
    assert np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8


def test_larger_smoothing_continuation_and_checkpoint():
    H,q=fixture()
    stages=[]
    def checkpoint(rise,blend,smoothing,residual):
        assert residual<1e-8 and np.isfinite(rise).all() and rise[0]==0.
        stages.append((rise.copy(),blend,smoothing))
    x,A,d=solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=np.zeros(len(q)),
        detectorHomotopy=True,detectorSmoothingStart=1.e-3,detectorCheckpoint=checkpoint)
    assert stages and any(s[2]==1.e-3 for s in stages)
    assert d['extremumConverged'] and d['extremumResidual']<1e-8
    assert np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8

def test_scalar_cauchy_reduces_linearized_residual():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.extremumSUPG import _scalarCauchyDirection
    J=csr_matrix([[2.,1.,0.],[.3,-4.,.1],[0.,.2,0.]])
    r=np.array([1.,-.4,.2])
    p=_scalarCauchyDirection(J,r)
    assert np.linalg.norm(J@p+r)<np.linalg.norm(r)
    assert np.dot(r,J@p)<0
    assert np.array_equal(_scalarCauchyDirection(J,np.zeros(3)),np.zeros(3))


def test_exact_detector_replay_checkpoints_original_merit():
    H,q=fixture()
    stages=[]
    def checkpoint(rise,blend,smoothing,residual):
        assert blend==1. and smoothing==0. and rise[0]==0.
        stages.append(residual)
    x,A,d=solveExtremumLimited(H,q,np.array([0]),1e-9,
        initialRise=np.zeros(len(q)),detectorCheckpoint=checkpoint,globalize=True)
    assert d['extremumReplayPicardHistory']
    assert stages and stages[-1]<1e-8
    assert all(a>=b for a,b in zip(stages,stages[1:]))
    assert d['extremumConverged']
    assert np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8


def test_resume_detector_recomputes_stage_and_preserves_exact_gate():
    H,q=fixture()
    stages=[]
    def checkpoint(rise,blend,smoothing,residual):
        stages.append(dict(rise=rise.copy(),blend=blend,smoothing=smoothing,stageResidual=residual))
    initial=np.zeros(len(q))
    solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=initial,
        detectorHomotopy=True,detectorSmoothingStart=1.e-3,detectorCheckpoint=checkpoint)
    saved=stages[0]
    x,A,d=solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=initial,
        detectorHomotopy=True,detectorResume=saved)
    assert d['extremumResumeDiagnostic']['recomputedResidual']<1e-8
    assert d['extremumBlendHistory'][0]['blend']>saved['blend']
    assert d['extremumConverged']
    assert np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8
    invalid=dict(saved,rise=saved['rise']*1.1)
    try:
        solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=initial,detectorHomotopy=True,detectorResume=invalid)
    except ValueError as e:
        assert 'stage residual' in str(e)
    else:
        raise AssertionError('Invalid checkpoint was accepted')


def test_resume_detector_increased_smoothing_requalifies_stage():
    H,q=fixture()
    stages=[]
    def save(rise,blend,smoothing,residual):
        stages.append(dict(rise=rise.copy(),blend=blend,smoothing=smoothing,stageResidual=residual))
    initial=np.zeros(len(q))
    solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=initial,
        detectorHomotopy=True,detectorSmoothingStart=1.e-3,detectorCheckpoint=save)
    saved=stages[0]
    x,A,d=solveExtremumLimited(H,q,np.array([0]),1e-9,initialRise=initial,
        detectorHomotopy=True,detectorSmoothingStart=1.e-2,detectorResume=saved)
    first=d['extremumBlendHistory'][0]
    assert first['smoothingRetarget'] and first['blend']==saved['blend']
    assert first['smoothing_K']>saved['smoothing'] and first['accepted'] and first['stageResidual']<1e-8
    assert d['extremumConverged'] and np.linalg.norm((A@x-q)[1:])/np.linalg.norm(q[1:])<1e-8
