"""Numerical tests for fixed-point policy components."""
import numpy as np
import pytest
from scipy.sparse import diags
from numericalResearch.solvers import (
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings,
    ReusedLinearSystems, ReuseSettings,
)
from numericalResearch.solvers.nonlinear import FieldLayout, AndersonAccelerator


def test_anderson_accelerates_scaled_linear_fixed_point():
    layout = FieldLayout(dict(velocity=np.zeros(2), pressure=np.zeros(2)))
    accelerator = AndersonAccelerator(AndersonSettings(enabled=True, depth=4,
                                    startIteration=2), layout)
    # Different dimensions and physical units, same fixed point.
    target = np.array([1., 2., 1e5, -2e5])
    contraction = np.array([.6, .4, .7, .5])
    x = np.zeros(4)
    for i in range(1, 20):
        y = target+contraction*(x-target)
        scales = layout.scales(x,y)
        trial = accelerator.propose(x,y,scales,1.,i)
        x = y if trial is None else trial
        if np.linalg.norm((x-target)/target) < 1e-8:
            break
    np.testing.assert_allclose(x,target,rtol=1e-6)
    assert i < 20


def test_slow_contraction_rejects_unbounded_anderson_step():
    layout = FieldLayout(dict(pressure=np.zeros(1)))
    accelerator = AndersonAccelerator(AndersonSettings(enabled=True,startIteration=2),layout)
    x=np.zeros(1)
    for i in range(1,3):
        y=.95*x+.05
        scales=layout.scales(x,y)
        trial=accelerator.propose(x,y,scales,1.,i)
        assert trial is None  # exact extrapolation would be 20 times the Picard step
        x=y
    assert 0 < x[0] < 1


def test_forcing_and_temporal_settings():
    policy = InexactLinearSettings(enabled=True)
    assert policy.tolerance(np.inf,2e-3,1e-8) == 1e-4
    assert policy.tolerance(.02,2e-3,1e-8) == pytest.approx(2e-5)
    assert policy.tolerance(.005,2e-3,1e-8) == 1e-8
    assert InexactLinearSettings().tolerance(1.,2e-3,1e-8) == 1e-8
    predictor = TemporalPredictorSettings(enabled=True, maximumFactor=.5)
    np.testing.assert_allclose(predictor.predict(np.array([2.]),np.array([1.]),2.),[2.5])


def test_explicit_inexact_backend_and_strict_gate():
    n=60
    A=diags([-np.ones(n-1),3*np.ones(n),-.7*np.ones(n-1)],[-1,0,1],format="csr")
    b=np.arange(n,dtype=float)
    backend=ReusedLinearSystems(ReuseSettings(method="ilu-gmres",relativeTolerance=1e-9))
    fixed=np.array([0]); values=np.array([.5])
    for inexact,tol in ((True,1e-4),(False,1e-9)):
        x=backend.solve(A,b,fixed,values,tol,field="k",inexact=inexact)
        rhs=b[1:]-A[1:,0].toarray().ravel()*values[0]
        assert np.linalg.norm((A@x-b)[1:])/np.linalg.norm(rhs)<=tol
        assert x[0]==.5
    d=backend.diagnostics()["systems"]["k"]
    assert d["inexactSolves"]==1 and d["strictSolves"]==1
    assert d["maximumStrictResidual"]<=1e-9
