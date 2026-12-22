import numpy as np
from dataclasses import dataclass
from types import SimpleNamespace
from numericalResearch.materials import Water
import importlib
mod=importlib.import_module('numericalResearch.solvers.steadyNewton')

@dataclass
class State:
    pressure: np.ndarray

def test_viscosity_continuation_restores_material_and_bisects(monkeypatch):
    original=Water()
    solver=SimpleNamespace(liquid=original,linearReducer=None)
    factors=[]
    def fake(s,state,**kw):
        f=s.liquid.viscosity/original.viscosity
        factors.append(f)
        err=1.e-10 if f>=2 or f==1 else .01
        # Force a failed intermediate stage then permit smaller step.
        if len(factors)>5:err=1.e-10
        return State(np.ones(1)*f),dict(newtonScaledResidual=err,newtonHistory=[])
    monkeypatch.setattr(mod,'steadyNewton',fake)
    state,diag=mod.steadyViscosityContinuation(solver,State(np.ones(1)),startFactor=4.)
    assert solver.liquid is original
    assert diag['viscosityTargetRoot'] and factors[-1]==1.
    assert any(not x['accepted'] for x in diag['viscosityContinuation'])
    assert np.allclose(state.pressure,1.)

def test_viscosity_continuation_restores_material_on_exception(monkeypatch):
    import pytest
    original=Water()
    solver=SimpleNamespace(liquid=original,linearReducer=None)
    def fail(*a,**k):raise RuntimeError('test')
    monkeypatch.setattr(mod,'steadyNewton',fail)
    with pytest.raises(RuntimeError):mod.steadyViscosityContinuation(solver,State(np.ones(1)))
    assert solver.liquid is original


def test_small_log_steps_and_secant_predictor(monkeypatch):
    @dataclass
    class Field:
        pressure: np.ndarray
        velocity: np.ndarray
    original=Water()
    solver=SimpleNamespace(liquid=original,linearReducer=None)
    seen=[]
    def fake(s,state,**kw):
        f=s.liquid.viscosity/original.viscosity
        exact=Field(np.array([f*(2.+np.log(f))]),np.array([1.+np.log(f)]))
        seen.append((f,state,exact))
        return exact,dict(newtonScaledResidual=1.e-12,newtonHistory=[])
    monkeypatch.setattr(mod,'steadyNewton',fake)
    r,d=mod.steadyViscosityContinuation(solver,Field(np.ones(1),np.ones(1)),
                                       startFactor=1.4,stepRatio=1.08,secantPredictor=True)
    assert solver.liquid is original and d['viscosityTargetRoot']
    assert seen[-1][0]==1.
    assert max(a[0]/b[0] for a,b in zip(seen,seen[1:]))<=1.08+1e-12
    for h,(_,guess,exact) in zip(d['viscosityContinuation'],seen):
        if h['secantPredictor']:
            np.testing.assert_allclose(guess.velocity,exact.velocity)
            np.testing.assert_allclose(guess.pressure,exact.pressure)
    assert any(h['secantPredictor'] for h in d['viscosityContinuation'])


def test_continuation_forwards_homogeneous_increment_option(monkeypatch):
    original=Water()
    solver=SimpleNamespace(liquid=original,linearReducer=None)
    seen=[]
    def fake(s,state,**kw):
        seen.append((kw['incrementalDirections'],kw['shiftedDirections']))
        return state,dict(newtonScaledResidual=1.e-12,newtonHistory=[])
    monkeypatch.setattr(mod,'steadyNewton',fake)
    _,diag=mod.steadyViscosityContinuation(solver,State(np.ones(1)),startFactor=1.1,
        stepRatio=1.2,shiftedDirections=True,incrementalDirections=True)
    assert solver.liquid is original and diag['viscosityTargetRoot']
    assert seen and all(x==(True,True) for x in seen)
