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
