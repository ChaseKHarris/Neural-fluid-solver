"""Conservation-aware finalization, retry, and recovery regressions."""
from dataclasses import replace, asdict
from types import SimpleNamespace
from pathlib import Path
import json
import numpy as np
import pytest
from numericalResearch.solvers import (
    IncompressibleSolver, FlowSettings, Boundary, SST, ConservationSettings,
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings,
    TurbulenceIterationSettings,
)
from numericalResearch.solvers.flowIteration import FlowIteration
from numericalResearch.solvers.stepRetry import solveAcceptedStep, StepRetrySettings
from numericalResearch.diagnostics.checkpointRecovery import seedAcceptedPrefix
from numericalResearch.materials import Liquid
from testIncompressible import square


@pytest.mark.parametrize("nested",[False,True])
@pytest.mark.parametrize("budget",[1,3])
def testStrictMapMustNotAcceptMassImbalancedInput(nested,budget,monkeypatch):
    mesh=square(4)
    bc={name:Boundary(velocity=(1.,0.),temperature=300.) for name in mesh.surfaceNames}
    bc["right"]=Boundary.outlet(0.)
    settings=FlowSettings(tolerance=2e-3,maxIterations=budget,
        conservation=ConservationSettings(massImbalanceTolerance=1e-6),
        turbulenceIteration=TurbulenceIterationSettings(enabled=nested))
    solver=IncompressibleSolver(mesh,bc,Liquid(1.,.1,.1,1.),SST(),settings)
    exact=solver.initial(velocity=(1.,0.),temperature=300.,k=.01,omega=2.)
    u=exact.velocity.copy()
    outlet=(mesh.points[:,0]==1)&(mesh.points[:,1]>0)&(mesh.points[:,1]<1)
    u[outlet,0]+=4e-6
    old=replace(exact,velocity=u)
    assert not solver.massFlux.measure(u,settings.conservation)["passed"]
    assert solver.massFlux.measure(exact.velocity,settings.conservation)["passed"]
    assert solver.massFlux.measure(u,settings.conservation)["netVolumeFlux"]==pytest.approx(solver.bc.flux(u),abs=1e-15)
    iteration=FlowIteration(solver,old,.001,None)
    calls=[]
    def strictMap(fields,rate,reference,force,tolerance,it,nested):
        assert reference is old
        assert tolerance==settings.linearTolerance
        calls.append(it)
        raw={name:getattr(exact,name).copy() for name in iteration.active}
        return raw,raw,0
    monkeypatch.setattr(iteration,"_map",strictMap)
    fields,it,converged,error,_=iteration.solve(np.zeros_like(u),1000.)
    assert iteration.diagnostics["conservationRejections"]==1
    assert iteration.diagnostics["conservationVerified"]==(budget>1)
    assert converged==(budget>1)
    assert calls==([1,2] if budget>1 else [1])
    assert np.array_equal(old.velocity,u)
    if converged:
        assert iteration.diagnostics["returnedMass"]["passed"]
        np.testing.assert_array_equal(fields["velocity"],exact.velocity)


def testRealOpenFlowConservationGate():
    mesh=square(5)
    inlet=lambda x,t:np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    bc={"left":Boundary.inlet(inlet,temperature=300.),
        "right":Boundary.outlet(0.),"top":Boundary.noSlip(2,temperature=300.),
        "bottom":Boundary.noSlip(2,temperature=300.)}
    settings=FlowSettings(tolerance=2e-3,maxIterations=100,relaxation=.85,
        conservation=ConservationSettings(massImbalanceTolerance=1e-6))
    solver=IncompressibleSolver(mesh,bc,Liquid(1.,.1,.1,1.),settings=settings)
    old=solver.initial(velocity=inlet,temperature=300.)
    result=solver.step(old,.01)
    assert result.converged
    assert solver.nonlinearDiagnostics["conservationVerified"]
    assert solver.massFlux.measure(result.state.velocity,settings.conservation)["passed"]


def testRetryPreservesOldStateAndSettings():
    settings=FlowSettings(anderson=AndersonSettings(enabled=True),
        inexactLinear=InexactLinearSettings(enabled=True),
        temporalPredictor=TemporalPredictorSettings(enabled=True),
        turbulenceIteration=TurbulenceIterationSettings(enabled=True),
        conservation=ConservationSettings(massImbalanceTolerance=1e-6))
    old=object(); previous=object(); seen=[]
    class Solver:
        linearReducer=None
        progress=None
        nonlinearDiagnostics={}
        def step(self,state,dt,raiseOnFailure,previousState):
            assert state is old and dt==.001
            seen.append((self.settings,previousState))
            return SimpleNamespace(converged=True,iterations=2,relativeUpdate=.001)
    solver=Solver()
    solver.settings=settings
    def assess(result,elapsed):
        return dict(accepted=len(seen)==2,massImbalanceFraction=0. if len(seen)==2 else 2e-6)
    result,row=solveAcceptedStep(solver,old,.001,previous,assess)
    assert row["accepted"] and len(row["attempts"])==2
    assert not row["attempts"][0]["accepted"]
    assert seen[0]==(settings,previous)
    fallback,prev=seen[1]
    assert prev is None and fallback.maxIterations==2*settings.maxIterations
    assert fallback.conservation==settings.conservation and fallback.tolerance==settings.tolerance
    assert not any(getattr(fallback,k).enabled for k in ("anderson","inexactLinear","temporalPredictor","turbulenceIteration"))
    assert solver.settings is settings


def testRecoveryCopiesAcceptedPrefixOnly(tmp_path):
    source=tmp_path/"old"; output=tmp_path/"new"
    (source/"cartesian").mkdir(parents=True); output.mkdir()
    config=dict(mesh={"n":4},time={"dt":.001},flow={"tolerance":.002})
    (source/"settings.json").write_text(json.dumps(config))
    for i in range(4):
        (source/"cartesian"/f"step{i:06d}.npz").write_text(str(i))
    state=SimpleNamespace(meshId="mesh",velocity=None)
    def load(path):
        i=int(path.read_text())
        return SimpleNamespace(meshId="mesh",velocity=None,time=i*.001),dict(
            accepted=i<3,converged=True,massImbalanceFraction=1e-9,
            graphEnergyResidualW=1e-8,heatInputW=50.,minimumTemperatureK=293.15,
            minimumK=0.,minimumOmega=1.)
    solver=SimpleNamespace(meshId="mesh",settings=FlowSettings(),
        massFlux=SimpleNamespace(measure=lambda *args:{"passed":True}))
    def write(path,obj): path.write_text(json.dumps(obj))
    seedAcceptedPrefix(source,output,config,solver,SimpleNamespace(dt=.001,steps=5),load,write)
    assert sorted(p.name for p in (output/"cartesian").glob("*.npz"))==[
        "step000000.npz","step000001.npz","step000002.npz"]
    assert (source/"cartesian"/"step000003.npz").exists()
    assert json.loads((output/"recovery.json").read_text())["lastImportedStep"]==2
