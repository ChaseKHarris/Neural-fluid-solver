"""Nested SST convergence must meet the original, strict one-pass map."""
from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.solvers import (IncompressibleSolver,FlowSettings,Boundary,SST,
    AndersonSettings,InexactLinearSettings,TemporalPredictorSettings,TurbulenceIterationSettings,
    ReusedLinearSystems,ReuseSettings)
from numericalResearch.solvers.nonlinear import FieldLayout
from numericalResearch.solvers.turbulenceIteration import positiveTrial
from numericalResearch.materials import Liquid
from testIncompressible import square


def testPositiveTemporalAndTrialLimiter():
    p=TemporalPredictorSettings(enabled=True,positivityPreserving=True)
    current=np.array([.1,.5,0.]); previous=np.array([.4,.1,0.])
    candidate,bad=p.positivePrediction(current,previous,1.,1e-14)
    np.testing.assert_allclose(candidate,[.1,.9,1e-14],atol=1e-15)
    assert bad.tolist()==[True,False,True]
    np.testing.assert_allclose(current,[.1,.5,0.])
    candidate,n=positiveTrial(np.array([-1.,.7,-1.]),current,1e-14,
                              (np.array([2]),np.array([0.])))
    np.testing.assert_allclose(candidate,[.1,.7,0.])
    assert n==1


@pytest.mark.parametrize("innerBudget",[1,10])
def testNestedTransientSSTOriginalGate(innerBudget):
    mesh=square(6)
    liquid=Liquid(1.,.01,.01,1.)
    model=SST()
    k,omega=model.inlet(1.,.05,.1)
    inlet=lambda x,t:np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    bc={"left":Boundary.inlet(inlet,temperature=300.,k=k,omega=omega),
        "right":Boundary.outlet(0.),"top":Boundary.noSlip(2,temperature=300.),
        "bottom":Boundary.noSlip(2,heatFlux=.01)}
    base=FlowSettings(tolerance=1e-7,maxIterations=150,relaxation=.65,
        linearTolerance=1e-10,skewConvection=True,gradDiv=.15,
        adaptiveRelaxation=True,thermalScheme="conservativeGraph")
    nested=replace(base,
        anderson=AndersonSettings(enabled=True),
        inexactLinear=InexactLinearSettings(enabled=True),
        temporalPredictor=TemporalPredictorSettings(enabled=True,positivityPreserving=True),
        turbulenceIteration=TurbulenceIterationSettings(enabled=True,
            maxInnerIterations=innerBudget,tolerance=1e-8,relaxation=.85))
    a=IncompressibleSolver(mesh,bc,liquid,model,base)
    backend=ReusedLinearSystems(ReuseSettings(method="schur-gmres",restart=40,maxCycles=12),
                                velocityUnknowns=2*mesh.nodeCount)
    b=IncompressibleSolver(mesh,bc,liquid,model,nested,linearReducer=backend)
    initial=dict(velocity=inlet,temperature=300.,k=k,omega=omega)
    x,y=a.initial(**initial),b.initial(**initial)
    prev=None
    counts=[0,0,0]
    for i in range(3):
        ra=a.step(x,.01)
        rb=b.step(y,.01,previousState=prev)
        counts[0]+=ra.iterations; counts[1]+=rb.iterations
        diag=b.nonlinearDiagnostics
        counts[2]+=diag["turbulenceEvaluations"]
        assert rb.converged and diag["coupledVerification"]
        assert diag["lastLinearTolerance"]==base.linearTolerance
        assert max(diag["fieldUpdates"].values())<=base.tolerance
        assert diag["momentumEvaluations"]==rb.iterations
        if innerBudget>1: assert diag["turbulenceEvaluations"]>rb.iterations
        if i: assert "k" in diag["predictorFields"]
        # Independently recompute the original strict coupled map on the
        # returned state, using an independent direct backend and old RHS.
        state=rb.state
        c=a._closure(state.velocity,state.k,state.omega)
        un,pn=a._momentum(state.velocity,c["nut"],100.,y.velocity,state.time,np.zeros_like(state.velocity))
        kn,wn,_=a._turbulence(un,state.k,state.omega,y,100.,state.time)
        fields={name:getattr(state,name) for name in ("velocity","pressure","k","omega")}
        layout=FieldLayout(fields)
        v=layout.pack(fields); w=layout.pack(dict(velocity=un,pressure=pn,k=kn,omega=wn))
        assert max(layout.updates(v,w,layout.scales(v,w)).values())<=base.tolerance*1.01
        for name in ("velocity","pressure","temperature","k","omega"):
            np.testing.assert_allclose(getattr(ra.state,name),getattr(rb.state,name),rtol=3e-5,atol=3e-6)
        assert abs(a.thermalDiagnostics["graphEnergyResidualW"])<1e-8
        assert abs(b.thermalDiagnostics["graphEnergyResidualW"])<1e-8
        assert abs(ra.netVolumeFlux-rb.netVolumeFlux)<1e-8
        prev,y=y,rb.state
        x=ra.state
    assert backend.diagnostics()["systems"]["k"]["inexactSolves"]==0
    assert backend.diagnostics()["systems"]["omega"]["inexactSolves"]==0
    print("NESTED_SST",innerBudget,counts,flush=True)


def testInnerBudgetIsNotConvergence():
    mesh=square(4)
    model=SST()
    bc={name:Boundary(velocity=(0.,0.),temperature=300.) for name in mesh.surfaceNames}
    settings=FlowSettings(tolerance=1e-10,maxIterations=1,
        turbulenceIteration=TurbulenceIterationSettings(enabled=True,maxInnerIterations=1))
    solver=IncompressibleSolver(mesh,bc,Liquid(1.,.1,.1,1.),model,settings)
    result=solver.step(solver.initial(k=.01,omega=2.),.1,raiseOnFailure=False)
    assert not result.converged
    assert not solver.nonlinearDiagnostics["coupledVerification"]
