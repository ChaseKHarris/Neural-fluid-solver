import numpy as np
import pytest
from numericalResearch.meshing import SectionMesh, PrismMesh, TetMesh
from numericalResearch.solvers.incompressible import IncompressibleSolver, FlowSettings
from numericalResearch.materials import Liquid
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.turbulence import SST
from numericalResearch.solvers.flowElements import FlowElements


def square(n=6):
    x,y=np.meshgrid(np.linspace(0,1,n+1),np.linspace(0,1,n+1)); p=np.column_stack((x.ravel(),y.ravel())); a=np.arange((n+1)**2).reshape(n+1,n+1)[:-1,:-1].ravel(); e=np.vstack((np.column_stack((a,a+1,a+n+2)),np.column_stack((a,a+n+2,a+n+1))))
    m=SectionMesh.fromArrays(p,e); b=m.boundaryEdges; mid=p[b].mean(axis=1); m.bindSurfaces((),{'left':b[mid[:,0]==0],'right':b[mid[:,0]==1],'bottom':b[mid[:,1]==0],'top':b[mid[:,1]==1]}); return m


def testCouetteAndThermal():
    m=square(); liquid=Liquid(1,.1,.1,1); bc={name:Boundary(velocity=lambda x,t:np.column_stack((x[:,1],0*x[:,1])),temperature=lambda x,t:300+2*x[:,1]) for name in m.surfaceNames}
    s=IncompressibleSolver(m,bc,liquid); r=s.steady(); print('couette',r.iterations,r.divergenceRMS,r.relativeUpdate)
    assert np.max(abs(r.state.velocity[:,0]-m.points[:,1]))<1e-6
    assert np.max(abs(r.state.velocity[:,1]))<1e-6
    assert np.max(abs(r.state.temperature-(300+2*m.points[:,1])))<1e-6
    assert abs(r.netVolumeFlux)<1e-10 and r.divergenceRMS<1e-6


def testPressureGradient():
    m=square(4); bc={name:Boundary.noSlip(2,temperature=300.) for name in m.surfaceNames}; s=IncompressibleSolver(m,bc,Liquid(1,.1,.1,1),bodyForce=(2.,0.)); r=s.steady(); print('pressure',r.iterations,r.state.pressure.min(),r.state.pressure.max())
    assert np.max(abs(r.state.velocity))<1e-7
    assert np.max(abs(r.state.pressure-2*m.points[:,0]))<1e-6


def testTransientConduction():
    m=square(10); liquid=Liquid(1,.1,.1,1); bc={name:Boundary.noSlip(2,temperature=300.) for name in m.surfaceNames}; s=IncompressibleSolver(m,bc,liquid)
    mode=lambda x:np.sin(np.pi*x[:,0])*np.sin(np.pi*x[:,1]); old=s.initial(temperature=lambda x,t:300+mode(x)); r=s.step(old,.01)
    expected=300+mode(m.points)/(1+.01*.1*2*np.pi**2); print('conduction',np.max(abs(r.state.temperature-expected)))
    assert np.max(abs(r.state.temperature-expected))<.001 and r.state.time==.01


def testSSTCoefficientsAndDecay():
    model=SST(); g=np.zeros((1,2,2)); g[0,0,1]=2.; a=np.ones(1); c=model.coefficients(.01,a,2*a,.001*a,g,np.zeros((1,2)),np.zeros((1,2)))
    assert np.allclose(c['F1'],1) and np.allclose(c['nut'],.31/2) and np.allclose(c['production'],.62)
    m=square(3); bc={name:Boundary(velocity=(0.,0.),temperature=300.) for name in m.surfaceNames}; s=IncompressibleSolver(m,bc,Liquid(1,.1,.1,1),model)
    old=s.initial(k=.01,omega=2.); dt=.1; r=s.step(old,dt); w=2*old.omega[0]/(1+np.sqrt(1+4*.0828*dt*old.omega[0])); k=.01/(1+dt*.09*w)
    print('SST',r.iterations,r.state.k.min(),r.state.omega.min(),r.clippedTurbulenceNodes)
    assert np.allclose(r.state.omega,w,rtol=1e-6) and np.allclose(r.state.k,k,rtol=1e-6)
    assert r.clippedTurbulenceNodes==0


def testPrismAndTetQuadrature():
    p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[1.,0.,1.],[0.,1.,1.]])
    for mesh,measure in [(PrismMesh.fromArrays(p,[[0,1,2,3,4,5]]),.5),(TetMesh.fromArrays(p[:4],[[0,1,2,3]]),1/6)]:
        fe=FlowElements(mesh); assert np.isclose(fe.measure.sum(),measure); assert np.allclose(fe.grad(mesh.points),np.eye(3))
        mesh.bindSurfaces((),{'boundary':mesh.boundaryFaces}); solver=IncompressibleSolver(mesh,{'boundary':Boundary(velocity=(0.,0.,0.),temperature=300.)}); r=solver.steady(); assert np.allclose(r.state.velocity,0) and np.allclose(r.state.temperature,300)


def testWallSSTRANSandURANS():
    m=square(6); liquid=Liquid(1,.01,.01,1); model=SST(); k,w=model.inlet(1,.05,.1)
    inlet=lambda x,t:np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    bc={'left':Boundary.inlet(inlet,temperature=300.,k=k,omega=w),'right':Boundary.outlet(0),'top':Boundary.noSlip(2,temperature=300.),'bottom':Boundary.noSlip(2,heatFlux=.01)}
    s=IncompressibleSolver(m,bc,liquid,model,FlowSettings(maxIterations=200,relaxation=.35,tolerance=1e-6))
    r=s.steady(); tr=s.step(r.state,.05)
    for result in (r,tr):
        assert result.converged and abs(result.netVolumeFlux)<1e-6 and result.clippedTurbulenceNodes==0
        assert np.all(result.state.k>=0) and np.all(result.state.omega>0)
        assert np.all(result.state.k[s.bc.wallNodes]==0.) and np.all(result.state.omega[s.bc.wallNodes]==s.wallOmega[s.bc.wallNodes])
        assert result.state.temperature.max()>300
    assert tr.state.time==.05 and np.allclose(s.distance[s.bc.wallNodes],0)
    assert r.field(m,'temperature').onSurface(m,'bottom').shape==(7,)


def testPrescribedHeatFlux():
    m=square(4); bc={name:Boundary.noSlip(2) for name in m.surfaceNames}; bc['top']=Boundary.noSlip(2,temperature=300.); bc['bottom']=Boundary.noSlip(2,heatFlux=2.)
    r=IncompressibleSolver(m,bc,Liquid(1,.1,1,1)).steady()
    assert np.max(abs(r.state.temperature-(302-2*m.points[:,1])))<1e-8


def testBoundaryValidation():
    m=square(2)
    with pytest.raises(ValueError): IncompressibleSolver(m,{'left':Boundary.noSlip(2)})
    bc={name:Boundary.noSlip(2,temperature=300.) for name in m.surfaceNames}; bc['top']=Boundary.inlet((0,1),temperature=300.)
    s=IncompressibleSolver(m,bc)
    with pytest.raises(ValueError,match='nonzero net flux'): s.steady()



def testParabolicFlowRefinement():
    errors=[]; pressureErrors=[]
    exact=lambda x,t:np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    for n in (4,8,16):
        m=square(n); bc={name:Boundary(velocity=exact,temperature=300.) for name in m.surfaceNames}
        r=IncompressibleSolver(m,bc,Liquid(1,.1,.1,1),bodyForce=(.8,0.)).steady()
        errors.append(np.max(abs(r.state.velocity-exact(m.points,0))))
        pressureErrors.append(np.max(abs(r.state.pressure)))
    assert errors[-1]<.003 and all(a/b>3 for a,b in zip(errors,errors[1:]))
    assert pressureErrors[-1]<.08 and all(a>b for a,b in zip(pressureErrors,pressureErrors[1:]))


def testThreeDimensionalPrismShear():
    sec=square(3); p=sec.points; n=len(p); z=[0.,.5,1.]
    points=np.vstack([np.column_stack((p,np.full(n,t))) for t in z]); t=sec.cells
    cells=np.vstack([np.column_stack((t+i*n,t+(i+1)*n)) for i in range(2)])
    m=PrismMesh.fromArrays(points,cells); m.bindSurfaces((),{'boundary':m.boundaryFaces})
    exact=lambda x,t:np.column_stack((x[:,2],0*x[:,2],0*x[:,2]))
    bc={'boundary':Boundary(velocity=exact,temperature=lambda x,t:300+2*x[:,2])}
    r=IncompressibleSolver(m,bc,Liquid(1,.1,.1,1)).steady()
    assert np.max(abs(r.state.velocity-exact(points,0)))<1e-6
    assert np.max(abs(r.state.temperature-300-2*points[:,2]))<1e-8
    assert r.divergenceRMS<1e-6


def testConservativeGraphHeatConduction():
    m=square(5)
    bc={name:Boundary.noSlip(2) for name in m.surfaceNames}
    bc['top']=Boundary.noSlip(2,temperature=300.)
    bc['bottom']=Boundary.noSlip(2,heatFlux=2.)
    s=IncompressibleSolver(m,bc,Liquid(1,.1,1,1),
        settings=FlowSettings(thermalScheme='conservativeGraph'))
    r=s.steady()
    assert np.max(np.abs(r.state.temperature-(302-2*m.points[:,1])))<1e-7
    assert abs(s.thermalDiagnostics['graphEnergyResidualW'])<1e-8

def testSkewConvectionAndGraphConstantTemperature():
    m=square(5)
    exact=lambda x,t:np.column_stack((x[:,1],0*x[:,1]))
    bc={name:Boundary(velocity=exact,temperature=300.) for name in m.surfaceNames}
    s=IncompressibleSolver(m,bc,Liquid(1,.1,.1,1),
        settings=FlowSettings(skewConvection=True,gradDiv=.15,
            pseudoIterations=3,thermalScheme='conservativeGraph'))
    r=s.steady()
    assert np.max(np.abs(r.state.velocity-exact(m.points,0)))<1e-6
    assert np.allclose(r.state.temperature,300.)
    assert abs(s.thermalDiagnostics['graphEnergyResidualW'])<1e-8


@pytest.mark.parametrize("pressureMethod", ["ilu", "amg"])
def testSchurMatchesDirectTransientSST(pressureMethod):
    """Real FE momentum, both SST transports and thermal conservation."""
    from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings, SchurSettings
    if pressureMethod == "amg":
        pytest.importorskip("pyamg")
    mesh = square(5)
    liquid = Liquid(1., .01, .01, 1.)
    model = SST()
    k, omega = model.inlet(1., .05, .1)
    inlet = lambda x,t: np.column_stack((4*x[:,1]*(1-x[:,1]), 0*x[:,1]))
    bc = {
        "left": Boundary.inlet(inlet, temperature=300., k=k, omega=omega),
        "right": Boundary.outlet(0.),
        "top": Boundary.noSlip(2, temperature=300.),
        "bottom": Boundary.noSlip(2, heatFlux=.01),
    }
    settings = FlowSettings(maxIterations=100, relaxation=.65, tolerance=1e-7,
                            linearTolerance=1e-10, skewConvection=True,
                            gradDiv=.15, thermalScheme="conservativeGraph")
    direct = IncompressibleSolver(mesh, bc, liquid, model, settings)
    backend = ReusedLinearSystems(
        ReuseSettings(method="schur-gmres", restart=40, maxCycles=12,
                      schur=SchurSettings(pressureMethod=pressureMethod)),
        velocityUnknowns=2*mesh.nodeCount)
    schur = IncompressibleSolver(mesh, bc, liquid, model, settings, linearReducer=backend)
    a = direct.initial(velocity=inlet, temperature=300., k=k, omega=omega)
    b = schur.initial(velocity=inlet, temperature=300., k=k, omega=omega)
    for _ in range(2):
        ra = direct.step(a, .01)
        rb = schur.step(b, .01)
        a, b = ra.state, rb.state
        assert ra.converged and rb.converged
        assert abs(ra.netVolumeFlux-rb.netVolumeFlux) < 1e-8
        for field in ("velocity", "pressure", "temperature", "k", "omega"):
            np.testing.assert_allclose(getattr(a, field), getattr(b, field),
                                       rtol=2e-5, atol=2e-6)
        assert abs(schur.thermalDiagnostics["graphEnergyResidualW"]) < 1e-8
    stats = backend.diagnostics()["systems"]
    assert stats["momentum"]["maximumResidual"] <= 1e-8
    assert stats["momentum"]["warmStarts"] > 0
    assert stats["momentum"]["reusedSolves"] > 0
    assert stats["momentum"]["directFallbacks"] == 0
    assert {"momentum", "temperature", "k", "omega"} <= stats.keys()


def testSchurClosedPressureGauge3D():
    """Three velocity components and one eliminated pressure reference."""
    from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings
    sec = square(3)
    p = sec.points
    n = len(p)
    points = np.vstack([np.column_stack((p, np.full(n,z))) for z in (0., .5, 1.)])
    cells = np.vstack([np.column_stack((sec.cells+i*n, sec.cells+(i+1)*n)) for i in range(2)])
    mesh = PrismMesh.fromArrays(points, cells)
    mesh.bindSurfaces((), {"boundary": mesh.boundaryFaces})
    exact = lambda x,t: np.column_stack((x[:,2], 0*x[:,2], 0*x[:,2]))
    bc = {"boundary": Boundary(velocity=exact, temperature=300.)}
    backend = ReusedLinearSystems(ReuseSettings(method="schur-gmres", maxCycles=8),
                                  velocityUnknowns=3*mesh.nodeCount)
    s = IncompressibleSolver(mesh, bc, Liquid(1.,.1,.1,1.), linearReducer=backend)
    result = s.steady()
    np.testing.assert_allclose(result.state.velocity, exact(points,0), atol=1e-6)
    assert result.divergenceRMS < 1e-6
    assert backend.diagnostics()["systems"]["momentum"]["pressureUnknowns"] == mesh.nodeCount-1


@pytest.mark.parametrize("acceleration", ["anderson", "inexact", "combined"])
def testAcceleratedTransientSSTMatchesBaseline(acceleration):
    from dataclasses import replace
    from numericalResearch.solvers import (AndersonSettings, InexactLinearSettings,
        TemporalPredictorSettings, ReusedLinearSystems, ReuseSettings, SchurSettings)
    mesh=square(6)
    liquid=Liquid(1.,.01,.01,1.)
    model=SST()
    k,omega=model.inlet(1.,.05,.1)
    inlet=lambda x,t: np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    bc={"left":Boundary.inlet(inlet,temperature=300.,k=k,omega=omega),
        "right":Boundary.outlet(0.),"top":Boundary.noSlip(2,temperature=300.),
        "bottom":Boundary.noSlip(2,heatFlux=.01)}
    base=FlowSettings(tolerance=1e-7,maxIterations=150,relaxation=.65,
        linearTolerance=1e-10,skewConvection=True,gradDiv=.15,
        adaptiveRelaxation=True,thermalScheme="conservativeGraph")
    accelerated=replace(base,
        anderson=AndersonSettings(enabled=acceleration!="inexact",depth=4),
        inexactLinear=InexactLinearSettings(enabled=acceleration!="anderson"),
        temporalPredictor=TemporalPredictorSettings(enabled=True))
    def make(settings):
        backend=ReusedLinearSystems(ReuseSettings(method="schur-gmres",restart=40,
            maxCycles=12,schur=SchurSettings(pressureMethod="ilu")),
            velocityUnknowns=2*mesh.nodeCount)
        return IncompressibleSolver(mesh,bc,liquid,model,settings,linearReducer=backend)
    a,b=make(base),make(accelerated)
    initial=dict(velocity=inlet,temperature=300.,k=k,omega=omega)
    x,y=a.initial(**initial),b.initial(**initial)
    prev=None
    counts=[0,0]
    accepted=0
    loose=0
    for i in range(3):
        ra=a.step(x,.01)
        rb=b.step(y,.01,previousState=prev)
        prev,y=y,rb.state
        x=ra.state
        counts[0]+=ra.iterations; counts[1]+=rb.iterations
        diag=b.nonlinearDiagnostics
        accepted+=diag["andersonAccepted"]; loose+=diag["inexactEvaluations"]
        assert ra.converged and rb.converged
        assert diag["lastLinearTolerance"]==base.linearTolerance
        assert max(diag["fieldUpdates"].values())<=base.tolerance
        if i: assert diag["predictorFields"]
        for field in ("velocity","pressure","temperature","k","omega"):
            np.testing.assert_allclose(getattr(x,field),getattr(y,field),rtol=3e-5,atol=3e-6)
        assert abs(ra.netVolumeFlux-rb.netVolumeFlux)<1e-8
        assert abs(b.thermalDiagnostics["graphEnergyResidualW"])<1e-8
    if acceleration!="inexact": assert accepted>0
    if acceleration!="anderson": assert loose>0
    print("ACCELERATED_SST",acceleration,counts,"accepted",accepted,"inexact",loose)
