"""Quadratic volume integration checks independent of the heated benchmark."""
import numpy as np
from types import SimpleNamespace
from numericalResearch.meshing.circularOffset import buildCircularSection,CircularOffsetPolicy
from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
from numericalResearch.execution import ExecutionSettings
from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems

def bareSection():
    return buildCircularSection(SimpleNamespace(radius=.00381,center=(0.,0.),wire=None),.00561,
        CircularOffsetPolicy(sectors=16,layers=2,coreRows=2))
def testBareQuadraticVolume():
    s=bareSection();m=QuadraticSweepMesh(s,[0.,.0005,.001]);f=QuadraticFlowElements(m,ExecutionSettings('csr'))
    assert m.faceTopology().componentCount==1
    assert f.scaledJacobian.min()>0
    assert np.allclose(f.N.sum(axis=2)[f.W>0],1)
    assert np.max(abs(f.G.sum(axis=2)))<1e-8
    vol=np.pi*(.00561**2-.00381**2)*.001
    assert abs(f.W.sum()/vol-1)<1e-4
    assert np.linalg.norm(f.diffusion(np.ones_like(f.W))@np.ones(f.n))<1e-10
    assert np.allclose(f.grad(m.points)[f.W>0],np.eye(3),atol=1e-10)
    for name in ('inlet','outlet','pin','duct'):
        rules=[r for i in m.faceTopology().faceIds(m.surface(name).facets,True) for r in f.faceRule(i)]
        assert np.allclose(sum((a for _,_,_,a in rules)),[0,0,(-1 if name=='inlet' else 1)*vol/.001 if name in ('inlet','outlet') else 0],atol=1e-7)
def testSteadyAdapterZeroField():
    m=QuadraticSweepMesh(bareSection(),[0.,.001])
    # The real 3D solver factory and sparse reducer, not a special section solver.
    s=IncompressibleSolver(m,{'inlet':Boundary.inlet((0,0,0),temperature=293.15),
        'outlet':Boundary.outlet(),'pin':Boundary.noSlip(),'duct':Boundary.noSlip()},
        settings=FlowSettings(tolerance=1e-6,maxIterations=3),execution=ExecutionSettings('csr'),
        linearReducer=ReusedLinearSystems(ReuseSettings(method='lu'),velocityUnknowns=3*m.nodeCount))
    r=s.steady();assert r.converged;assert np.linalg.norm(r.state.velocity)<1e-12
    assert np.max(abs(r.state.temperature-293.15))<1e-7
if __name__=='__main__':
    testBareQuadraticVolume();testSteadyAdapterZeroField();print('quadratic sweep tests passed')

def testMixedPressureSpace():
    m=QuadraticSweepMesh(bareSection(),[0.,.0002,.001])
    f=QuadraticFlowElements(m,ExecutionSettings('csr'))
    P=f.pressureProlongation()
    assert P.shape[0]==m.nodeCount and P.shape[1]<m.nodeCount
    assert np.allclose(P@np.ones(P.shape[1]),1.)
    # A linear axial pressure is represented exactly even on unequal slabs.
    cornerRows=np.flatnonzero(np.diff(P.indptr)==1)
    coeff=np.zeros(P.shape[1]);coeff[P.indices[P.indptr[cornerRows]]]=m.points[cornerRows,2]
    assert np.allclose(P@coeff,m.points[:,2],atol=1e-14)
    assert np.allclose(f.grad(P@coeff)[f.W>0], [0,0,1],atol=1e-10)

def testMixedAnnulusDevelopedMomentum():
    """Analytic 3D Stokes/NS profile, no prescribed interior field."""
    from numericalResearch.meshing.normalContourSection import normalContourSection
    from numericalResearch.solvers.steadyAnnularEnergy import gradedRadius
    from numericalResearch.materials import Water
    from numericalResearch.solvers.conservation import ConservationSettings
    a,b,L,U,mu=.00381,.008,.0254,.05,.001
    log=np.log(b/a);G=8*mu*U/(a*a+b*b-(b*b-a*a)/log)
    def vel(x,t):
        r=np.linalg.norm(x[:,:2],axis=1)
        u=G/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/log)
        return np.column_stack((0*u,0*u,u))
    def shear(x,t):
        r=np.linalg.norm(x[:,:2],axis=1)
        v=G/4*(-2*r+(b*b-a*a)/(r*log))
        return np.column_stack((v[:,None]*x[:,:2]/r[:,None],0*r))
    section=normalContourSection(SimpleNamespace(radius=a,center=(0.,0.),wire=None),b,sectors=8,radialEdges=gradedRadius(a,b,8,2.5))
    m=QuadraticSweepMesh(section,L*np.linspace(0,1,5)**2)
    s=IncompressibleSolver(m,{'inlet':Boundary.inlet(vel,temperature=293.15),
        'outlet':Boundary.outlet(0.,traction=shear),'pin':Boundary.noSlip(heatFlux=5000.),'duct':Boundary.noSlip()},
        Water(density=1000.,viscosity=mu,conductivity=.6,specificHeat=4180.),
        settings=FlowSettings(tolerance=2e-5,conservation=ConservationSettings(massImbalanceTolerance=2e-6)),
        execution=ExecutionSettings('csr'),linearReducer=ReusedLinearSystems(ReuseSettings(method='lu'),velocityUnknowns=3*m.nodeCount))
    result=s.steady(s.initial(velocity=vel,pressure=lambda x,t:G*(L-x[:,2])))
    assert result.converged
    f=s.fe;exact=f.at(vel(m.points,0.));actual=f.at(result.state.velocity)
    assert np.sqrt(np.sum(f.W*np.sum((actual-exact)**2,axis=-1))/np.sum(f.W*np.sum(exact**2,axis=-1)))<.01
    assert abs(result.state.pressure[m.surface('inlet').nodeIds].mean()/ (G*L)-1)<.02
    assert s.thermalDiagnostics['relativeResidual']<1e-9
    assert result.state.temperature.max()>293.15
