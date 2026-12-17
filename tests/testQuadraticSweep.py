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


def testPseudoCheckpointCannotAcceptSteadySolution():
    """Zero flow converges immediately, but must pass the unshifted map."""
    from numericalResearch.solvers.flowIteration import FlowIteration
    from numericalResearch.solvers.conservation import ConservationSettings

    m=QuadraticSweepMesh(bareSection(),[0.,.001])
    s=IncompressibleSolver(m,{'inlet':Boundary.inlet((0,0,0),temperature=293.15),
        'outlet':Boundary.outlet(),'pin':Boundary.noSlip(),'duct':Boundary.noSlip()},
        settings=FlowSettings(tolerance=1e-6,maxIterations=3,pseudoIterations=2,
            pseudoTimeStep=.01,pseudoGrowth=2.,quadraticMixedPressure=True,
            conservation=ConservationSettings(massImbalanceTolerance=1e-7)),
        execution=ExecutionSettings('csr'),
        linearReducer=ReusedLinearSystems(ReuseSettings(method='lu'),velocityUnknowns=3*m.nodeCount))
    pseudo=[];strict=[]
    it=FlowIteration(s,s.initial(),None,None)
    _,count,ok,_,_=it.solve(np.zeros((m.nodeCount,3)),0.,
        checkpoint=lambda f,k,r:strict.append((k,r)),
        pseudoCheckpoint=lambda f,k,r,rate:pseudo.append((k,r,rate)))
    assert count==3 and ok and it.diagnostics['conservationVerified']
    assert pseudo==[(1,0.,100.),(2,0.,50.)]
    assert strict==[(3,0.)]
