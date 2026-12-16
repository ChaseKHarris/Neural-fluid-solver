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
