"""Assembly equivalence and resource controls."""
import os
import subprocess
import sys
import numpy as np
import pytest
from numericalResearch.execution import ExecutionSettings
from numericalResearch.solvers.assembly import createAssembly
from numericalResearch.solvers import IncompressibleSolver, FlowSettings, Boundary, SST
from numericalResearch.materials import Liquid
from numericalResearch.meshing import PrismMesh, TetMesh
from numericalResearch.solvers.flowElements import FlowElements
from testIncompressible import square


def settingsFor(name):
    if name=="numba":
        pytest.importorskip("numba")
        return ExecutionSettings(name,min(2,ExecutionSettings.validateAllocation()),1)
    return ExecutionSettings(name)


@pytest.mark.parametrize("backend",["csr","numba"])
@pytest.mark.parametrize("kind",["triangle","prism","tetrahedron"])
def testQuadratureAndAssembly(backend,kind):
    if kind=="triangle":
        mesh=square(5)
    elif kind=="prism":
        p=square(2); n=p.nodeCount
        mesh=PrismMesh.fromArrays(np.vstack([np.column_stack((p.points,np.full(n,z))) for z in (0.,.5,1.)]),
            np.vstack([np.column_stack((p.cells+i*n,p.cells+(i+1)*n)) for i in range(2)]))
    else:
        mesh=TetMesh.fromArrays(np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]),[[0,1,2,3]])
    a=FlowElements(mesh)
    s=settingsFor(backend)
    with s.activate():
        b=FlowElements(mesh,execution=s)
        rng=np.random.default_rng(7)
        coefficient=rng.random(a.W.shape)
        for aa,bb in ((a.bilinear(a.shape,a.shape),b.bilinear(b.shape,b.shape)),
                      (a.bilinear(a.G[...,0],a.shape),b.bilinear(b.G[...,0],b.shape)),
                      (a.diffusion(coefficient),b.diffusion(coefficient)),
                      (a.matrix(rng.normal(size=(*a.cells.shape,a.cells.shape[1]))),None)):
            if bb is not None:
                np.testing.assert_allclose(aa.toarray(),bb.toarray(),rtol=2e-13,atol=2e-13)
        v=rng.normal(size=(*a.cells.shape,a.cells.shape[1]))
        np.testing.assert_allclose(a.matrix(v).toarray(),b.matrix(v).toarray(),atol=1e-13)
        np.testing.assert_allclose(a.load(a.shape,coefficient),b.load(b.shape,coefficient),atol=1e-13)
        np.testing.assert_allclose(a.bilinear(a.shape,a.shape).toarray(),
                                   b.bilinear(b.N,b.N).toarray(),atol=1e-13)
        with pytest.raises(ValueError): b.matrix(np.zeros(1))
        with pytest.raises(ValueError): b.vector(np.zeros((1,1)))
        with pytest.raises(ValueError): b.bilinear(np.zeros((2,2)),b.shape)
        q=rng.normal(size=(*a.cells.shape,3))
        np.testing.assert_allclose(a.vector(q),b.vector(q),atol=1e-13)
        # Index arrays must be independent of other matrices and the plan.
        x=b.bilinear(b.shape,b.shape)
        x.data[:]=0.; x.eliminate_zeros()
        np.testing.assert_allclose(a.bilinear(a.shape,a.shape).toarray(),
                                   b.bilinear(b.shape,b.shape).toarray(),atol=1e-13)


@pytest.mark.parametrize("backend",["csr","numba"])
def testTransientTransportedSST(backend):
    mesh=square(5)
    liquid=Liquid(1.,.01,.01,1.)
    model=SST()
    k,omega=model.inlet(1.,.05,.1)
    inlet=lambda x,t: np.column_stack((4*x[:,1]*(1-x[:,1]),0*x[:,1]))
    bc={"left":Boundary.inlet(inlet,temperature=300.,k=k,omega=omega),
        "right":Boundary.outlet(0.),"top":Boundary.noSlip(2,temperature=300.),
        "bottom":Boundary.noSlip(2,heatFlux=.01)}
    flow=FlowSettings(tolerance=1e-7,maxIterations=100,relaxation=.65,
        linearTolerance=1e-10,skewConvection=True,gradDiv=.15,thermalScheme="conservativeGraph")
    initial=dict(velocity=inlet,temperature=300.,k=k,omega=omega)
    a=IncompressibleSolver(mesh,bc,liquid,model,flow)
    s=settingsFor(backend)
    with s.activate():
        b=IncompressibleSolver(mesh,bc,liquid,model,flow,execution=s)
        x,y=a.initial(**initial),b.initial(**initial)
        for _ in range(2):
            ra,rb=a.step(x,.01),b.step(y,.01)
            x,y=ra.state,rb.state
            assert ra.converged and rb.converged
            assert ra.iterations==rb.iterations
            for field in ("velocity","pressure","temperature","k","omega"):
                np.testing.assert_allclose(getattr(x,field),getattr(y,field),rtol=1e-9,atol=1e-9)
            assert abs(ra.netVolumeFlux-rb.netVolumeFlux)<1e-10
            assert abs(b.thermalDiagnostics["graphEnergyResidualW"])<1e-8
        assert b.fe.assembly.diagnostics()["operations"]["bilinear"]["calls"]>0


def testExecutionEnvironmentAndRankGuard(monkeypatch):
    monkeypatch.setenv("SLURM_NTASKS","2")
    with pytest.raises(RuntimeError,match="MPI"):
        ExecutionSettings.validateAllocation()
    monkeypatch.delenv("SLURM_NTASKS")
    with pytest.raises(ValueError):
        ExecutionSettings("numpy",4,1)
    script="from numericalResearch.execution import ExecutionSettings; import sys,os; assert 'numpy' not in sys.modules; ExecutionSettings().configureEnvironment(); assert os.environ['OPENBLAS_NUM_THREADS']=='1'"
    subprocess.run([sys.executable,"-c",script],check=True)
