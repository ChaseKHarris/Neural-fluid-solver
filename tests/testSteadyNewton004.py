import numpy as np
import pytest

def check(s,u,p):
    from numericalResearch.solvers.steadyNewton import extraJacobian
    f=s.fe;n=f.n;d=f.dim;mixed=s.settings.quadraticMixedPressure and hasattr(f,'pressureProlongation')
    P=f.pressureProlongation() if mixed else None
    rng=np.random.default_rng(932)
    x=np.r_[u.T.ravel(),p[f.pressureCornerIds] if mixed else p]
    def assemble(v):
        w=v[:d*n].reshape(d,n).T;q=P@v[d*n:] if mixed else v[d*n:]
        A,b,ids,val=s._momentum(w,np.zeros(f.W.shape),0.,w,0.,np.zeros_like(w),assembleOnly=True)
        return A,b,ids,val
    A,b,ids,val=assemble(x);x[ids]=val
    A,b,ids,val=assemble(x)
    direction=rng.normal(size=len(x));direction[ids]=0.
    u=x[:d*n].reshape(d,n).T;p=P@x[d*n:] if mixed else x[d*n:]
    J=A+extraJacobian(s,u,p,np.zeros_like(u))
    if mixed:
        from numericalResearch.solvers.steadyNewton import mixedExtraJacobianAction
        dv=rng.normal(size=len(x)); v=dv[:d*n].reshape(d,n).T
        uprobe=rng.normal(size=u.shape)*.13
        q=mixedExtraJacobianAction(s,uprobe,v,chunk=1).T.ravel()
        truth=(extraJacobian(s,uprobe,p,np.zeros_like(u))@dv)[:d*n]
        assert np.linalg.norm(truth)>0
        assert np.linalg.norm(q-truth)<1e-11*np.linalg.norm(truth)
    h=1e-6
    Ap,bp,*_=assemble(x+h*direction);Am,bm,*_=assemble(x-h*direction)
    fd=(Ap@(x+h*direction)-bp-Am@(x-h*direction)+bm)/(2*h)
    assert np.linalg.norm(J@direction-fd)/np.linalg.norm(fd)<2e-6

def test_quadratic_steady_newton_derivative():
    from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
    from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
    from numericalResearch.solvers.flowBoundary import Boundary
    from numericalResearch.execution import ExecutionSettings
    pts=np.array([[1.,0.],[2.,0.],[2.,1.],[1.,1.],[1.5,0.],[2.,.5],[1.5,1.],[1.,.5]])*.001
    sec=dict(points=pts,quads=np.array([[0,1,2,3,4,5,6,7]]),tri=np.empty((0,6),int),
        edges=np.array([[0,1,4],[1,2,5],[2,3,6],[3,0,7]]),tags=np.array(['pin','wire','duct','pin']),pitch=.05)
    m=QuadraticSweepMesh(sec,np.array([0.,.005,.01]))
    bc=dict(inlet=Boundary.inlet((0.,0.,.1)),outlet=Boundary.outlet(),pin=Boundary.noSlip(),wire=Boundary.noSlip(),duct=Boundary.noSlip())
    for mixed in (True,False):
        s=IncompressibleSolver(m,bc,settings=FlowSettings(skewConvection=True,gradDiv=.15,quadraticMixedPressure=mixed),execution=ExecutionSettings('csr'))
        rng=np.random.default_rng(1)
        u=rng.normal(size=(m.nodeCount,3))*.02;u[:,2]+=.1;p=rng.normal(size=m.nodeCount)*.01
        check(s,u,p)
        if mixed:
            f=s.fe
            def assemble(q, **kwargs):
                return s._momentum(q,np.zeros(f.W.shape),0.,q,0.,np.zeros_like(q),assembleOnly=True,**kwargs)
            base=assemble(u)
            full=assemble(u,convectionScale=1.)
            stokes=assemble(u,convectionScale=0.)
            half=assemble(u,convectionScale=.5)
            for a,b in zip(base[1:],full[1:]):
                np.testing.assert_array_equal(a,b)
            assert (base[0]!=full[0]).nnz==0
            zero=assemble(np.zeros_like(u),convectionScale=0.)
            assert (zero[0]!=stokes[0]).nnz==0
            for variant in (stokes,half):
                for a,b in zip(base[1:],variant[1:]):
                    np.testing.assert_array_equal(a,b)
            linear=(half[0]-.5*(stokes[0]+full[0])).tocoo()
            assert np.linalg.norm(linear.data)<1e-12*np.linalg.norm(full[0].data)
            assert np.linalg.norm((stokes[0]-full[0]).data)>1e-9*np.linalg.norm(full[0].data)

@pytest.mark.parametrize('matrix_free',[False,True,'analytic','balanced','signed','subspace'])
def test_quadratic_mass_shift_preserves_steady_boundary_values(matrix_free,monkeypatch,tmp_path):
    timings=tmp_path/'stages.jsonl'
    monkeypatch.setenv('B4_NEWTON_TIMINGS',str(timings))
    if matrix_free=='signed':
        import scipy.sparse.linalg as sla
        gmres=sla.gmres
        def reversed_gmres(*args,**kwargs):
            direction,info=gmres(*args,**kwargs)
            return -direction,info
        monkeypatch.setattr(sla,'gmres',reversed_gmres)
    if matrix_free: pytest.importorskip('pypardiso')
    from testQuadraticSweep import bareSection
    from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
    from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
    from numericalResearch.solvers.flowBoundary import Boundary
    from numericalResearch.solvers.steadyNewton import steadyNewton
    from numericalResearch.execution import ExecutionSettings

    mesh=QuadraticSweepMesh(bareSection(),[0.,.001,.002])
    bc={name:Boundary.noSlip() for name in ("pin","duct")}
    bc.update(inlet=Boundary.inlet((0.,0.,0.)),outlet=Boundary.outlet())
    s=IncompressibleSolver(mesh,bc,settings=FlowSettings(skewConvection=True,gradDiv=.15,quadraticMixedPressure=True),
        execution=ExecutionSettings("csr"))
    x=s.initial(pressure=lambda p,t:20.*(p[:,2]-.002))
    if matrix_free=='subspace':
        x=s.initial(velocity=lambda p,t: np.column_stack((7*p[:,0],33*p[:,1],115*p[:,2])),pressure=lambda p,t:20.*(p[:,2]-.002))
    out,diag=steadyNewton(s,x,maximumIterations=2,velocityRegularization=150. if matrix_free=='subspace' else 2000.,velocityMassShift=True,matrixFree=bool(matrix_free),matrixFreeAnalytic=matrix_free in ('analytic','balanced','signed','subspace'),matrixFreeBalanced=matrix_free=='balanced',modelStep=matrix_free in ('signed','subspace'),signedModelStep=matrix_free in ('signed','subspace'),meritSubspace=matrix_free=='subspace')
    assert 'initial-fixed-assembly-finish' in timings.read_text()
    assert diag['newtonRegularizationKind']=='mass'
    assert diag['newtonHistory'][0]['accepted'],diag
    if matrix_free=='signed':
        h=diag['newtonHistory'][0]
        assert -1<=h['step']<0 and h['trialMerit']<h['merit']
    if matrix_free=='subspace':
        h=diag['newtonHistory'][0]
        assert h['subspaceRank']==2 and 0<h['subspacePredictedResidualRatio']<1
        assert len(h['subspaceCoefficients'])==2
    if matrix_free=='balanced':
        h=diag['newtonHistory'][0]
        assert h['balancedInner'] and np.isfinite(h['originalScaledRelativeLinearResidual'])
        assert h['momentumLinearResidualNorm']>=0 and h['continuityLinearResidualNorm']>=0
    assert diag['newtonScaledResidual'] < diag['newtonHistory'][0]['merit']
    fixed,values=s.bc.fixed('velocity',0.)
    np.testing.assert_array_equal(out.velocity[fixed],values)

def test_legacy_steady_newton_derivative():
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks'/'meshConvergence004'))
    from run import build,setup
    from types import SimpleNamespace
    m=build('legacy',0,18,'wall_inlet_graded')
    a=SimpleNamespace(method='lu',pressure='ilu',assembly='csr',nonlinear_tol=2e-4,maxit=100,pseudo=0,cycles=4,restart=40,no_reuse=False,direct_fallback=False)
    s,*_=setup(m,a)
    rng=np.random.default_rng(2);u=rng.normal(size=(m.nodeCount,3))*.04;u[:,2]+=.5;p=rng.normal(size=m.nodeCount)*.01
    check(s,u,p)


@pytest.mark.parametrize('shift',[0.,150.])
def test_exact_ooc_single_step_mixed_q2(monkeypatch,tmp_path,shift):
    import json
    pytest.importorskip("pypardiso")
    from testQuadraticSweep import bareSection
    from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
    from numericalResearch.solvers.flowBoundary import Boundary
    from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
    from numericalResearch.solvers.steadyNewton import steadyNewton,_exactOocScreen,_exactOocNativeGate
    from numericalResearch.execution import ExecutionSettings
    mesh=QuadraticSweepMesh(bareSection(),[0.,.001,.002])
    bc={name:Boundary.noSlip() for name in ("pin","duct")}
    bc.update(inlet=Boundary.inlet((0.,0.,.02)),outlet=Boundary.outlet())
    solver=IncompressibleSolver(mesh,bc,settings=FlowSettings(skewConvection=True,gradDiv=.15,
        quadraticMixedPressure=True),execution=ExecutionSettings("csr"))
    rng=np.random.default_rng(16)
    initial=solver.initial(velocity=(0.,0.,.02))
    initial.velocity[:]+=rng.normal(scale=.001,size=initial.velocity.shape)
    scratch=tmp_path/"scratch";scratch.mkdir()
    timing=tmp_path/"stages.jsonl"
    for key,value in dict(B4_PROFILE_EXACT_J="assembled",B4_PROFILE_OOC="1",B4_OOC_SINGLE_STEP="1",
        B4_OOC_BASELINE_VELOCITY="1",B4_OOC_BASELINE_PRESSURE="1",B4_NEWTON_TIMINGS=str(timing),
        MKL_PARDISO_OOC_FILE_NAME=str(scratch/"factor"),MKL_PARDISO_OOC_MAX_CORE_SIZE="4096").items():
        monkeypatch.setenv(key,value)
    saves=[]
    if shift:monkeypatch.setenv("B4_OOC_TRUST_COMPARISON","1")
    state,summary=steadyNewton(solver,initial,maximumIterations=1,checkpoint=lambda *v:saves.append(v),
        velocityRegularization=shift,velocityMassShift=bool(shift))
    phases=[json.loads(v)["phase"] for v in timing.read_text().splitlines()]
    assert phases.index("profile-result")<phases.index("exact-ooc-factor-released")<phases.index("exact-ooc-step-result")
    h=summary["newtonHistory"][0]
    assert h["relativeShiftedScaledResidual"]<=solver.settings.linearTolerance
    assert h["directionShift"]==shift
    if shift:
        assert np.isfinite(h["relativeOriginalScaledResidual"])
        assert "exact-ooc-trust-native-baseline" in phases
    assert h["actionRelativeDifference"]<=1e-9
    assert bool(saves)==h["accepted"]
    if h["accepted"]:
        assert _exactOocNativeGate(h["nativeMap"],h["baselineNativeUpdates"],solver.settings.linearTolerance)
        assert phases.index("exact-ooc-factor-released")<phases.index("exact-ooc-native-map-start")
    ids,vals=solver.bc.fixed("velocity",0.)
    np.testing.assert_array_equal(state.velocity[ids],vals)
    assert not _exactOocScreen(1.,1.,.8,1.1,.5,True)
    assert not _exactOocScreen(1.,1.,.8,.9,.5,False)
    assert not _exactOocNativeGate(dict(mass={"passed":True},linearDefect=0.,
        updates={"velocity":.1,"pressure":.4}),dict(velocity=.2,pressure=.3),1e-9)
