import numpy as np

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


def test_shift_only_velocity_and_fixed_point_unchanged():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.steadyNewton import _velocityShift
    A=csr_matrix([[2.,-1.,1.],[-1.,3.,1.],[1.,1.,0.]])
    D=_velocityShift(A,2,.5)
    np.testing.assert_allclose(D.toarray(),np.diag([1.,1.5,0.]))
    x=np.array([.2,-.1,.3]);b=A@x
    # At a root the shifted direction is exactly zero.
    np.testing.assert_allclose(np.linalg.solve((A+D).toarray(),(A+D)@x-(A@x-b)),x)
    np.testing.assert_allclose(D.toarray()[2,:],0.)


def test_scaled_cauchy_descent_and_constraints():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.steadyNewton import _scaledCauchyDirection
    A=csr_matrix([[4.,-1.,1.,0.],[-1.,3.,1.,.2],[1.,1.,0.,0.],[0.,.2,0.,2.]])
    free=np.array([True,True,True,False])
    scale=np.array([.25,1./3.,1.])
    residual=np.array([2.,-.4,.5,.0])
    p,gnorm=_scaledCauchyDirection(A,free,scale,residual)
    assert p[-1]==0. and gnorm>0
    assert np.linalg.norm(scale*(A@p+residual)[free])<np.linalg.norm(scale*residual[free])
    assert np.dot(scale*residual[free],scale*(A@p)[free])<0
    zero,g=_scaledCauchyDirection(A,free,scale,np.zeros(4))
    assert np.array_equal(zero,np.zeros(4)) and g==0.


def test_scaled_least_squares_descent_and_constraints():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.steadyNewton import _scaledLeastSquaresDirection
    A=csr_matrix([[4.,-1.,1.,0.],[-1.,3.,1.,.2],[1.,1.,0.,0.],[0.,.2,0.,2.]])
    free=np.array([True,True,True,False])
    scale=np.array([.25,1./3.,1.])
    r=np.array([2.,-.4,.5,0.])
    p,diag=_scaledLeastSquaresDirection(A,free,scale,r)
    assert p[-1]==0. and diag["directionalSlope"]<0.
    assert np.linalg.norm(scale*(A@p+r)[free])<np.linalg.norm(scale*r[free])
    assert diag["predictedRelativeResidual"]<1.
    zero,_=_scaledLeastSquaresDirection(A,free,scale,np.zeros(4))
    assert np.array_equal(zero,np.zeros(4))
