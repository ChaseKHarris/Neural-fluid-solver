import numpy as np
from scipy.sparse import eye
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh
from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
from numericalResearch.solvers.rotationalOrbit import RotationalOrbitReducer
from numericalResearch.execution import ExecutionSettings

def test_orbit_projection_and_sector_laplacian():
    args=(.00762,.01016,.0127,.01016,.01524,.0762)
    for sector in (False,True):
        mesh,_,_=steppedQuadraticMesh(*args,nr=3,nz=4,nt=8,sector=sector)
        f=QuadraticFlowElements(mesh,ExecutionSettings('csr'))
        r=RotationalOrbitReducer(mesh.points,f.pressureProlongation(),8,sector=sector)
        x=np.arange(r.momentum.shape[1],dtype=float)
        expected=r.momentum@x
        out=r.solve(eye(len(expected)),expected,np.empty(0,int),np.empty(0),1e-9,field='momentum')
        assert np.allclose(out,expected)
        assert np.allclose(f.ensureLaplacian(),np.trace(f.ensureHessian(),axis1=-2,axis2=-1),rtol=2e-5,atol=1e-4)
        assert bool(mesh.periodicSurfaceNames)==sector


def test_equilibrated_solve_preserves_original_equations():
    from scipy.sparse import csc_matrix
    from numericalResearch.solvers.rotationalOrbit import equilibratedSolve
    A=csc_matrix([[1e-10,2e-9,0],[5e-6,3,1],[0,2e4,3e7]])
    truth=np.array([3.,-2.,1.]);rhs=A@truth
    x=equilibratedSolve(A,rhs)
    assert np.allclose(x,truth,rtol=1e-12,atol=1e-12)
    assert np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs)<1e-12

def test_full_scalar_correction_is_not_an_orbit_projection():
    from scipy.sparse import csr_matrix,diags
    r=RotationalOrbitReducer.__new__(RotationalOrbitReducer)
    r.sector=False;r.tol=1e-9;r.reducedSolver=None;r.statistics={}
    r.scalar=csr_matrix([[1.,0.],[1.,0.],[0.,1.],[0.,1.]])
    A=diags([1.,1.+1e-5,3.,3.-1e-5],format='csr')
    b=np.array([2.,2.,9.,9.])
    x=r.solve(A,b,np.empty(0,int),np.empty(0),1e-9,field='temperature')
    assert np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-9
    assert abs(x[0]-x[1])>1e-6
    stats=r.statistics['temperature']['fullScalarDefectCorrection']
    assert stats['before']>1e-9 and stats['after']<1e-9
    assert stats['acceptedCorrections']>0 and stats['unrestricted']


def test_streamed_momentum_projection_matches_explicit_fixed_rows():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.rotationalOrbit import streamedMomentumProjection
    a=np.array([[5.,1.,.2,.4],[-1.,4.,2.,.3],[0.,3.,6.,.5],[.3,0.,2.,5.]])
    A=csr_matrix(a)
    Q=csr_matrix([[1.,0.,0.],[1.,2.,0.],[0.,1.,0.],[0.,0.,1.]])
    fixed=np.array([3]);values=np.array([.7])
    free=np.ones(4,bool);free[fixed]=False
    R0=Q[free][:,:2]
    projected,R,active=streamedMomentumProjection(A,Q,free,rows=2)
    np.testing.assert_array_equal(active,[0,1])
    np.testing.assert_allclose(projected.toarray(),(R0.T@A[free][:,free]@R0).toarray(),atol=1e-14,rtol=0)
    r=RotationalOrbitReducer.__new__(RotationalOrbitReducer)
    r.sector=False;r.tol=1e-9;r.reducedSolver=None;r.statistics={};r.momentum=Q
    expected=R@np.array([.8,-.21]);expected[fixed]=values
    for chunk in (None,2):
        r.statistics.clear()
        if chunk is not None:r.projectionRows=chunk
        out=r.solve(A,A@expected,fixed,values,1e-9,field='momentum')
        np.testing.assert_allclose(out,expected,atol=1e-12,rtol=0)
        stats=r.statistics['momentum']
        assert stats['streamedMomentum']
        assert stats['projectionRows']==(16384 if chunk is None else chunk)

def test_disk_backed_orbit_keeps_original_rows():
    from scipy.sparse import csr_matrix
    a=csr_matrix([[4.,1.,.2], [1.,4.,.2], [.5,.5,2.]])
    original=a.copy()
    r=RotationalOrbitReducer.__new__(RotationalOrbitReducer)
    r.sector=False;r.tol=1e-9;r.reducedSolver=None;r.statistics={}
    r.momentum=csr_matrix([[1.,0.],[1.,0.],[0.,1.]])
    r.spillFullMomentum=True;r.projectionRows=2
    expected=np.array([.7,.7,-.2]); b=a@expected
    solved=r.solve(a,b,np.empty(0,int),np.empty(0),1e-9,field='momentum')
    np.testing.assert_allclose(solved,expected,rtol=0.,atol=1e-14)
    for key in ('data','indices','indptr'):
        np.testing.assert_array_equal(getattr(a,key),getattr(original,key))
        assert isinstance(getattr(a,key),np.memmap)
        assert not getattr(a,key).flags.writeable
    assert r.statistics['momentum']['diskBackedFullCSRBytes']==sum(getattr(a,key).nbytes for key in ('data','indices','indptr'))
    assert r.statistics['momentum']['maximumStrictResidual']<1e-12

def test_defect_correction_continues_past_six_when_still_improving():
    from scipy.sparse import diags
    from numericalResearch.solvers.sparseDirect import fullDefectCorrection
    n=30
    A=diags([-np.ones(n-1),np.full(n,2.1),-np.ones(n-1)],[-1,0,1],format='csr')
    true=np.random.default_rng(72).standard_normal(n)
    b=A@true
    guess=true+1e-4*np.random.default_rng(12).standard_normal(n)
    target=1e-10*np.linalg.norm(b)
    # Short restart forces multiple accepted outer corrections.
    x,history=fullDefectCorrection(A,b,guess,target,maxCorrections=24,restart=2)
    assert len(history)>7 and history[6]>target
    assert all(a>b for a,b in zip(history,history[1:]))
    assert np.linalg.norm(A@x-b)<=target


def test_roundoff_diagnostic_retains_unscaled_equations():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.sparseDirect import residualRoundoffDiagnostic
    A=csr_matrix([[1.e16,1.,-1.e16],[0.,2.,0.],[1.,0.,2.]])
    x=np.ones(3);b=np.array([1.,2.,3.])
    before=A@x-b
    report=residualRoundoffDiagnostic(A,b,x,rows=1)
    np.testing.assert_array_equal(A@x-b,before)
    assert report['rawRelative']==np.linalg.norm(before)/np.linalg.norm(b)
    if report['precisionBits']>52:
        assert report['widerRelative']==0.
        assert report['accumulationDifferenceRelative']>0.


def test_all_angular_basis_solves_nonsymmetric_cartesian_rhs():
    from scipy.sparse import csr_matrix,block_diag
    from numericalResearch.solvers.allAngular import allAngularSolve
    sectors=5;m=2
    phi=2*np.pi*np.arange(sectors)/sectors
    rotations=[np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]]) for t in phi]
    Q=csr_matrix(np.vstack(rotations))
    H=block_diag(rotations,format='csr')
    blocks=[np.array([[5.,1.],[-.4,4.]]),np.array([[-.4,.1],[.2,-.3]])]
    C=np.zeros((m*sectors,m*sectors))
    for j in range(sectors):
        C[j*m:(j+1)*m,j*m:(j+1)*m]=blocks[0]
        k=(j+1)%sectors;C[j*m:(j+1)*m,k*m:(k+1)*m]=blocks[1]
    A=(H@csr_matrix(C)@H.T).tocsr()
    b=np.random.default_rng(12).standard_normal(m*sectors)
    x,stats=allAngularSolve(A,b,np.ones(len(b),bool),Q,np.repeat(np.arange(sectors),m),sectors)
    np.testing.assert_allclose(x,np.linalg.solve(A.toarray(),b),rtol=1e-12,atol=1e-12)
    assert stats['fourierModes']==sectors
    assert stats['fullFreeUnknowns']==len(b)
    assert np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-12


def testDualResidualPolishChecksBothOriginalNorms():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.sparseDirect import polishDualResidual, widerResidual
    import numpy as np
    A=csr_matrix([[3.,-1.,.5],[.25,4.,1.],[-.5,.25,2.]])
    b=np.array([1.,2.,3.])
    x,history=polishDualResidual(A,b,np.zeros(3),1e-11)
    assert max(history[-1])<1e-11
    assert all(max(y)<max(z) for z,y in zip(history,history[1:]))
    assert np.linalg.norm(A@x-b)<1e-11
    assert np.linalg.norm(widerResidual(A,b,x))<1e-11


def testPrecisionMatvecUsesActualExtendedState():
    from scipy.sparse import csr_matrix
    from numericalResearch.solvers.sparseDirect import precisionMatvec, widerResidual
    import numpy as np
    if np.finfo(np.longdouble).nmant<=np.finfo(float).nmant:return
    A=csr_matrix([[1e17,1.,-1e17],[1.,2.,3.]])
    x=np.ones(3,dtype=np.longdouble)
    b=np.array([1.,6.])
    assert np.linalg.norm(A@x.astype(float)-b)>0.5
    np.testing.assert_array_equal(precisionMatvec(A,x,rows=1),b)
    np.testing.assert_array_equal(widerResidual(A,b,x,rows=1),np.zeros(2))
