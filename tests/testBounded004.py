import sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import gmres
from numericalResearch.solvers.extremumSUPG import solveExtremumLimited
from numericalResearch.solvers.axialSchwarz import AxialSchwarz
from numericalResearch.meshing import circularOffset
from numericalResearch.meshing.quadraticBasis import certifyT6,certifyQ8

def test_extremum_flux_correction():
    H=csr_matrix([[1.,-1.,0.],[-1.2,1.,.2],[-1.,-1.,2.]])
    q=np.array([0.,0.,1.])
    assert np.linalg.solve(H[1:,1:].toarray(),q[1:])[0]<0
    x,A,diagnostics=solveExtremumLimited(H,q,np.array([0]),1e-9)
    assert x.min()>=-1e-10 and diagnostics['extremumConverged']
    assert np.linalg.norm((A@x-q)[1:])<1e-8
    assert np.max(abs(np.asarray((A-H).sum(axis=0))))<1e-12
    assert np.max(abs(np.asarray((A-H).sum(axis=1))))<1e-12

def test_axial_incomplete_local_factor():
    n=60;A=diags([-np.ones(n-1),4*np.ones(n),-.5*np.ones(n-1)],[-1,0,1]).tocsr()
    b=np.arange(n,dtype=float)
    s=AxialSchwarz(A,np.arange(n)//3,blockPlanes=2,overlap=1,localDrop=1e-4,localFill=4)
    x,info=gmres(A,b,M=s.asPreconditioner(),rtol=1e-11)
    assert info==0 and np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-9

def test_actual_t1_core_midside_repair():
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks'/'meshConvergence004'))
    from run import wall_section
    from unittest.mock import patch
    with patch.object(circularOffset,'repairCoreMidsides',lambda p,*args:p):
        before=wall_section(1)
    after=wall_section(1)
    p0,p1=before['points'],after['points']
    assert np.min(certifyT6(p0,before['tri']))<=0
    assert np.min(certifyT6(p1,after['tri']))>0
    assert np.min(certifyQ8(p1,after['quads']))>0
    fixed=np.unique(np.r_[before['edges'].ravel(),before['tri'][:,:3].ravel(),before['quads'].ravel()])
    assert np.array_equal(p0[fixed],p1[fixed])
    assert all(np.array_equal(before[k],after[k]) for k in ('tri','quads','edges','tags'))
