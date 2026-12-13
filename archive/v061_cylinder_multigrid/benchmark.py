"""Independent 3D scalar Poisson verification on a circular cylinder.
Not a CFD, pressure-correction, turbulence or heat-transfer model.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg, LinearOperator
from time import perf_counter
import csv
from pathlib import Path
L=20.; R=1.; RTOL=1e-10

def problem(nr,nt,nz):
    dr=R/nr; dt=2*np.pi/nt; dz=L/nz
    r=(np.arange(nr)+.5)*dr; th=(np.arange(nt)+.5)*dt; z=(np.arange(nz)+.5)*dz
    rr=r[:,None,None]; tt=th[None,:,None]; zz=z[None,None,:]
    exact=(1-rr**2)*(1+.25*rr*np.cos(tt))*np.sin(np.pi*zz/L)
    b=rr*((4+2*rr*np.cos(tt))*np.sin(np.pi*zz/L)+(np.pi/L)**2*exact)
    rf=np.arange(1,nr)*dr/dr**2; cr=R/dr**2
    ct=1/r/dt**2; cz=r/dz**2
    rd=np.r_[0,rf]+np.r_[rf,2*cr]
    zd=np.full(nz,2.); zd[[0,-1]]=3
    diag=(rd[:,None,None]+2*ct[:,None,None]+cz[:,None,None]*zd[None,None,:])*np.ones((1,nt,1))
    n=nr*nt*nz
    def apply(x):
        x=x.reshape(nr,nt,nz); y=diag*x
        y[:-1]-=rf[:,None,None]*x[1:]; y[1:]-=rf[:,None,None]*x[:-1]
        y-=ct[:,None,None]*(np.roll(x,1,axis=1)+np.roll(x,-1,axis=1))
        y[:,:,:-1]-=cz[:,None,None]*x[:,:,1:]; y[:,:,1:]-=cz[:,None,None]*x[:,:,:-1]
        return y.ravel()
    t=perf_counter(); op=LinearOperator((n,n),matvec=apply,dtype=float); mfsetup=perf_counter()-t
    t=perf_counter()
    Ar=sp.diags([-rf,rd,-rf],[-1,0,1],format='csr')
    At=sp.diags([-np.ones(nt-1),np.full(nt,2.),-np.ones(nt-1),[-1.],[-1.]],[-1,0,1,-(nt-1),nt-1],format='csr')
    Az=sp.diags([-np.ones(nz-1),zd,-np.ones(nz-1)],[-1,0,1],format='csr')
    It=sp.eye(nt,format='csr'); Iz=sp.eye(nz,format='csr')
    A=(sp.kron(Ar,sp.eye(nt*nz),format='csr')+sp.kron(sp.diags(ct),sp.kron(At,Iz,format='csr'),format='csr')+sp.kron(sp.diags(cz),sp.kron(It,Az,format='csr'),format='csr')).tocsr(); asetup=perf_counter()-t
    return A,b.ravel(),exact,rr

from scipy.sparse.linalg import splu

def transfer(n, periodic=False, left_zero=False,right_zero=False):
    m=n//2; x=(np.arange(n)+.5)/2-.5; lo=np.floor(x).astype(int); w=x-lo
    cols=np.column_stack((lo,lo+1)); vals=np.column_stack((1-w,w))
    if periodic: cols%=m
    else:
        if left_zero: vals[cols<0]*=-1
        if right_zero: vals[cols>=m]*=-1
        cols=np.clip(cols,0,m-1)
    P=sp.csr_matrix((vals.ravel(),(np.repeat(np.arange(n),2),cols.ravel())),shape=(n,m)); P.eliminate_zeros(); return P

def nbytes(A): return A.data.nbytes+A.indices.nbytes+A.indptr.nbytes
class MG:
    def __init__(self,A,shape):
        self.levels=[]; self.bytes=0; self.nnz=0; self.sizes=[A.shape[0]]
        while min(shape)>3 and all(n%2==0 for n in shape):
            nr,nt,nz=shape
            P=sp.kron(sp.kron(transfer(nr,right_zero=True),transfer(nt,periodic=True),format='csr'),transfer(nz,left_zero=True,right_zero=True),format='csr')
            PT=P.T.tocsr(); Ac=(PT@A@P).tocsr(); Ac.eliminate_zeros()
            d=A.diagonal(); bound=np.max(np.asarray(abs(A).sum(axis=1)).ravel()/d); D=(1.3/bound)/d
            self.levels.append((A,P,PT,D)); self.bytes+=nbytes(A)+nbytes(P)+nbytes(PT)+D.nbytes; self.nnz+=A.nnz
            A=Ac; shape=tuple(n//2 for n in shape); self.sizes.append(A.shape[0])
        self.bottom=splu(A.tocsc()); self.nnz+=A.nnz
        self.bytes+=nbytes(self.bottom.L)+nbytes(self.bottom.U)+self.bottom.perm_r.nbytes+self.bottom.perm_c.nbytes
    def cycle(self,b,k=0):
        if k==len(self.levels): return self.bottom.solve(b)
        A,P,PT,D=self.levels[k]; x=D*b; x+=D*(b-A@x)
        x+=P@self.cycle(PT@(b-A@x),k+1)
        for _ in range(2): x+=D*(b-A@x)
        return x

def run(shape):
    t=perf_counter(); A,b,exact,rr=problem(*shape); matrix_setup=perf_counter()-t
    n=A.shape[0]; rng=np.random.default_rng(61+n); v=rng.normal(size=n); u=rng.normal(size=n)
    t=perf_counter(); mg=MG(A,shape); mg_setup=perf_counter()-t
    M=LinearOperator(A.shape,matvec=mg.cycle,dtype=float)
    sym=abs(u@M.matvec(v)-v@M.matvec(u))/max(abs(u@M.matvec(v)),abs(v@M.matvec(u)),1e-30)
    assert sym<1e-9 and v@M.matvec(v)>0,(sym,shape)
    inv=1/A.diagonal(); J=LinearOperator(A.shape,matvec=lambda q: inv*q,dtype=float)
    setup=dict(cells=n,levels=';'.join(map(str,mg.sizes)),matrix_setup_ms=1000*matrix_setup,mg_additional_setup_ms=1000*mg_setup,matrix_bytes=nbytes(A),mg_stored_bytes=mg.bytes,operator_complexity=mg.nnz/A.nnz,preconditioner_symmetry_test=sym)
    print('SETUP',setup,flush=True); rows=[]
    for case,rhs,known in [('manufactured',b,None),('random_discrete',A@v,v)]:
        ref=known
        for name,pre in [('Jacobi CG',J),('Galerkin MG CG',M)]:
            times=[]
            for rep in range(4):
                it=[0]
                def cb(x):it[0]+=1
                t=perf_counter(); sol,info=cg(A,rhs,M=pre,rtol=RTOL,atol=0,maxiter=5000,callback=cb); times.append(perf_counter()-t)
                assert info==0,(shape,case,name,info)
            if ref is None:ref=sol.copy()
            resid=np.linalg.norm(A@sol-rhs)/np.linalg.norm(rhs); agreement=np.linalg.norm(sol-ref)/np.linalg.norm(ref)
            err=np.sqrt(np.sum(rr*(sol.reshape(exact.shape)-exact)**2)/np.sum(rr*exact**2)) if case=='manufactured' else ''
            assert resid<1.2*RTOL and agreement<1e-7,(shape,case,name,resid,agreement)
            row=dict(cells=n,case=case,method=name,iterations=it[0],runtime_ms=1000*np.median(times[1:]),relative_residual=resid,discrete_discrepancy=agreement,weighted_continuum_error=err)
            rows.append(row);print(row,flush=True)
    return rows,setup

def write(name,rows):
    with Path(__file__).with_name(name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader();w.writerows(rows)
if __name__=='__main__':
    rows=[]; setups=[]
    for shape in [(8,16,32),(16,32,64),(24,48,96)]:
        r,s=run(shape); rows+=r;setups.append(s);write('results.csv',rows);write('setup.csv',setups)
