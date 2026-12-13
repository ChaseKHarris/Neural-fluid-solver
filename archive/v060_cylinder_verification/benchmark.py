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
    rng=np.random.default_rng(60); v=rng.normal(size=n)
    agreement=np.linalg.norm(A@v-apply(v))/np.linalg.norm(A@v); assert agreement<1e-13
    inv=1/diag.ravel(); M=LinearOperator((n,n),matvec=lambda x:inv*x,dtype=float)
    rows=[]; ref=None
    for name,mat,setup,storage in [('assembled',A,asetup,A.data.nbytes+A.indices.nbytes+A.indptr.nbytes),('matrix_free',op,mfsetup,diag.nbytes+rf.nbytes+ct.nbytes+cz.nbytes)]:
        times=[]
        for i in range(3):
            count=[0]
            def cb(x): count[0]+=1
            t=perf_counter(); sol,info=cg(mat,b.ravel(),M=M,rtol=RTOL,atol=0,maxiter=5000,callback=cb); times.append(perf_counter()-t)
        resid=np.linalg.norm(A@sol-b.ravel())/np.linalg.norm(b)
        err=np.sqrt(np.sum(rr*(sol.reshape(exact.shape)-exact)**2)/np.sum(rr*exact**2))
        if ref is None: ref=sol.copy()
        discrepancy=np.linalg.norm(ref-sol)/np.linalg.norm(ref)
        assert info==0 and resid<1.1*RTOL and discrepancy<1e-8
        rows.append(dict(nr=nr,nt=nt,nz=nz,cells=n,method=name,iterations=count[0],runtime_s=np.median(times),operator_setup_s=setup,operator_bytes=storage,relative_residual=resid,weighted_relative_error=err,operator_agreement=agreement,solution_agreement=discrepancy))
        print(rows[-1],flush=True)
    return rows

if __name__=='__main__':
    rows=[]
    for shape in [(8,16,32),(16,32,64),(24,48,96)]: rows.extend(problem(*shape))
    with open(Path(__file__).with_name('results.csv'),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
