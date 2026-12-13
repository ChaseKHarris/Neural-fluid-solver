"""Independent cubic Stokes pressure verification, not turbulent CFD or Fluent."""
import csv,time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.sparse.linalg import cg,LinearOperator
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
from stokes_reference import lapmatrix,pressure_dct,exact,div,grad,velocity_solve,rel,vr,norm
OUT=Path(__file__).parent

def interpolation(n):
    m=n//2; s=(np.arange(n)+.5)/2-.5; lo=np.floor(s).astype(int); w=s-lo
    p=csr_matrix((np.column_stack((1-w,w)).ravel(),(np.repeat(np.arange(n),2),np.column_stack((np.clip(lo,0,m-1),np.clip(lo+1,0,m-1))).ravel())),shape=(n,m)); p.eliminate_zeros()
    return kron(kron(p,p,format='csr'),p,format='csr')

class MG:
    def __init__(self,A,n):
        self.levels=[]; self.nnz=A.nnz
        while n>4:
            P=interpolation(n); R=P.T.tocsr(); self.levels.append((A,P,R,.65/A.diagonal()))
            A=(R@A@P).tocsr(); n//=2; self.nnz+=A.nnz
        w,V=eigh(A.toarray()); good=w>max(w)*1e-12; self.bottom=(V[:,good]/w[good])@V[:,good].T
    def cycle(self,b,l=0):
        if l==len(self.levels): return self.bottom@b
        A,P,R,D=self.levels[l]; x=D*b; x+=D*(b-A@x)
        x+=P@self.cycle(R@(b-A@x),l+1)
        for _ in range(2): x+=D*(b-A@x)
        return x
    def apply(self,b):
        x=self.cycle(b-b.mean()); return x-x.mean()

def run(n):
    t=time.perf_counter(); A=lapmatrix(n); assembly=time.perf_counter()-t
    t=time.perf_counter(); mg=MG(A,n); M=LinearOperator(A.shape,matvec=mg.apply,dtype=float); setup=time.perf_counter()-t
    diag=1/A.diagonal(); J=LinearOperator(A.shape,matvec=lambda b:diag*b,dtype=float)
    p0,u0,F=exact(n); b0=-div(F,n); b0-=b0.mean()
    rng=np.random.default_rng(120+n); pr=rng.normal(size=n**3); pr-=pr.mean(); br=(A@pr).reshape((n,)*3)
    rows=[]
    for case,b in [('manufactured_stokes',b0),('random_discrete_pressure',br)]:
        bb=b.ravel(); bb=bb-bb.mean(); b=bb.reshape(b.shape); ref=pressure_dct(b,n); nb=norm(bb)
        for method,pre in [('CG',None),('Jacobi CG',J),('Geometric MG CG',M),('DCT',None)]:
            times=[]; totals=[]
            for rep in range(4):
                count=[0]
                def cb(x): count[0]+=1
                t=time.perf_counter()
                if method=='DCT': p=pressure_dct(b,n)
                else:
                    x,info=cg(A,bb,M=pre,rtol=1e-10,atol=0,maxiter=4000,callback=cb); assert info==0,(n,case,method,info); p=x.reshape(b.shape)
                p-=p.mean(); t1=time.perf_counter()
                if case=='manufactured_stokes': u=velocity_solve([a-c for a,c in zip(F,grad(p,n))],n)
                t2=time.perf_counter(); times.append(t1-t); totals.append(t2-t)
            residual=norm(A@p.ravel()-bb)/nb; err=rel(p,ref); assert residual<2e-10 and err<1e-7,(n,case,method,residual,err)
            row=dict(n=n,cells=n**3,case=case,method=method,iterations=count[0],pressure_ms=1000*np.median(times[1:]),total_stokes_ms=1000*np.median(totals[1:]) if case=='manufactured_stokes' else '',residual=residual,discrete_pressure_error=err,continuum_pressure_error=rel(p,p0-p0.mean()) if case=='manufactured_stokes' else '',continuum_velocity_error=vr(u,u0) if case=='manufactured_stokes' else '',div_rms=norm(div(u,n))/np.sqrt(n**3) if case=='manufactured_stokes' else '')
            if case=='manufactured_stokes': assert row['div_rms']<1e-7
            rows.append(row); print(row,flush=True)
    return rows,dict(n=n,cells=n**3,matrix_ms=1000*assembly,mg_setup_ms=1000*setup,levels=len(mg.levels)+1,operator_complexity=mg.nnz/A.nnz)

def write(name,rows):
    with open(OUT/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
if __name__=='__main__':
    with threadpool_limits(limits=1):
        rows=[]; setups=[]
        for n in (16,32,64):
            r,s=run(n); rows+=r; setups.append(s); write('results.csv',rows); write('setup.csv',setups)
        print('All residual and discrete agreement checks passed.',flush=True)
