"""Independent cubic Neumann Poisson pressure-equation benchmark. No turbulent CFD."""
import csv, time, argparse
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.sparse.linalg import LinearOperator,cg
from threadpoolctl import threadpool_limits
from numba import njit
from stokes_reference import lapmatrix,pressure_dct,exact,div,grad,velocity_solve,norm,rel,vr
OUT=Path(__file__).parent
@njit(cache=True)
def apply(x,n):
    y=np.empty_like(x)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                p=(i*n+j)*n+k; v=x[p]; s=0.
                if i>0: s+=v-x[p-n*n]
                if i<n-1: s+=v-x[p+n*n]
                if j>0: s+=v-x[p-n]
                if j<n-1: s+=v-x[p+n]
                if k>0: s+=v-x[p-1]
                if k<n-1: s+=v-x[p+1]
                y[p]=s*n*n
    return y

def interpolation(n):
    m=n//2; s=(np.arange(n)+.5)/2-.5; lo=np.floor(s).astype(int); w=s-lo
    p=csr_matrix((np.column_stack((1-w,w)).ravel(),(np.repeat(np.arange(n),2),np.column_stack((np.clip(lo,0,m-1),np.clip(lo+1,0,m-1))).ravel())),shape=(n,m)); p.eliminate_zeros()
    return kron(kron(p,p,format='csr'),p,format='csr')

def sparsebytes(a): return a.data.nbytes+a.indices.nbytes+a.indptr.nbytes
class MG:
    def __init__(self,n,mf):
        self.levels=[]; self.bytes=0; self.operator_bytes=0; self.mf=mf
        while n>4:
            d=np.full(n,2.); d[[0,-1]]=1
            D=(.7/(n*n*(d[:,None,None]+d[None,:,None]+d[None,None,:]))).ravel()
            P=interpolation(n); R=(P.T/8).tocsr()
            A=None if mf else lapmatrix(n)
            self.levels.append((n,A,P,R,D)); self.bytes+=sparsebytes(P)+sparsebytes(R)+D.nbytes
            if A is not None: self.operator_bytes+=sparsebytes(A)
            n//=2
        self.bytes+=self.operator_bytes; self.bottom=n
    def cycle(self,b,l=0):
        if l==len(self.levels): return pressure_dct(b.reshape((self.bottom,)*3),self.bottom).ravel()
        n,A,P,R,D=self.levels[l]
        op=(lambda x:apply(x,n)) if self.mf else (lambda x:A@x)
        x=D*b; x+=D*(b-op(x)); x+=P@self.cycle(R@(b-op(x)),l+1)
        for _ in range(2): x+=D*(b-op(x))
        return x
    def run(self,b):
        x=self.cycle(b-b.mean()); return x-x.mean()

def run(n,reps):
    models={}; setups=[]
    for mf in [False,True]:
        t=time.perf_counter(); mg=MG(n,mf); elapsed=time.perf_counter()-t
        name='Matrix-free stencil MG' if mf else 'Assembled stencil MG'
        models[name]=mg; setups.append(dict(n=n,cells=n**3,method=name,setup_ms=elapsed*1000,stored_operator_bytes=mg.operator_bytes,stored_hierarchy_bytes=mg.bytes))
    A=models['Assembled stencil MG'].levels[0][1]; rng=np.random.default_rng(123+n)
    x=rng.normal(size=n**3); assert rel(apply(x,n),A@x)<1e-14
    for l in range(len(models['Assembled stencil MG'].levels)):
        nn,AA,*_=models['Assembled stencil MG'].levels[l]; q=rng.normal(size=nn**3); assert rel(apply(q,nn),AA@q)<1e-14
    q=rng.normal(size=n**3); q-=q.mean(); assert rel(models['Matrix-free stencil MG'].run(q),models['Assembled stencil MG'].run(q))<1e-12
    p0,u0,F=exact(n); b=-div(F,n); b-=b.mean()
    x-=x.mean(); random_b=apply(x,n).reshape((n,)*3)
    rows=[]
    for case,rhs in [('manufactured_stokes',b),('random_discrete_pressure',random_b)]:
        rhs=rhs.ravel(); rhs=rhs-rhs.mean(); ref=pressure_dct(rhs.reshape((n,)*3),n).ravel(); nb=norm(rhs)
        for method in ['CG','Assembled stencil MG','Matrix-free stencil MG','DCT']:
            if method=='CG' and n>64: continue
            M=None; op=A
            if method in models:
                mg=models[method]; M=LinearOperator(A.shape,matvec=mg.run,dtype=float)
                if mg.mf: op=LinearOperator(A.shape,matvec=lambda x:apply(x,n),dtype=float)
            ts=[]
            for rep in range(reps+1):
                it=[0]
                def cb(_): it[0]+=1
                t=time.perf_counter()
                if method=='DCT': sol=pressure_dct(rhs.reshape((n,)*3),n).ravel()
                else:
                    sol,info=cg(op,rhs,M=M,rtol=1e-10,atol=0,maxiter=3000,callback=cb); assert info==0,(n,method,info)
                sol-=sol.mean(); ts.append(time.perf_counter()-t)
            residual=norm(A@sol-rhs)/nb; err=rel(sol,ref)
            assert residual<2e-10 and err<1e-7,(n,method,residual,err)
            row=dict(n=n,cells=n**3,case=case,method=method,iterations=it[0],median_ms=1000*np.median(ts[1:]),residual=residual,discrete_error=err,velocity_error='',div_rms='')
            if case=='manufactured_stokes':
                u=velocity_solve([a-c for a,c in zip(F,grad(sol.reshape((n,)*3),n))],n); row['velocity_error']=vr(u,u0); row['div_rms']=norm(div(u,n))/np.sqrt(n**3); assert row['div_rms']<1e-7
            rows.append(row); print(row,flush=True)
    return rows,setups

def write(file,rows):
    with (OUT/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--sizes',nargs='+',type=int,default=[16,32,64]); parser.add_argument('--reps',type=int,default=3); args=parser.parse_args()
    assert all(n>=8 and n&(n-1)==0 for n in args.sizes) and args.reps>0
    with threadpool_limits(limits=1):
        apply(np.zeros(8),2)
        rows=[]; setups=[]
        for n in args.sizes:
            r,s=run(n,args.reps); rows+=r; setups+=s; write('results.csv',rows); write('setup.csv',setups)
