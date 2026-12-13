"""Independent SPD matrix benchmark; not a fluid model."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg,splu,LinearOperator
from scipy.linalg import cho_factor,cho_solve
from time import perf_counter as now
from pathlib import Path
import csv,argparse
TOL=1e-8

def matrix(n):
    t=sp.diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csr')
    x=np.arange(1,n+1)/(n+1); X,Y=np.meshgrid(x,x,indexing='ij')
    return (sp.kronsum(t,t,format='csr')+sp.diags((1+3*np.sin(3*np.pi*X)**2*np.cos(2*np.pi*Y)**2).ravel()/(n+1)**2)).tocsr()

def interp(n):
    m=(n-1)//2; rows=[];cols=[];vals=[]
    for i in range(n):
        if i%2: rows.append(i);cols.append(i//2);vals.append(1.)
        else:
            for j in (i//2-1,i//2):
                if 0<=j<m: rows.append(i);cols.append(j);vals.append(.5)
    p=sp.csr_matrix((vals,(rows,cols)),shape=(n,m));return sp.kron(p,p,format='csr')

class MG:
    def __init__(self,A,n):
        self.levels=[]
        while n>7:
            p=interp(n);self.levels.append((A,p,.7/A.diagonal()));A=(p.T@A@p).tocsr();n=(n-1)//2
        self.coarse=splu(A.tocsc())
    def apply(self,b,l=0):
        if l==len(self.levels):return self.coarse.solve(b)
        A,p,d=self.levels[l];x=d*b;x+=d*(b-A@x)
        x+=p@self.apply(p.T@(b-A@x),l+1)
        for _ in range(2):x+=d*(b-A@x)
        return x

def samples(n,count,rng,shifted=False):
    x=np.arange(1,n+1)/(n+1);modes=np.array([np.sin(np.pi*k*x) for k in range(1,13)])
    pairs=[(i,j) for i in range(12 if shifted else 8) for j in range(12 if shifted else 8)]
    B=np.array([np.outer(modes[i],modes[j]).ravel() for i,j in pairs],dtype=np.float32).T
    scales=np.array([(1+i*i+j*j)**(-.8 if shifted else -1.2) for i,j in pairs],dtype=np.float32)
    z=B@(rng.normal(size=(len(pairs),count)).astype(np.float32)*scales[:,None]);z+=rng.normal(0,.003 if not shifted else .012,size=z.shape).astype(np.float32)
    return z

def basis(Z,r,rng):
    q=np.linalg.qr(Z@rng.normal(size=(Z.shape[1],min(r+12,Z.shape[1]))).astype(np.float32),mode='reduced')[0]
    u,_,_=np.linalg.svd(q.T@Z,full_matrices=False)
    return np.asarray(q@u[:,:r],dtype=np.float64)

class Warm:
    def __init__(self,A,P):
        self.P=P;H=P.T@(A@P)
        self.solve=splu(H.tocsc()).solve if sp.issparse(H) else (lambda b,cf=cho_factor(H):cho_solve(cf,b))
    def __call__(self,b):return self.P@self.solve(self.P.T@b)

def local_basis(Z,n,r,rng):
    rows=[];cols=[];vals=[];q=r//16;inds=np.arange(n*n).reshape(n,n)
    for i,ix in enumerate(np.array_split(np.arange(n),4)):
        for j,jx in enumerate(np.array_split(np.arange(n),4)):
            ids=inds[np.ix_(ix,jx)].ravel();u=basis(Z[ids],q,rng)
            rows.append(np.repeat(ids,q));cols.append(np.tile(np.arange(q)+(4*i+j)*q,len(ids)));vals.append(u.ravel())
    return sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(n*n,r))

def run(n,seed,cases,setup,ntest=6,repeats=2):
    rng=np.random.default_rng(seed);A=matrix(n);N=n*n;print('size',N,flush=True)
    start=now();Z=samples(n,256,rng);gen=now()-start
    start=now();mg=MG(A,n);mgtime=now()-start
    start=now();lu=splu(A.tocsc());lutime=now()-start
    d=1/A.diagonal();J=LinearOperator(A.shape,matvec=lambda b:d*b);M=LinearOperator(A.shape,matvec=mg.apply)
    v=rng.normal(size=N);w=rng.normal(size=N);mv=mg.apply(v);mw=mg.apply(w)
    sym=abs(v@mw-w@mv)/max(abs(v@mw),abs(w@mv),1e-15);assert sym<1e-9 and v@mv>0
    warms={};times={}
    for name,r in [('global128',128),('local128',128),('local512',512)]:
        start=now();P=basis(Z,r,rng) if name.startswith('global') else local_basis(Z,n,r,rng);warms[name]=Warm(A,P);times[name]=now()-start
    del Z
    setup.append(dict(N=N,seed=seed,training_vectors=256,training_generation_s=gen,mg_setup_s=mgtime,lu_setup_s=lutime,mg_symmetry_error=sym,**{k+'_setup_s':v for k,v in times.items()}))
    methods=[('Jacobi CG',J,None),('MG CG',M,None),('Sparse LU',None,None)]
    for name,warm in warms.items():methods += [(name+' + Jacobi CG',J,warm),(name+' + MG CG',M,warm)]
    for regime in ('in','shifted'):
        X=samples(n,ntest,rng,shifted=regime=='shifted').astype(np.float64)
        for k in range(X.shape[1]):
            x=X[:,k].copy();b=A@x;bn=np.linalg.norm(b)
            for idx in rng.permutation(len(methods)):
                name,pre,warm=methods[idx];elapsed=[];it=0
                for rep in range(repeats):
                    it=0
                    def cb(_):
                        nonlocal it;it+=1
                    start=now()
                    if name=='Sparse LU':y=lu.solve(b);info=0
                    else:
                        x0=warm(b) if warm else None;y,info=cg(A,b,x0=x0,M=pre,rtol=TOL,atol=0,callback=cb,maxiter=3000)
                    elapsed.append(now()-start)
                ini=np.linalg.norm(A@x0-b)/bn if warm else 1.
                res=np.linalg.norm(A@y-b)/bn;err=np.linalg.norm(y-x)/np.linalg.norm(x)
                cases.append(dict(N=N,seed=seed,regime=regime,case=k,method=name,iterations=it,time_ms=1000*np.median(elapsed),initial_residual=ini,residual=res,relative_error=err,info=info))
        print(regime,'done',flush=True)

def write(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--sizes',nargs='+',type=int,default=[63,127,255]);p.add_argument('--seeds',nargs='+',type=int,default=[19]);p.add_argument('--tests',type=int,default=6);p.add_argument('--repeats',type=int,default=2);a=p.parse_args();out=Path(__file__).parent;cases=[];setup=[]
    for n in a.sizes:
        for seed in a.seeds:
            run(n,seed,cases,setup,a.tests,a.repeats);write(out/'cases.csv',cases);write(out/'setup.csv',setup)
    groups={}
    for c in cases:groups.setdefault((c['N'],c['regime'],c['method']),[]).append(c)
    summary=[]
    for (N,regime,method),rows in sorted(groups.items()):
        t=np.median([r['time_ms'] for r in rows]);base=np.median([r['time_ms'] for r in groups[N,regime,'Jacobi CG']]);summary.append(dict(N=N,regime=regime,method=method,median_iterations=np.median([r['iterations'] for r in rows]),median_ms=t,speedup_vs_jacobi=base/t,max_residual=max(r['residual'] for r in rows),max_relative_error=max(r['relative_error'] for r in rows),passed=sum(r['info']==0 and r['residual']<=TOL*1.01 for r in rows),tests=len(rows)))
    write(out/'summary.csv',summary)
if __name__=='__main__':main()
