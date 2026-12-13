"""Independent manufactured steady Stokes test, unit cube, impermeable free-slip walls.
Not a Navier-Stokes, turbulence, heat-transfer or commercial solver."""
import csv, time, numpy as np
from scipy.fft import dctn,idctn,dst,idst,dct,idct
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import cg
from threadpoolctl import threadpool_limits
from pathlib import Path
OUT=Path(__file__).parent
NU=.1
MODES=[((1,1,1),(1,1,-2)),((2,1,3),(.3,-.6,0)),((1,3,2),(.4,.2,-.5))]
rng=np.random.default_rng(17)
PM=[(tuple(k), float(a)) for k,a in zip(rng.integers(1,7,(36,3)),rng.normal(size=36))]
PM=[(k,a/(sum(v*v for v in k)**1.4)) for k,a in PM]

def grid(n,axis=None):
    c=(np.arange(n)+.5)/n; f=np.arange(n+1)/n
    return np.meshgrid(*[f if i==axis else c for i in range(3)],indexing='ij',sparse=True)

def exact(n):
    p=np.zeros((n,)*3); xyz=grid(n)
    for k,a in PM:
        p+=a*np.prod(np.broadcast_arrays(*[np.cos(np.pi*k[j]*xyz[j]) for j in range(3)]),axis=0)
    u=[]; F=[]
    for i in range(3):
        xyz=grid(n,i); shape=tuple(n+1 if j==i else n for j in range(3)); ui=np.zeros(shape); fi=np.zeros(shape)
        for k,a in MODES:
            assert abs(np.dot(k,a))<1e-12
            fac=[(np.sin if j==i else np.cos)(np.pi*k[j]*xyz[j]) for j in range(3)]
            v=a[i]*fac[0]*fac[1]*fac[2]; ui+=v; fi+=NU*np.pi**2*sum(vv*vv for vv in k)*v
        for k,a in PM:
            fac=[(np.sin if j==i else np.cos)(np.pi*k[j]*xyz[j]) for j in range(3)]
            fi-=a*np.pi*k[i]*fac[0]*fac[1]*fac[2]
        sl=[slice(None)]*3; sl[i]=0; ui[tuple(sl)]=fi[tuple(sl)]=0; sl[i]=-1; ui[tuple(sl)]=fi[tuple(sl)]=0
        u.append(ui); F.append(fi)
    return p,u,F

def div(f,n): return sum(np.diff(v,axis=i)*n for i,v in enumerate(f))
def grad(p,n):
    out=[]
    for i in range(3):
        sh=list(p.shape); sh[i]+=1; q=np.zeros(sh); sl=[slice(None)]*3; sl[i]=slice(1,-1); q[tuple(sl)]=np.diff(p,axis=i)*n; out.append(q)
    return out

def lapmatrix(n):
    d=np.full(n,2.); d[[0,-1]]=1; K=diags([-np.ones(n-1),d,-np.ones(n-1)],[-1,0,1],format='csr')*n*n; I=eye(n,format='csr'); return kron(kron(K,I),I,format='csr')+kron(kron(I,K),I,format='csr')+kron(kron(I,I),K,format='csr')

def pressure_dct(b,n):
    lam=4*n*n*np.sin(np.pi*np.arange(n)/(2*n))**2; den=lam[:,None,None]+lam[None,:,None]+lam[None,None,:]; den[0,0,0]=1; bh=dctn(b,norm='ortho'); bh[0,0,0]=0; return idctn(bh/den,norm='ortho')

def velocity_solve(g,n):
    u=[]
    for i,v in enumerate(g):
        sl=[slice(None)]*3; sl[i]=slice(1,-1); q=v[tuple(sl)].copy(); den=0
        for j in range(3):
            k=np.arange(1,n) if j==i else np.arange(n); sh=[1]*3; sh[j]=len(k); den=den+(4*n*n*np.sin(np.pi*k/(2*n))**2).reshape(sh)
            q=(dst(q,type=1,axis=j,norm='ortho') if j==i else dct(q,type=2,axis=j,norm='ortho'))
        q/=NU*den
        for j in reversed(range(3)): q=(idst(q,type=1,axis=j,norm='ortho') if j==i else idct(q,type=2,axis=j,norm='ortho'))
        o=np.zeros_like(v); o[tuple(sl)]=q; u.append(o)
    return u

def norm(x): return np.linalg.norm(np.asarray(x).ravel())
def rel(x,y): return norm(x-y)/norm(y)
def vr(x,y): return np.sqrt(sum(norm(a-b)**2 for a,b in zip(x,y))/sum(norm(b)**2 for b in y))

def run(n):
    p0,u0,F=exact(n); b=-div(F,n); b-=b.mean(); A=lapmatrix(n); bb=b.ravel(); rows=[]
    for method in ('CG','DCT'):
        tt=[]; its=[]
        for rep in range(4):
            cnt=[0]; t=time.perf_counter()
            if method=='CG':
                def cb(x): cnt[0]+=1
                pp,info=cg(A,bb,rtol=1e-10,atol=0,maxiter=3000,callback=cb); assert info==0; p=pp.reshape(b.shape)
            else: p=pressure_dct(b,n)
            t1=time.perf_counter(); gp=grad(p,n); u=velocity_solve([a-c for a,c in zip(F,gp)],n); t2=time.perf_counter(); tt.append((t1-t,t2-t)); its.append(cnt[0])
        p-=p.mean(); p0-=p0.mean(); d=div(u,n)
        row=dict(n=n,cells=n**3,method=method,iterations=its[-1],pressure_ms=1000*np.median(np.array(tt)[1:,0]),total_ms=1000*np.median(np.array(tt)[1:,1]),residual=norm(A@p.ravel()-bb)/norm(bb),pressure_error=rel(p,p0),velocity_error=vr(u,u0),div_rms=norm(d)/np.sqrt(d.size),max_div=np.abs(d).max())
        rows.append(row); print(row,flush=True)
        if method=='CG': pc=p.copy(); uc=u
        else: assert rel(p,pc)<1e-8 and vr(u,uc)<1e-8
        assert row['residual']<2e-10 and row['div_rms']<1e-7
    return rows
if __name__=='__main__':
    with threadpool_limits(limits=1):
        rows=[]
        for n in (16,32,64): rows.extend(run(n))
        for m in ('CG','DCT'):
            r=[x for x in rows if x['method']==m]
            for a,b in zip(r,r[1:]):
                for key in ('pressure_error','velocity_error'): assert np.log2(a[key]/b[key])>1.7
        with open(OUT/'results.csv','w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
        print('All residual, divergence, agreement and convergence checks passed.')
