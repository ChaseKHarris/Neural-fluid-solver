"""Geometry-preserving local relocation against a frozen anisotropic metric.

Linear matching sweeps only. Optimize interior transverse vertices, keeping
all boundary and protected-core trajectories fixed. Final acceptance is by the
original sampled metric plus full-interval determinant and volume checks.
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize
from .cubicSweep import CubicSweep
from .sweptGeometryAudit import metricAudit

@dataclass(frozen=True)
class RelaxationResult:
    mapping: CubicSweep
    report: dict


def relaxSweep(mapping: CubicSweep, axes: np.ndarray, spacing: np.ndarray,
               movable: np.ndarray, threshold: float=.08, maxIterations: int=60,
               displacementFraction: float=.4, regularization: float=.005,
               optimizationMargin: float=.05) -> RelaxationResult:
    """Relocate only movable vertices of failing triangles and their neighbors.

    Uses a differentiable squared log-quality deficit at the same 15 samples
    per cell as metricAudit. Variables are bounded by local physical edge sizes.
    The core, wall and exterior triangles cannot move. Reject any final trial
    increasing total failures or lowering the global minimum metric quality.
    """
    if mapping.blend!=0 or not np.allclose(mapping.controls[:,1],(2*mapping.controls[:,0]+mapping.controls[:,3])/3,rtol=1e-12,atol=1e-14) or not np.allclose(mapping.controls[:,2],(mapping.controls[:,0]+2*mapping.controls[:,3])/3,rtol=1e-12,atol=1e-14):
        raise ValueError('Expected unprojected linear geometry')
    n,nz,nt=mapping.n,len(mapping.z)-1,len(mapping.tri)
    if not 0<threshold<=1 or maxIterations<1 or displacementFraction<=0 or regularization<0 or optimizationMargin<0:
        raise ValueError('Invalid optimization policy')
    movable=np.asarray(movable,dtype=bool).copy()
    if movable.shape!=(n,):raise ValueError('Expected one movable flag per transverse node')
    A=np.asarray(axes).reshape(nt,nz,3,3);S=np.asarray(spacing).reshape(nt,nz,3)
    if not np.all(np.isfinite(A)) or not np.all(np.isfinite(S)) or np.any(S<=0):raise ValueError('Invalid metric')
    tri=mapping.tri;p=mapping.points.reshape(nz+1,n,3);xy=p[:,:,:2].copy()
    edges=np.sort(np.concatenate([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]]),axis=1)
    edges,counts=np.unique(edges,axis=0,return_counts=True)
    if np.any(counts>2):raise ValueError('Nonmanifold mesh')
    movable[edges[counts==1].ravel()]=False
    old=metricAudit(mapping,A,S)['metric'];bad=(old<threshold).any(axis=1)
    active=np.zeros(n,bool);active[tri[bad].ravel()]=True;active &= movable
    ids=np.flatnonzero(active);affected=np.flatnonzero(np.any(active[tri],axis=1))
    baseline=mapping.determinantBounds()
    if baseline['uncertifiedCells']:raise ValueError('Uncertified input mesh')
    report=dict(movableColumns=len(ids),affectedTriangles=len(affected),failuresBefore=int((old<threshold).sum()),minimumBefore=float(old.min()))
    if not len(ids):
        return RelaxationResult(mapping,dict(report,failuresAfter=report['failuresBefore'],minimumAfter=report['minimumBefore'],accepted=False,iterations=0,volumeRelativeError=0.))
    # Normalize x/y variables by mean incident edge length at each plane.
    length=np.linalg.norm(xy[:,edges[:,0]]-xy[:,edges[:,1]],axis=2)
    scale=np.zeros((nz+1,n));degree=np.bincount(edges.ravel(),minlength=n)
    for k in range(nz+1):np.add.at(scale[k],edges.ravel(),np.repeat(length[k],2))
    scale=scale[:,ids]/degree[ids];scale=np.maximum(scale,1e-15)*displacementFraction
    ttri=tri[affected];i,k=np.indices((len(affected),nz));k=k.ravel();verts=ttri[i.ravel()]
    M=(A[affected].transpose(0,1,3,2)/S[affected,:,:,None]).reshape(-1,3,3)
    h=np.diff(mapping.z)[k];detM=np.linalg.det(M)
    if np.any(detM<=0):raise ValueError('Expected right-handed metric axes')
    target=min(1.,threshold*(1+optimizationMargin))
    # a and b represent the same equilateral reference used in metricAudit.
    wa=np.array([-1.,1.,0.]);wb=np.array([-1.,-1.,2.])/np.sqrt(3)
    def objective(v):
        U=v.reshape(nz+1,len(ids),2);qxy=xy.copy();qxy[:,ids]+=scale[:,:,None]*U
        lo=qxy[k[:,None],verts];hi=qxy[(k+1)[:,None],verts];dz=hi-lo
        f=regularization*np.sum(U*U);g=np.zeros_like(qxy)
        # A finite differentiable extension of log det outside the feasible set
        # avoids NaNs during line search; final certification is non-negotiable.
        for t in (0.,.25,.5,.75,1.):
            P=(1-t)*lo+t*hi;a=wa@P;b=wb@P
            cross=a[:,0]*b[:,1]-a[:,1]*b[:,0]
            # Positive reference-area floor in metric coordinates.
            d=detM*h*cross;floor=1e-8;safe=np.maximum(d,floor)
            logdet=np.log(safe)+np.minimum(d/floor-1,0)
            invdet=1/safe
            for j in range(3):
                J=np.zeros((len(k),3,3));J[:,:2,0]=a;J[:,:2,1]=b;J[:,:2,2]=dz[:,j];J[:,2,2]=h
                B=M@J;norm=np.maximum(np.sum(B*B,axis=(1,2)),1e-30)
                logq=np.log(3.)+(2/3)*logdet-np.log(norm)
                deficit=np.maximum(np.log(target)-logq,0)
                f+=np.sum(deficit**2)
                fac=-2*deficit
                gJ=-2*(M.transpose(0,2,1)@B)/norm[:,None,None]
                coeff=(2/3)*invdet*detM*h
                gJ[:,:2,0]+=coeff[:,None]*np.column_stack((b[:,1],-b[:,0]))
                gJ[:,:2,1]+=coeff[:,None]*np.column_stack((-a[:,1],a[:,0]))
                gp=fac[:,None,None]*(wa[None,:,None]*gJ[:,None,:2,0]+wb[None,:,None]*gJ[:,None,:2,1])
                gd=fac[:,None]*gJ[:,:2,2]
                gl=(1-t)*gp;gh=t*gp;gl[:,j]-=gd;gh[:,j]+=gd
                np.add.at(g,(k[:,None],verts),gl);np.add.at(g,((k+1)[:,None],verts),gh)
        return float(f),(g[:,ids]*scale[:,:,None]+2*regularization*U).ravel()
    initial=np.zeros((nz+1,len(ids),2));f0,_=objective(initial.ravel())
    opt=minimize(objective,initial.ravel(),method='L-BFGS-B',jac=True,bounds=[(-1,1)]*initial.size,
                 options=dict(maxiter=maxIterations,ftol=1e-9,maxls=30))
    best=mapping;bestq=old;bestcert=baseline;bestkey=(report['failuresBefore'],-report['minimumBefore']);fraction=0.
    for alpha in (1.,.75,.5,.25,.125,.0625):
        q=p.copy();q[:,ids,:2]+=alpha*scale[:,:,None]*opt.x.reshape(initial.shape)
        trial=CubicSweep(q.reshape(-1,3),mapping.cells,0.)
        cert=trial.determinantBounds()
        if cert['uncertifiedCells'] or abs(cert['volume']-baseline['volume'])>1e-11*baseline['volume']:continue
        quality=metricAudit(trial,A,S)['metric'];count=int((quality<threshold).sum());minimum=float(quality.min())
        if minimum+1e-12<report['minimumBefore'] or count>report['failuresBefore']:continue
        key=(count,-minimum)
        if key<bestkey:best,bestq,bestcert,bestkey,fraction=trial,quality,cert,key,alpha
    report.update(failuresAfter=int((bestq<threshold).sum()),minimumAfter=float(bestq.min()),accepted=bool(fraction),
                  fraction=fraction,iterations=int(opt.nit),objectiveBefore=f0,objectiveAfter=float(opt.fun),
                  optimizerSuccess=bool(opt.success),volumeRelativeError=abs(bestcert['volume']-baseline['volume'])/baseline['volume'],
                  bernsteinLowerBound=bestcert['bernsteinLowerBound'])
    return RelaxationResult(best,report)
