"""Wall-distance and scaled-Jacobian protected strip relocation.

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


def relaxProtectedStrips(mapping: CubicSweep, axes: np.ndarray, spacing: np.ndarray,
               movable: np.ndarray, threshold: float=.08, maxIterations: int=60,
               displacementFraction: float=.4, regularization: float=.005,
               optimizationMargin: float=.05, rings: tuple=(), normalFraction: float=.25,
               scaledTarget: float=.38, scaledWeight: float=1., scaledFloor: float=.30,
               heightBounds: tuple=(.7,1.35), axialSmoothness: float=0., ringSmoothness: float=0.) -> RelaxationResult:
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
    oldAudit=metricAudit(mapping,A,S);old=oldAudit['metric'];bad=(old<threshold).any(axis=1)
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
    # Bound normal and tangential motion separately using the nearest wall segment.
    def wallDistances(q,wall,rows):
        a=q[:,wall];b=np.roll(a,-1,axis=1);v=b-a
        u=q[:,rows,None,:]-a[:,None,:,:]
        t=np.clip(np.sum(u*v[:,None],axis=-1)/np.maximum(np.sum(v*v,axis=-1)[:,None],1e-30),0,1)
        d=u-t[...,None]*v[:,None];d2=np.sum(d*d,axis=-1)
        j=d2.argmin(axis=-1);vec=np.take_along_axis(d,j[...,None,None],axis=2)[:,:,0,:]
        return np.linalg.norm(vec,axis=-1),vec
    T=np.zeros((*scale.shape,2,2));T[:,:,0,0]=scale;T[:,:,1,1]=scale
    auditRows=[];nodeIndex=np.full(n,-1);nodeIndex[ids]=np.arange(len(ids))
    for ring in rings:
        for row in ring[1:3]:
            dist,vec=wallDistances(xy,ring[0],row);auditRows.append((ring[0],row,dist))
            chosen=nodeIndex[row]>=0;ix=nodeIndex[row[chosen]]
            normal=vec[:,chosen]/np.maximum(dist[:,chosen,None],1e-15)
            tangent=np.stack((-normal[...,1],normal[...,0]),axis=-1)
            T[...,0][:,ix,:]=normal*(normalFraction*dist[:,chosen])[...,None]
            T[...,1][:,ix,:]=tangent*scale[:,ix,None]
    # Couple adjacent movable columns and successive planes in design space.
    # The normal/tangential bases remain local to the original wall geometry.
    pairs=[]
    for ring in rings:
        for row in ring[1:-1]:
            i=nodeIndex[row];j=np.roll(i,-1);valid=(i>=0)&(j>=0)
            pairs.extend(zip(i[valid],j[valid]))
    pairs=np.asarray(pairs,dtype=int).reshape(-1,2)
    ttri=tri[affected];i,k=np.indices((len(affected),nz));k=k.ravel();verts=ttri[i.ravel()]
    M=(A[affected].transpose(0,1,3,2)/S[affected,:,:,None]).reshape(-1,3,3)
    h=np.diff(mapping.z)[k];detM=np.linalg.det(M)
    if np.any(detM<=0):raise ValueError('Expected right-handed metric axes')
    target=min(1.,threshold*(1+optimizationMargin))
    # a and b represent the same equilateral reference used in metricAudit.
    wa=np.array([-1.,1.,0.]);wb=np.array([-1.,-1.,2.])/np.sqrt(3)
    def objective(v):
        U=v.reshape(nz+1,len(ids),2);qxy=xy.copy();qxy[:,ids]+=np.einsum("knij,knj->kni",T,U)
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
                total=fac[:,None,None]*gJ
                if scaledWeight:
                    col2=np.maximum(np.sum(J*J,axis=1),1e-30)
                    logSJ=logdet-np.log(detM)-.5*np.log(col2).sum(axis=1)
                    sjDef=np.maximum(np.log(scaledTarget)-logSJ,0)
                    f+=scaledWeight*np.sum(sjDef**2)
                    gradSJ=-J/col2[:,None,:]
                    facSJ=invdet*detM*h
                    gradSJ[:,:2,0]+=facSJ[:,None]*np.column_stack((b[:,1],-b[:,0]))
                    gradSJ[:,:2,1]+=facSJ[:,None]*np.column_stack((-a[:,1],a[:,0]))
                    total+=(-2*scaledWeight*sjDef)[:,None,None]*gradSJ
                gp=wa[None,:,None]*total[:,None,:2,0]+wb[None,:,None]*total[:,None,:2,1]
                gd=total[:,:2,2]
                gl=(1-t)*gp;gh=t*gp;gl[:,j]-=gd;gh[:,j]+=gd
                np.add.at(g,(k[:,None],verts),gl);np.add.at(g,((k+1)[:,None],verts),gh)
        grad=np.einsum("knij,kni->knj",T,g[:,ids])+2*regularization*U
        if axialSmoothness:
            du=np.diff(U,axis=0);f+=axialSmoothness*np.sum(du*du)
            grad[:-1]-=2*axialSmoothness*du;grad[1:]+=2*axialSmoothness*du
        if ringSmoothness and len(pairs):
            i,j=pairs.T;du=U[:,j]-U[:,i];f+=ringSmoothness*np.sum(du*du)
            for k0 in range(nz+1):
                np.add.at(grad[k0],i,-2*ringSmoothness*du[k0]);np.add.at(grad[k0],j,2*ringSmoothness*du[k0])
        return float(f),grad.ravel()
    initial=np.zeros((nz+1,len(ids),2));f0,_=objective(initial.ravel())
    opt=minimize(objective,initial.ravel(),method='L-BFGS-B',jac=True,bounds=[(-1,1)]*initial.size,
                 options=dict(maxiter=maxIterations,ftol=1e-9,maxls=30))
    bestHeight=(1.,1.);bestSJ=float(oldAudit['scaledJacobian'].min());best=mapping;bestq=old;bestcert=baseline;bestkey=(report['failuresBefore'],-report['minimumBefore']);fraction=0.
    for alpha in (1.,.75,.5,.25,.125,.0625):
        q=p.copy();q[:,ids,:2]+=alpha*np.einsum("knij,knj->kni",T,opt.x.reshape(initial.shape))
        trial=CubicSweep(q.reshape(-1,3),mapping.cells,0.)
        cert=trial.determinantBounds()
        if cert['uncertifiedCells'] or abs(cert['volume']-baseline['volume'])>1e-11*baseline['volume']:continue
        ratios=[]
        for wall,row,dist in auditRows:
            d,_=wallDistances(q[:,:,:2],wall,row);ratios.extend((d/np.maximum(dist,1e-15)).ravel())
        bounds=(float(np.min(ratios)),float(np.max(ratios))) if ratios else (1.,1.)
        audit=metricAudit(trial,A,S);sj=float(audit['scaledJacobian'].min())
        if sj<scaledFloor or bounds[0]<heightBounds[0] or bounds[1]>heightBounds[1]:continue
        quality=audit['metric'];count=int((quality<threshold).sum());minimum=float(quality.min())
        if minimum+1e-12<report['minimumBefore'] or count>report['failuresBefore']:continue
        key=(count,-minimum)
        if key<bestkey:best,bestq,bestcert,bestkey,fraction=trial,quality,cert,key,alpha;bestHeight=bounds;bestSJ=sj
    report.update(failuresAfter=int((bestq<threshold).sum()),minimumAfter=float(bestq.min()),accepted=bool(fraction),
                  fraction=fraction,iterations=int(opt.nit),objectiveBefore=f0,objectiveAfter=float(opt.fun),
                  optimizerSuccess=bool(opt.success),volumeRelativeError=abs(bestcert['volume']-baseline['volume'])/baseline['volume'],
                  bernsteinLowerBound=bestcert['bernsteinLowerBound'],minScaledJacobian=bestSJ,wallDistanceRatio=bestHeight)
    return RelaxationResult(best,report)
