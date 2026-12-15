"""Audit swept geometry with the unchanged source anisotropic metric."""
import numpy as np
from .cubicSweep import CubicSweep

def metricAudit(mapping: CubicSweep,axes: np.ndarray,spacing: np.ndarray) -> dict:
    nz=len(mapping.z)-1;nt=len(mapping.tri);A=axes.reshape(nt,nz,3,3);S=spacing.reshape(nt,nz,3)
    q=np.ones((nt,nz));sj=q.copy();sk=np.zeros_like(q);physical=q.copy()
    for k in range(nz):
        for t in (0.,.25,.5,.75,1.):
            p,d=mapping.evaluate(k,t);v=p[mapping.tri];dv=d[mapping.tri];a=v[:,1]-v[:,0];b=(2*(v[:,2]-v[:,0])-a)/np.sqrt(3)
            for j in range(3):
                J=np.stack((a,b,dv[:,j]),axis=-1);B=(A[:,k].transpose(0,2,1)@J)/S[:,k,:,None]
                det=np.linalg.det(J);norm=np.maximum(np.linalg.norm(J,axis=1),1e-30)
                q[:,k]=np.minimum(q[:,k],3*np.maximum(np.linalg.det(B),0)**(2/3)/np.maximum(np.sum(B*B,axis=(1,2)),1e-30))
                sj[:,k]=np.minimum(sj[:,k],det/np.prod(norm,axis=1));unit=J/norm[:,None,:]
                sk[:,k]=np.maximum(sk[:,k],np.max(np.abs(unit.transpose(0,2,1)@unit-np.eye(3)),axis=(1,2)))
                physical[:,k]=np.minimum(physical[:,k],3*np.maximum(det,0)**(2/3)/np.maximum(np.sum(J*J,axis=(1,2)),1e-30))
    return dict(metric=q,scaledJacobian=sj,skewness=sk,physical=physical)

def summarize(q: dict,tri: np.ndarray,rings: tuple) -> list:
    """L0 benchmark: two inflation and two transition strips, and core."""
    if any(len(ids)!=5 for ids in rings):raise ValueError('Audit expects four L0 ring strips')
    label=np.full(len(tri),4,int)
    for ids in rings:
        for j in range(len(ids)-1):label[np.all(np.isin(tri,ids[j:j+2]),axis=1)]=j
    return [dict(region=name,cells=int(q['metric'][label==i].size),minimumMetric=float(q['metric'][label==i].min()),
                 p01Metric=float(np.quantile(q['metric'][label==i],.01)),failures=int((q['metric'][label==i]<.08).sum()),
                 minimumPhysical=float(q['physical'][label==i].min()),minimumScaledJacobian=float(q['scaledJacobian'][label==i].min()),
                 maximumSkew=float(q['skewness'][label==i].max()))
            for i,name in enumerate(('Inflation 1','Inflation 2','Transition 1','Transition 2','Core'))]
