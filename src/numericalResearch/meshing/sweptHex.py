"""Trilinear Hex8 geometry and quadrature for planar, matching axial sweeps."""
from itertools import product
import numpy as np
from numpy.typing import NDArray

Array=NDArray[np.float64]
CORNERS=np.array([[0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.],
                  [0.,0.,1.],[1.,0.,1.],[1.,1.,1.],[0.,1.,1.]])


def hexShape(r: float,s: float,t: float) -> tuple[Array,Array]:
    x=np.array([r,s,t]); factors=np.where(CORNERS==1.,x,1-x)
    n=np.prod(factors,axis=1)
    g=np.stack([(2*CORNERS[:,j]-1)*np.prod(factors[:,[k for k in range(3) if k!=j]],axis=1)
                for j in range(3)],axis=1)
    return n,g


def hexRule():
    a=(1-1/np.sqrt(3))/2;b=1-a
    return [(*hexShape(*p),1/8) for p in product((a,b),repeat=3)]


def sweptHexQuality(points: Array,cells: NDArray[np.int64],axes: Array|None=None,
                    spacing: Array|None=None) -> dict:
    """Exact determinant minimum for planar ends; sampled shape diagnostics.

    XY Jacobian determinant is affine in r,s for fixed t and quadratic in t
    at each transverse corner. Thus four corner quadratics give the exact
    minimum of a trilinear planar-ended hex over the reference cube.
    """
    if not len(cells):
        return {k:np.empty(0) for k in ("minimumDeterminant","measure","quality","scaledJacobian","skewness","metricQuality")}
    if len(cells)>12000:
        parts=[sweptHexQuality(points,cells[i:i+12000],None if axes is None else axes[i:i+12000],
                               None if spacing is None else spacing[i:i+12000]) for i in range(0,len(cells),12000)]
        return {k:np.concatenate([d[k] for d in parts]) for k in parts[0]}
    p=points[cells];lo,hi=p[:,:4],p[:,4:]
    if not (np.all(lo[:,:,2]==lo[:,0,None,2]) and np.all(hi[:,:,2]==hi[:,0,None,2])):
        raise ValueError("Hex ends must lie on matching axial planes")
    dz=hi[:,0,2]-lo[:,0,2]
    if np.any(dz<=0):raise ValueError("Hex must sweep forward")
    minimum=np.full(len(p),np.inf);q=np.ones(len(p));sj=np.ones(len(p));skew=np.zeros(len(p));mq=np.ones(len(p));volume=np.zeros(len(p))
    for r,s in product((0.,1.),repeat=2):
        det=[]
        for t in (0.,.5,1.):
            _,g=hexShape(r,s,t)
            J=np.einsum("eai,aj->eij",p,g);d=np.linalg.det(J);det.append(d)
            norm=np.maximum(np.linalg.norm(J,axis=1),1e-300)
            q=np.minimum(q,3*np.maximum(d,0.)**(2/3)/np.maximum(np.sum(J*J,axis=(1,2)),1e-300))
            sj=np.minimum(sj,d/np.prod(norm,axis=1))
            unit=J/norm[:,None,:];cos=np.einsum("nki,nkj->nij",unit,unit)
            skew=np.maximum(skew,np.max(np.abs(cos-np.eye(3)),axis=(1,2)))
            if axes is not None:
                B=np.einsum("nji,njk->nik",axes,J)/spacing[:,:,None]
                mq=np.minimum(mq,3*np.maximum(np.linalg.det(B),0.)**(2/3)/np.maximum(np.sum(B*B,axis=(1,2)),1e-300))
        c,m,e=det;b=4*m-3*c-e;a=2*(c+e-2*m)
        t=np.clip(np.divide(-b,2*a,out=np.zeros_like(a),where=a!=0),0,1)
        minimum=np.minimum(minimum,np.minimum(np.minimum(c,e),np.where(a>0,c+b*t+a*t*t,np.minimum(c,e))))
    for _,g,w in hexRule():
        volume+=w*np.linalg.det(np.einsum("eai,aj->eij",p,g))
    return dict(minimumDeterminant=minimum,measure=volume,quality=q,scaledJacobian=sj,skewness=skew,metricQuality=mq if axes is not None else q.copy())
