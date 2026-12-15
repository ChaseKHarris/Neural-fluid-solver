"""Independent physical and prescribed-metric prism diagnostics."""
import numpy as np
from numpy.typing import NDArray
from .quality import prismQuality

Array=NDArray[np.float64]


def metricPrismQuality(points: Array,cells: NDArray[np.int64],axes: Array,spacing: Array) -> dict:
    """Evaluate sampled wedge Jacobians in a prescribed SPD target metric.

    axes: orthonormal physical basis per cell (columns), spacing: desired
    physical lengths in those directions, independent of actual edge lengths.
    Physical Jacobian positivity remains the exact existing planar-wedge test.
    skewness is maximum absolute cosine of the equilateral-reference Jacobian
    columns; not Fluent's equiangular skewness.
    """
    if axes.shape!=(len(cells),3,3) or spacing.shape!=(len(cells),3) or np.any(spacing<=0):
        raise ValueError("Invalid cell target metric")
    if len(cells)>40000:
        blocks=[metricPrismQuality(points,cells[i:i+40000],axes[i:i+40000],spacing[i:i+40000]) for i in range(0,len(cells),40000)]
        return {k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    q=prismQuality(points,cells)
    p=points[cells];lo,hi=p[:,:3],p[:,3:]; shift=hi-lo
    mq=np.ones(len(p));skew=np.zeros(len(p));condition=np.zeros(len(p))
    for t in (0.,.5,1.):
        v=lo+t*shift; a=v[:,1]-v[:,0]; b=(2*(v[:,2]-v[:,0])-a)/np.sqrt(3)
        for k in range(3):
            J=np.stack((a,b,shift[:,k]),axis=-1)
            norms=np.maximum(np.linalg.norm(J,axis=1),1e-30)
            unit=J/norms[:,None,:]
            cos=np.einsum("nki,nkj->nij",unit,unit)
            skew=np.maximum(skew,np.max(np.abs(cos-np.eye(3)),axis=(1,2)))
            B=np.einsum("nji,njk->nik",axes,J)/spacing[:,:,None]
            det=np.linalg.det(B)
            mq=np.minimum(mq,3*np.maximum(det,0.)**(2/3)/np.maximum(np.sum(B*B,axis=(1,2)),1e-30))
            sv=np.linalg.svd(B,compute_uv=False)
            condition=np.maximum(condition,sv[:,0]/np.maximum(sv[:,-1],1e-30))
    q.update(metricQuality=mq,skewness=skew,metricCondition=condition)
    return q


def metricSummary(q: dict) -> dict:
    return {k:dict(min=float(v.min()),p01=float(np.quantile(v,.01)),
                   median=float(np.median(v)),p99=float(np.quantile(v,.99)),max=float(v.max()))
            for k,v in q.items()}


def sweptMetricBasis(normal: Array,sweep: Array) -> tuple[Array,Array,Array]:
    """3D orthonormal normal/tangent/sweep basis of a swept transverse contour.

    normal is a unit transverse normal. sweep=dx_perp/dz is prescribed by
    the geometric map, never fitted to actual element edges. The physical
    surface normal has axial component -normal.dot(sweep). Returns basis
    and projection factors for converting transverse and axial target sizes.
    """
    slope=np.sum(normal*sweep,axis=-1)
    n=np.column_stack((normal,-slope))
    nscale=np.linalg.norm(n,axis=1)
    n/=nscale[:,None]
    z=np.column_stack((sweep,np.ones(len(sweep))))
    zscale=np.linalg.norm(z,axis=1)
    z/=zscale[:,None]
    tangent=np.cross(z,n)
    return np.stack((n,tangent,z),axis=-1),nscale,zscale
