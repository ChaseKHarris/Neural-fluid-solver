"""Cell geometry quality diagnostics, without mesher or refinement state."""
import numpy as np
from .topology import adjacentMeasureRatio

def elementQuality(points,elements):
    """Signed measure, normalized mean ratio, edge aspect ratio and longest edge."""
    p=points[elements]; dim=points.shape[1]
    if dim==2:
        a,b,c=p.transpose(1,0,2); v=b-a; w=c-a; measure=(v[:,0]*w[:,1]-v[:,1]*w[:,0])/2
    else:
        a,b,c,d=p.transpose(1,0,2); measure=np.einsum('ij,ij->i',b-a,np.cross(c-a,d-a))/6
    lengths=np.stack([np.linalg.norm(p[:,i]-p[:,j],axis=1) for i in range(dim+1) for j in range(i)],axis=1)
    ss=np.sum(lengths**2,axis=1); m=np.maximum(measure,0)
    q=4*np.sqrt(3)*m/ss if dim==2 else 12*(3*m)**(2/3)/ss
    return dict(measure=measure,quality=q,aspect=lengths.max(axis=1)/np.maximum(lengths.min(axis=1),1e-300),size=lengths.max(axis=1))


def qualityDiagnostics(mesh):
    """Element quality and neighbor measure ratio from common mesh data."""
    if mesh.cellType=='prism': d=prismQuality(mesh.points,mesh.cells)
    elif mesh.cellType in ('triangle','tetrahedron'): d=elementQuality(mesh.points,mesh.cells)
    else: raise TypeError('Quality diagnostics not implemented for this cell type')
    t=mesh.faceTopology(); ids=t.internalIds
    d['sizeRatio']=adjacentMeasureRatio(d['measure'],t.owner[ids],t.neighbor[ids]); return d

def prismQuality(points,prisms):
    """Exact positivity/volume for planar wedges; sampled equilateral-reference mean ratio.

    Determinant is quadratic in axial natural coordinate and independent of
    transverse coordinates. Mean ratio is sampled at six corners and three
    mid-height corners, not a rigorous bound over the entire element.
    """
    if len(prisms)>100_000:
        blocks=[prismQuality(points,prisms[i:i+100_000]) for i in range(0,len(prisms),100_000)]
        return {key:np.concatenate([b[key] for b in blocks]) for key in blocks[0]}
    p=points[prisms]; lo,hi=p[:,:3],p[:,3:]; dz=hi[:,0,2]-lo[:,0,2]
    if not (np.all(lo[:,:,2]==lo[:,0,None,2]) and np.all(hi[:,:,2]==hi[:,0,None,2])): raise ValueError('Wedge end faces must be on common z planes')
    a=lo[:,1]-lo[:,0]; b=lo[:,2]-lo[:,0]; da=hi[:,1]-hi[:,0]-a; db=hi[:,2]-hi[:,0]-b
    cross=lambda x,y:x[:,0]*y[:,1]-x[:,1]*y[:,0]
    c=cross(a,b); d=cross(da,b)+cross(a,db); e=cross(da,db)
    t=np.clip(np.divide(-d,2*e,out=np.zeros_like(d),where=e!=0),0,1)
    minimum=dz*np.minimum(np.minimum(c,c+d+e),c+d*t+e*t*t)
    volume=dz*(c+d/2+e/3)/2
    q=np.ones(len(p)); sj=np.ones(len(p)); shift=hi-lo
    for t in (0.,.5,1.):
        u=a+t*da; v=b+t*db; w=(2*v-u)/np.sqrt(3); det=dz*(c+d*t+e*t*t)*2/np.sqrt(3)
        for k in range(3):
            z=shift[:,k]; norms=np.sum(u*u+w*w+z*z,axis=1)
            q=np.minimum(q,3*np.maximum(det,0)**(2/3)/np.maximum(norms,1e-300))
            sj=np.minimum(sj,det/np.maximum(np.linalg.norm(u,axis=1)*np.linalg.norm(w,axis=1)*np.linalg.norm(z,axis=1),1e-300))
    lengths=np.stack([np.linalg.norm(p[:,i]-p[:,j],axis=1) for i,j in ((0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5))],axis=1)
    return dict(measure=volume,minimumDeterminant=minimum,quality=q,scaledJacobian=sj,aspect=lengths.max(axis=1)/np.maximum(lengths.min(axis=1),1e-300),size=lengths.max(axis=1))


