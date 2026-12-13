"""Linear six-node wedges between corresponding, planar XY triangles."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .surfaces import SurfaceMesh
from .topology import CellTopology, canonicalFaces

@dataclass
class PrismMesh(SurfaceMesh):
    cellType = "prism"
    @property
    def cells(self): return self.prisms

    points: np.ndarray
    prisms: np.ndarray  # CCW lower triangle then corresponding upper triangle
    boundaryFaces: np.ndarray  # quads; triangular end faces repeat last node
    metrics: dict
    @property
    def nodeCount(self): return len(self.points)
    def nodeCoordinates(self,ids): return self.points[ids]


def prismQuality(points,prisms):
    """Exact positivity/volume for planar wedges; sampled equilateral-reference mean ratio.

    Determinant is quadratic in axial natural coordinate and independent of
    transverse coordinates. Mean ratio is sampled at six corners and three
    mid-height corners, not a rigorous bound over the entire element.
    """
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


def prismTopology(cells):
    return CellTopology.fromCells(cells,'prism').summary()


def buildPrismMesh(geometry,section,points,z,minQuality):
    from numericalResearch.geometry.fields import clearance
    n=section.nodeCount; nz=len(z)-1; tri=section.triangles
    cells=(np.concatenate((tri,tri+n),axis=1)[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,6)
    d=prismQuality(points,cells)
    if np.any(d['minimumDeterminant']<=0) or d['quality'].min()<minQuality: raise RuntimeError('Prism Jacobian/quality gate failed')
    bd,_,_,nc=prismTopology(cells)
    if nc!=1: raise RuntimeError('Prism mesh disconnected')
    tags={name:np.empty((0,4),int) for name in section.surfaceNames}; tags.update(inlet=np.empty((0,4),int),outlet=np.empty((0,4),int),crop=np.empty((0,4),int))
    for name in section.surfaceNames:
        a,b=section.surface(name).facets.T; quad=np.column_stack((a,b,b+n,a+n)); tags[name]=(quad[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,4)
    for k,name in ((0,'inlet' if z[0]==0 else 'crop'),(nz,'outlet' if z[-1]==geometry.length else 'crop')):
        end=tri+k*n; tags[name]=np.vstack((tags[name],np.column_stack((end,end[:,2]))))
    assigned=np.vstack(list(tags.values())); keys=canonicalFaces(assigned)
    if len(keys)!=len(bd) or not np.array_equal(np.unique(keys,axis=0),bd): raise RuntimeError('Prism boundary partition mismatch')
    wall=np.vstack([tags[name] for name in section.surfaceNames]); residual,_=clearance(geometry,points[wall].mean(axis=1))
    ranges=[dict(zone,ranges=[dict(r,start=r['start']*nz,stop=r['stop']*nz) for r in zone['ranges']]) for zone in section.metrics['inflationZones']]
    metrics=dict(nodes=len(points),prisms=len(cells),boundaryFaces=len(bd),faceConnectedComponents=int(nc),minimumPrismQuality=float(d['quality'].min()),qualityP01=float(np.quantile(d['quality'],.01)),minimumScaledJacobian=float(d['scaledJacobian'].min()),minimumJacobian=float(d['minimumDeterminant'].min()),minimumVolume=float(d['measure'].min()),volume=float(d['measure'].sum()),wallCentroidResidualMax=float(np.abs(residual).max()),wallCentroidResidualRMS=float(np.sqrt(np.mean(residual**2))),inflationZones=ranges,coreElements=section.metrics['coreElements']*nz,sectionNodeCount=n,axialStations=len(z),sectionSpan=[float(z[0]),float(z[-1])],method='linear_prism_sweep',axialPlaneCoordinates=z.tolist())
    m=PrismMesh(points,cells,assigned,metrics); m.bindSurfaces(geometry.components,tags,approximate=True); return m
