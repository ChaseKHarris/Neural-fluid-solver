"""Linear six-node wedges between corresponding, planar XY triangles."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .mesh import PrismMesh
from .quality import prismQuality
from .topology import CellTopology, canonicalFaces

def prismTopology(cells):
    return CellTopology.fromCells(cells,'prism').summary()


def buildPrismMesh(geometry,section,points,z,minQuality,dynamicWallTags=False):
    n=section.nodeCount; nz=len(z)-1; tri=section.triangles
    cells=(np.concatenate((tri,tri+n),axis=1)[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,6)
    d=prismQuality(points,cells)
    if np.any(d['minimumDeterminant']<=0) or d['quality'].min()<minQuality: raise RuntimeError('Prism Jacobian/quality gate failed')
    # A validated triangle complex times an axial interval is conforming by
    # construction. Its boundary is exactly the swept boundary edges and ends.
    topo=section.faceTopology(); nc=topo.componentCount
    if nc!=1: raise RuntimeError('Prism mesh disconnected')
    a,b=topo.keys[topo.boundaryIds].T
    quad=np.column_stack((a,b,b+n,a+n)); sides=(quad[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,4)
    ends=np.column_stack((tri,tri[:,2])); bd=np.unique(canonicalFaces(np.vstack((sides,ends,ends+nz*n))),axis=0)
    tags={name:np.empty((0,4),int) for name in section.surfaceNames}; tags.update(inlet=np.empty((0,4),int),outlet=np.empty((0,4),int),crop=np.empty((0,4),int))
    for name in section.surfaceNames:
        a,b=section.surface(name).facets.T; quad=np.column_stack((a,b,b+n,a+n)); tags[name]=(quad[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,4)
    if dynamicWallTags:
        wall=np.vstack([tags[name] for name in section.surfaceNames]); _,owners=geometry.clearance(points[wall].mean(axis=1)); tags.update({name:wall[owners==name] for name in section.surfaceNames})
    from numericalResearch.geometry import Domain
    lo, hi = (geometry.bounds[2], geometry.bounds[5]) if isinstance(geometry, Domain) else (0., geometry.length)
    for k,name in ((0,'inlet' if z[0]==lo else 'crop'),(nz,'outlet' if z[-1]==hi else 'crop')):
        end=tri+k*n; tags[name]=np.vstack((tags[name],np.column_stack((end,end[:,2]))))
    if isinstance(geometry, Domain) and not len(tags['crop']):
        tags.pop('crop')
    assigned=np.vstack(list(tags.values())); keys=canonicalFaces(assigned)
    if len(keys)!=len(bd) or not np.array_equal(np.unique(keys,axis=0),bd): raise RuntimeError('Prism boundary partition mismatch')
    wall=np.vstack([tags[name] for name in section.surfaceNames]); residual,_=geometry.clearance(points[wall].mean(axis=1))
    ranges=[dict(zone,ranges=[dict(r,start=r['start']*nz,stop=r['stop']*nz) for r in zone['ranges']]) for zone in section.metrics['inflationZones']]
    metrics=dict(nodes=len(points),prisms=len(cells),boundaryFaces=len(bd),faceConnectedComponents=int(nc),minimumPrismQuality=float(d['quality'].min()),qualityP01=float(np.quantile(d['quality'],.01)),minimumScaledJacobian=float(d['scaledJacobian'].min()),minimumJacobian=float(d['minimumDeterminant'].min()),minimumVolume=float(d['measure'].min()),volume=float(d['measure'].sum()),wallCentroidResidualMax=float(np.abs(residual).max()),wallCentroidResidualRMS=float(np.sqrt(np.mean(residual**2))),inflationZones=ranges,coreElements=section.metrics['coreElements']*nz,sectionNodeCount=n,axialStations=len(z),sectionSpan=[float(z[0]),float(z[-1])],method='linear_prism_sweep',axialPlaneCoordinates=z.tolist())
    m=PrismMesh(points,cells,assigned,metrics); m.bindSurfaces(geometry.components,tags,approximate=True); return m
