"""Boundary-conforming triangular mesh via segment recovery and global Delaunay."""
import numpy as np
import shapely as sh
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .mesh import SectionMesh
from .sectionMesh import _edges
from .surfaces import bindSectionSurfaces
from numericalResearch.geometry.geometryIO import geometryFingerprint


def meshFittedSection(geometry,coordinate,spacing,chordTolerance=1e-5,maxGridCells=2_000_000,maxRecovery=12,minQuality=0.,axis="z",sampleSpacing=None,refinementIterations=0,refinementOptions=None,extraPoints=None,preserveBoundarySeeds=False,interiorPattern="cartesian",boundarySpacing=None,protectedPoints=None,gradingLevels=0,sizeGrowth=1.5):
    """Recover every polygon boundary segment, with optional minimum triangle quality gate.
    spacing targets interior points and maximum boundary segment length, not a guaranteed
    maximum edge length. A failed recovery raises rather than returning an invalid mesh.
    Numerical snapping and tiny near-collinear triangle removal use SI tolerances
    chosen for the current millimetre-to-metre bundle geometries.
    """
    if not 0<=minQuality<=1 or maxRecovery<0 or interiorPattern not in ("cartesian","triangular"): raise ValueError('Invalid mesh controls')
    from numericalResearch.geometry.planes import planePolygon
    from .planes import planeBoundaryOwners
    section=sh.set_precision(planePolygon(geometry,axis,coordinate,chordTolerance,spacing/2 if sampleSpacing is None else sampleSpacing,maxGridCells),1e-12)
    if not preserveBoundarySeeds: section=section.simplify(1e-9,preserve_topology=True)
    lo,bot,hi,top=section.bounds
    rings=[np.asarray(r.coords)[:-1] for p in sh.get_parts(section) for r in (p.exterior,*p.interiors)]
    points=[]; edges=[]
    for ring in rings:
        start=len(points)
        ends = np.roll(ring, -1, axis=0)
        targets = np.full(len(ring), spacing) if boundarySpacing is None else np.asarray(boundarySpacing((ring+ends)/2), float)
        if targets.shape != (len(ring),):
            raise ValueError('Boundary spacing must return one target per segment')
        for a, b, target in zip(ring, ends, targets):
            if not np.isfinite(target) or target <= 0:
                raise ValueError('Invalid boundary seed spacing')
            n=1 if preserveBoundarySeeds else max(1,int(np.ceil(np.linalg.norm(b-a)/target)))
            points.extend(a+(b-a)*t/n for t in range(n))
        stop=len(points); edges.extend(zip(range(start,stop),np.roll(np.arange(start,stop),-1)))
    p=np.asarray(points); boundary=np.asarray(edges,dtype=int)
    x,y=_edges(lo,hi,spacing),_edges(bot,top,spacing)
    if len(x)*len(y)>maxGridCells: raise MemoryError('2D grid budget exceeded')
    X,Y=np.meshgrid((x[:-1]+x[1:])/2,(y[:-1]+y[1:])/2); pts=np.column_stack((X.ravel(),Y.ravel()))
    if interiorPattern=="triangular":
        yy=np.arange(bot+spacing*np.sqrt(3)/4,top,spacing*np.sqrt(3)/2); xx=np.arange(lo+spacing/2,hi,spacing); X,Y=np.meshgrid(xx,yy); X[1::2]+=spacing/2; pts=np.column_stack((X.ravel(),Y.ravel()))
    mask=sh.contains_xy(section,pts[:,0],pts[:,1]); pts=pts[mask]
    pts=pts[sh.distance(sh.points(pts),section.boundary)>.25*spacing]
    pointSizes=np.full(len(pts),spacing)
    if gradingLevels:
        from .sizeField import gradedInteriorPoints
        pts,pointSizes=gradedInteriorPoints(section,p,boundary,spacing,gradingLevels,sizeGrowth,maxGridCells)
    from scipy.spatial import cKDTree
    fixed = np.empty((0,2)) if protectedPoints is None else np.round(np.asarray(protectedPoints,float).reshape(-1,2),12)
    if len(fixed):
        if not np.all(sh.contains_xy(section,fixed[:,0],fixed[:,1])) or len(np.unique(fixed,axis=0))!=len(fixed):
            raise ValueError('Protected inflation seeds must be unique and inside the fluid')
        if np.min(cKDTree(p).query(fixed)[0])<=1e-12:
            raise ValueError('Protected seed coincides with boundary seed')
        keep=cKDTree(fixed).query(pts)[0]>.35*pointSizes
        pts,pointSizes=pts[keep],pointSizes[keep]
    if extraPoints is not None:
        from scipy.spatial import cKDTree
        candidates=np.asarray(extraPoints,float).reshape(-1,2)
        accepted=[]; tree=cKDTree(np.vstack((p,fixed)))
        for point in candidates:
            if not sh.contains_xy(section,*point) or tree.query(point)[0]<.08*spacing: continue
            if accepted and np.min(np.linalg.norm(np.asarray(accepted)-point,axis=1))<.18*spacing: continue
            accepted.append(point)
        if accepted:
            extra=np.asarray(accepted); pts=pts[cKDTree(extra).query(pts)[0]>.35*spacing]; pts=np.vstack((pts,extra))
        acceptedCount=len(accepted)
    else: acceptedCount=0
    p=np.vstack((p,fixed,pts)); p=np.round(p,12)
    for step in range(maxRecovery+1):
        tri=Delaunay(p).simplices
        e=np.unique(np.sort(np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1),axis=0)
        lookup=set(map(tuple,e)); missing=np.array([tuple(sorted(a)) not in lookup for a in boundary])
        if not missing.any(): break
        if step==maxRecovery: raise RuntimeError('Boundary recovery exhausted')
        bad=boundary[missing]; mid=p[bad].mean(axis=1); ids=np.arange(len(p),len(p)+len(mid)); p=np.vstack((p,mid)); boundary=np.vstack((boundary[~missing],np.column_stack((bad[:,0],ids)),np.column_stack((ids,bad[:,1]))))
    mid=p[tri].mean(axis=1); tri=tri[sh.contains_xy(section,mid[:,0],mid[:,1])]
    a,b,c=p[tri].transpose(1,0,2); ar=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]); tri=tri[np.abs(ar)>(np.finfo(float).eps*max(np.ptp(p,axis=0))**2 if len(fixed) else 1e-13)]
    used,inv=np.unique(tri,return_inverse=True); p=p[used]; tri=inv.reshape(-1,3)
    a,b,c=p[tri].transpose(1,0,2); cross=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]); neg=cross<0; tri[neg]=tri[neg][:,[0,2,1]]
    areas=np.abs(cross)/2; q=4*np.sqrt(3)*areas/np.sum((a-b)**2+(b-c)**2+(c-a)**2,axis=1)
    e,count=np.unique(np.sort(np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1),axis=0,return_counts=True); bd=e[count==1]
    area=areas.sum(); perimeter=np.linalg.norm(p[bd[:,1]]-p[bd[:,0]],axis=1).sum(); ae=abs(area/section.area-1); pe=abs(perimeter/section.length-1)
    from .topology import simplexTopology
    _,_,_,nc=simplexTopology(tri,len(p))
    if np.any(count>2) or np.any(areas<=0) or ae>1e-8 or pe>1e-8 or (not refinementIterations and q.min()<minQuality): raise RuntimeError(f'Section topology/quality gate failed {ae=} {pe=} {q.min()=} {areas.min()=} {count.max()=}')
    metrics=dict(nodes=len(p),triangles=len(tri),boundaryEdges=len(bd),meshArea=float(area),polygonArea=section.area,relativeAreaError=float(ae),relativePerimeterError=float(pe),minimumTriangleArea=float(areas.min()),minimumTriangleQuality=float(q.min()),connectedComponents=int(nc),geometryComponents=len(sh.get_parts(section)),boundaryConforming=True,recoveryIterations=step,acceptedExtraSeeds=acceptedCount,gradingLevels=int(gradingLevels),sizeGrowth=float(sizeGrowth))
    mesh=SectionMesh(coordinate,p,tri,bd,metrics,axis); mesh.geometryFingerprint=geometryFingerprint(geometry)
    if axis=='z': bindSectionSurfaces(mesh,geometry,chordTolerance)
    else:
        tags=planeBoundaryOwners(geometry,mesh); names=[c.name for c in geometry.components]+['inlet','outlet']; mesh.bindSurfaces(geometry.components,{n:bd[tags==n] for n in names},approximate=True)
    if len(fixed):
        distance, ids=cKDTree(mesh.points).query(fixed)
        if np.max(distance)>1e-12: raise RuntimeError('Triangulation discarded a protected inflation seed')
        mesh.metrics['protectedNodeIds']=ids.tolist()
    if refinementIterations:
        from .refinement import refineMesh
        mesh=refineMesh(mesh,geometry,iterations=refinementIterations,minQuality=minQuality,**(refinementOptions or {}))
    return mesh


class PolygonCoreDomain:
    """Internal polygonal core domain for boundary-conforming section meshing."""
    def __init__(self,geometry,polygon):
        self.pins=geometry.pins; self.duct=geometry.duct; self.length=geometry.length; self.poly=polygon; self.bounds=geometry.bounds

    def section(self,z,chordTolerance): return self.poly
