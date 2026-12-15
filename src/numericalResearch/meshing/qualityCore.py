"""Quality-directed Delaunay core with stationary, protected support polygons."""
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from scipy.spatial import Delaunay, cKDTree
from .quality import elementQuality
from .sizeField import gradedInteriorPoints


def qualityCore(duct, rings, size, ductSpacing, targetQuality, gradingLevels,
                sizeGrowth, maxPoints=100_000, maxPasses=20, targetField=None):
    """Clearance-aware boundary sampling, protected Delaunay edges and refinement.

    Support rings are fixed constraints: they must never acquire arbitrary
    additional angles from boundary recovery. The support design supplies
    clearance around their edge diametral disks. Interior point insertion
    avoids encroaching those disks. A valid but subtarget core is reported.
    """
    outlines=[Polygon(ring) for ring in rings]
    ringSize=min(np.linalg.norm(r-np.roll(r,1,axis=0),axis=1).min() for r in rings)
    # Grade duct spacing from the actual gap to neighboring support polygons.
    vertices=np.asarray(duct.exterior.coords)[:-1]
    outer=[]
    for a,b in zip(vertices,np.roll(vertices,-1,axis=0)):
        length=np.linalg.norm(b-a); direction=(b-a)/length; s=0.
        while s<length-1e-12:
            x=a+s*direction
            gap=min(poly.distance(sh.Point(x)) for poly in outlines)
            step=min(ductSpacing,.75*size,max(.45*ringSize,.70*gap))
            if length-s<1.5*step: step=length-s
            outer.append(x); s+=step
    outer=np.asarray(outer)
    section=Polygon(outer,rings)
    if not section.is_valid: raise ValueError("Invalid stationary core")
    loops=[outer,*rings]; points=np.vstack(loops); edges=[]; ids=[]; k=0
    for loop in loops:
        ind=np.arange(k,k+len(loop)); ids.append(ind)
        edges.extend(zip(ind,np.roll(ind,-1))); k+=len(loop)
    edges=np.asarray(edges,int); nBoundary=len(points)
    segmentMid=points[edges].mean(axis=1)
    radius=np.linalg.norm(points[edges[:,0]]-points[edges[:,1]],axis=1)/2
    midpointTree=cKDTree(segmentMid)
    def unencroached(x):
        x=np.asarray(x).reshape(-1,2)
        nearby=midpointTree.query_ball_point(x,radius.max()*(1+1e-9))
        return np.array([all(np.linalg.norm(xi-segmentMid[j])>radius[j]*(1+1e-9)
                             for j in js) for xi,js in zip(x,nearby)],bool)
    levels=min(6,max(gradingLevels,int(np.ceil(np.log2(size/ringSize)))+1,4))
    interior,_=gradedInteriorPoints(section,points,edges,size,levels,sizeGrowth,2_000_000,targetField=targetField)
    points=np.vstack((points,interior[unencroached(interior)]))
    required={tuple(e) for e in np.sort(edges,axis=1)}
    def triangulate(p):
        if len(p)>maxPoints: raise MemoryError("Stationary core point budget exceeded")
        tri=Delaunay(p).simplices.copy()
        tri=tri[sh.contains_xy(section,*p[tri].mean(axis=1).T)]
        q=elementQuality(p,tri); tri[q["measure"]<0]=tri[q["measure"]<0][:,[0,2,1]]
        allEdges,counts=np.unique(np.sort(np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1),return_counts=True,axis=0)
        if {tuple(e) for e in allEdges[counts==1]}!=required or counts.max()>2:
            raise RuntimeError("Stationary core lost a protected segment; reduce support radius")
        q=elementQuality(p,tri)
        if np.any(q["measure"]<=0) or not np.isclose(q["measure"].sum(),section.area,rtol=1e-9,atol=1e-18):
            raise RuntimeError("Invalid stationary core triangulation")
        return tri,q
    tri,q=triangulate(points); before=float(q["quality"].min())
    best=(points.copy(),tri.copy(),q)
    def score(q): return (-int(np.count_nonzero(q["quality"]<targetQuality)),float(q["quality"].min()))
    passes=0
    for passes in range(1,maxPasses+1):
        bad=np.flatnonzero(q["quality"]<targetQuality)
        if not len(bad): break
        bad=bad[np.argsort(q["quality"][bad])]
        a,b,c=points[tri[bad]].transpose(1,0,2); u=b-a; v=c-a
        det=u[:,0]*v[:,1]-u[:,1]*v[:,0]
        uu=np.sum(u*u,axis=1); vv=np.sum(v*v,axis=1)
        center=a+np.column_stack((uu*v[:,1]-vv*u[:,1],vv*u[:,0]-uu*v[:,0]))/(2*det[:,None])
        tree=cKDTree(points); added=[]
        for j,k in enumerate(bad[:1000]):
            vertices=points[tri[k]]
            lengths=np.linalg.norm(vertices-np.roll(vertices,1,axis=0),axis=1)
            local=lengths.min()
            for x in (center[j],vertices.mean(axis=0)):
                if not sh.contains_xy(section,*x) or not unencroached(x)[0]: continue
                if tree.query(x)[0]<.25*local: continue
                if added and np.linalg.norm(np.asarray(added)-x,axis=1).min()<.4*local: continue
                added.append(x); break
        if not added: break
        points=np.vstack((points,added)); tri,q=triangulate(points)
        if score(q)>score(best[2]): best=(points.copy(),tri.copy(),q)
    points,tri,q=best
    # Use fixed node IDs; every support node is incident to an actual core cell.
    if not np.array_equal(np.unique(tri),np.arange(len(points))):
        raise RuntimeError("Unused stationary core nodes")
    return points,tri,ids[1:],dict(initialQuality=before,minimumQuality=float(q["quality"].min()),
        targetQuality=float(targetQuality),targetMet=bool(q["quality"].min()>=targetQuality),
        refinementPasses=passes,boundaryNodes=nBoundary)
