"""Interface-cut tetrahedra on a structured background for pin/wire/duct geometry.

The conforming interface is the zero of a piecewise-linear implicit field, not
an exact CAD surface. Optional background and post-cut local refinement,
interface snapping and pulling triangulation; sliver elimination is not guaranteed.
"""
from dataclasses import dataclass
from itertools import permutations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .sectionMesh import _edges
from .surfaces import SurfaceMesh
from numericalResearch.geometry.geometryIO import geometryFingerprint
from numericalResearch.geometry.secondary import secondaryFields

@dataclass
class TetMesh(SurfaceMesh):
    points: np.ndarray  # xyz, metres
    tetrahedra: np.ndarray  # positively oriented node indices
    boundaryFaces: np.ndarray
    metrics: dict
    @property
    def nodeCount(self): return len(self.points)
    def nodeCoordinates(self,ids): return self.points[ids]


def clearance(geometry,xyz):
    """Positive inside fluid, negative in solid; nearest constraint ID.
    Convex bridge uses normalized half-planes, not Euclidean corner distance.
    """
    xyz=np.asarray(xyz,float); xy=xyz[:,:2]; z=xyz[:,2]; duct=geometry.duct
    val=duct.size-(np.linalg.norm(xy,axis=1) if duct.normals is None else np.max(xy@duct.normals.T,axis=1))
    tags=np.full(len(xy),duct.name,dtype=f'U{max(len(c.name) for c in geometry.components)}')
    def update(v,name):
        take=v<val; val[take]=v[take]; tags[take]=name
    for pin in geometry.pins:
        local=xy-pin.center; update(np.linalg.norm(local,axis=1)-pin.radius,pin.name)
        w=pin.wire
        if w:
            a=w.handedness*2*np.pi*z/w.pitchLength
            c,s=np.cos(a),np.sin(a)
            # Rotate into the wire's z=0 section.
            u=np.column_stack((local[:,0]*c+local[:,1]*s,-local[:,0]*s+local[:,1]*c))+pin.center
            v=np.linalg.norm(u-w.center(pin,0),axis=1)-w.diameter/2
            b=w.bridge(pin,0)
            if b is not None:
                e=np.roll(b,-1,axis=0)-b; norm=np.linalg.norm(e,axis=1)
                direction=np.sign(np.sum(b[:,0]*np.roll(b[:,1],-1)-b[:,1]*np.roll(b[:,0],-1)))
                q=u[:,None,:]-b
                v=np.minimum(v,np.max(-direction*(e[:,0]*q[:,:,1]-e[:,1]*q[:,:,0])/norm,axis=1))
            update(v,w.name)
    for ids,v,name in secondaryFields(geometry,xyz):
        take=v<val[ids]; val[ids[take]]=v[take]; tags[ids[take]]=name
    return val,tags


def meshCutVolume(geometry,transverseSpacing,axialSpacing,zRange=None,xyBounds=None,maxGridCells=200_000,minQuality=0.,refinementIterations=0,refinementOptions=None,geometryRefinementIterations=0,wallSpacing=None,wallBand=1.,maxBackgroundTetrahedra=2_000_000,requireConnected=False,snapFraction=0.,snapMinVolumeRatio=.3,cutMethod="centroid",outerPadding=0.,backgroundSplitFraction=1.):
    """Conforming tetrahedra of sampled fluid implicit field, including named wall patches.
    spacing controls the background grid, not exact wall error. Crop for verification;
    reject poor quality using minQuality (0 disables). Must independently refine.
    """
    if not 0<=minQuality<=1 or cutMethod not in ('centroid','pulling'): raise ValueError('Invalid mesh quality controls')
    x0,y0,z0,x1,y1,z1=geometry.bounds; domain=geometry.bounds
    if outerPadding<0: raise ValueError('Invalid outer padding')
    if xyBounds is None:
        x0-=outerPadding*transverseSpacing; x1+=outerPadding*transverseSpacing
        y0-=outerPadding*transverseSpacing; y1+=outerPadding*transverseSpacing
    if xyBounds is not None:
        a,b,c,d=xyBounds
        if not x0<=a<c<=x1 or not y0<=b<d<=y1: raise ValueError('Invalid crop')
        x0,y0,x1,y1=a,b,c,d
    if zRange is not None:
        a,b=zRange
        if not z0<=a<b<=z1: raise ValueError('Invalid axial range')
        z0,z1=a,b
    x,y,z=_edges(x0,x1,transverseSpacing),_edges(y0,y1,transverseSpacing),_edges(z0,z1,axialSpacing)
    nx,ny,nz=len(x),len(y),len(z); nc=(nx-1)*(ny-1)*(nz-1)
    if nc>maxGridCells: raise MemoryError('3D background cell budget exceeded')
    Z,Y,X=np.meshgrid(z,y,x,indexing='ij'); p=np.column_stack((X.ravel(),Y.ravel(),Z.ravel()))
    eps=min(np.diff(x).min(),np.diff(y).min(),np.diff(z).min())*1e-8
    k,j,i=np.meshgrid(np.arange(nz-1),np.arange(ny-1),np.arange(nx-1),indexing='ij'); base=(k*nx*ny+j*nx+i).ravel()
    offsets=(1,nx,nx*ny); patterns=np.array([[0,offsets[a],offsets[a]+offsets[b],sum(offsets)] for a,b,c in permutations(range(3))]); t=(base[:,None,None]+patterns).reshape(-1,4)
    backgroundHistory=[]
    if geometryRefinementIterations:
        from .backgroundRefinement import refineBackground
        p,t,f,backgroundHistory=refineBackground(p,t,lambda points:clearance(geometry,points)[0],geometryRefinementIterations,wallSpacing if wallSpacing is not None else transverseSpacing/2,wallBand,maxBackgroundTetrahedra,backgroundSplitFraction)
    else: f,_=clearance(geometry,p)
    f=np.where(np.abs(f)<eps,np.where(f>=0,eps,-eps),f)
    from .interfaceQuality import snapInterface
    p,f,snapMetrics=snapInterface(p,t,f,(x0,y0,z0,x1,y1,z1),snapFraction,snapMinVolumeRatio)
    positive=(f[t]>0).any(axis=1); negative=(f[t]<0).any(axis=1)
    inside=t[positive&~negative]; mixed=t[positive&negative]
    new=[]; cache={}; cutNodes=set(np.flatnonzero(f==0)); out=[]; n0=len(p)
    def point(i): return p[i] if i<n0 else new[i-n0]
    def add(v): new.append(v); return n0+len(new)-1
    def cut(a,b):
        key=tuple(sorted((int(a),int(b))))
        if key not in cache:
            a,b=key; cache[key]=add(p[a]+f[a]/(f[a]-f[b])*(p[b]-p[a])); cutNodes.add(cache[key])
        return cache[key]
    def rank(i): return tuple(np.round(point(i),12))+(i,)
    def triangulate(poly):
        j=min(range(len(poly)),key=lambda i:rank(poly[i])); poly=poly[j:]+poly[:j]
        return [[poly[0],poly[i],poly[i+1]] for i in range(1,len(poly)-1)]
    faces=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
    for tet in mixed:
        polys=[]; interface=set(int(i) for i in tet if f[i]==0)
        for face in faces:
            ring=[int(tet[i]) for i in face]; poly=[]
            for a,b in zip(ring,ring[1:]+ring[:1]):
                if f[a]>=0: poly.append(a)
                if f[a]*f[b]<0: q=cut(a,b); poly.append(q); interface.add(q)
            if len(poly)>=3: polys.append(poly)
        ids=sorted(interface); pts=np.array([point(i) for i in ids]); c=pts.mean(axis=0)
        u=pts[0]-c; u/=np.linalg.norm(u); normal=np.cross(pts[1]-pts[0],pts[2]-pts[0]); normal/=np.linalg.norm(normal); v=np.cross(normal,u)
        order=np.argsort(np.arctan2((pts-c)@v,(pts-c)@u)); polys.append([ids[i] for i in order])
        allIds=sorted(set(i for poly in polys for i in poly))
        if cutMethod=='pulling':
            # A global vertex ordering gives a consistent triangulation of shared faces.
            anchor=min(allIds,key=rank)
            for poly in polys:
                if anchor not in poly: out.extend([anchor,*tr] for tr in triangulate(poly))
        else:
            center=add(np.mean([point(i) for i in allIds],axis=0))
            for poly in polys: out.extend([center,*tr] for tr in triangulate(poly))
    tet=np.vstack((inside,np.asarray(out,dtype=int).reshape(-1,4)))
    if not len(tet): raise RuntimeError('No resolved fluid tetrahedra')
    pp=np.vstack((p,np.asarray(new).reshape(-1,3))); used,inv=np.unique(tet,return_inverse=True); pp=pp[used]; tet=inv.reshape(-1,4)
    a,b,c,d=pp[tet].transpose(1,0,2); det=np.einsum('ij,ij->i',b-a,np.cross(c-a,d-a)); neg=det<0; tet[neg]=tet[neg][:,[1,0,2,3]]; vol=np.abs(det)/6
    edges2=sum(np.sum((pp[tet[:,i]]-pp[tet[:,j]])**2,axis=1) for i in range(4) for j in range(i)); quality=12*(3*vol)**(2/3)/edges2
    if np.any(vol<=0) or not np.isfinite(quality).all() or (not refinementIterations and quality.min()<minQuality): raise RuntimeError('Invalid tetrahedron or quality gate failed')
    raw=np.vstack([tet[:,face] for face in faces]); sortedFaces=np.sort(raw,axis=1); unique,first,fi,counts=np.unique(sortedFaces,axis=0,return_index=True,return_inverse=True,return_counts=True)
    if np.any(counts>2): raise RuntimeError('Nonmanifold tetrahedral mesh')
    boundary=unique[counts==1]; incident=np.tile(np.arange(len(tet)),4); order=np.argsort(fi); start=np.r_[0,np.cumsum(counts)[:-1]][counts==2]; l=incident[order[start]]; r=incident[order[start+1]]
    graph=coo_matrix((np.ones(len(l)),(l,r)),shape=(len(tet),len(tet))).tocsr(); components=connected_components(graph,directed=False,return_labels=False)
    tags=np.full(len(boundary),'',dtype=f'U{max(6,max(len(c.name) for c in geometry.components))}'); bv=pp[boundary]; tol=1e-13
    for ax,lo,hi in ((0,x0,x1),(1,y0,y1),(2,z0,z1)):
        for side,value in enumerate((lo,hi)):
            mask=np.all(np.abs(bv[:,:,ax]-value)<tol,axis=1)
            if ax==2: tag=('inlet' if side==0 else 'outlet') if abs(value-domain[ax+3*side])<tol else 'crop'
            else: tag='crop' if abs(value-domain[ax+3*side])>tol else geometry.duct.name
            tags[mask]=tag
    wall=tags==''; cutmask=np.isin(used,list(cutNodes))
    if not np.all(cutmask[boundary[wall]]): raise RuntimeError('Unexpected interior boundary; nonconforming cut')
    wallResidual,tags[wall]=clearance(geometry,bv[wall].mean(axis=1))
    metricsWall=dict(wallCentroidResidualMax=float(np.max(np.abs(wallResidual))) if len(wallResidual) else 0.,wallCentroidResidualRMS=float(np.sqrt(np.mean(wallResidual**2))) if len(wallResidual) else 0.)
    metrics=dict(nodes=len(pp),tetrahedra=len(tet),backgroundCells=nc,backgroundTetrahedra=len(t),backgroundRefinementHistory=backgroundHistory,cutBackgroundTetrahedra=len(mixed),volume=float(vol.sum()),minimumVolume=float(vol.min()),minimumTetQuality=float(quality.min()),qualityP01=float(np.quantile(quality,.01)),faceConnectedComponents=int(components),boundaryFaces=len(boundary),bodyFittedToLinearInterface=True,exactCurvedBoundary=False)
    metrics.update(snapMetrics,**metricsWall,cutMethod=cutMethod,snapFraction=snapFraction,outerPadding=outerPadding)
    m=TetMesh(pp,tet,boundary,metrics); m.geometryFingerprint=geometryFingerprint(geometry)
    names=[c.name for c in geometry.components]+['inlet','outlet','crop']; m.bindSurfaces(geometry.components,{n:boundary[tags==n] for n in names},approximate=True)
    if refinementIterations:
        from .refinement import refineMesh
        m=refineMesh(m,geometry,iterations=refinementIterations,minQuality=minQuality,**(refinementOptions or {}))
    if requireConnected and m.metrics["faceConnectedComponents"]!=1: raise RuntimeError("Fluid mesh is not face-connected")
    return m
