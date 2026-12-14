"""Interface-cut tetrahedra on a structured background for pin/wire/duct geometry.

The conforming interface is the zero of a piecewise-linear implicit field, not
an exact CAD surface. Optional background and post-cut local refinement,
interface snapping and pulling triangulation; sliver elimination is not guaranteed.
"""
from itertools import permutations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .sectionMesh import _edges
from .mesh import TetMesh
from numericalResearch.geometry.geometryIO import geometryFingerprint

def meshCutVolume(geometry,transverseSpacing,axialSpacing,zRange=None,xyBounds=None,maxGridCells=200_000,minQuality=0.,refinementIterations=0,refinementOptions=None,geometryRefinementIterations=0,wallSpacing=None,wallBand=1.,maxBackgroundTetrahedra=2_000_000,requireConnected=False,snapFraction=0.,snapMinVolumeRatio=.3,cutMethod="centroid",outerPadding=0.,backgroundSplitFraction=1.,background=None,rankTransform=None,lockedNodes=None,pairedNodes=None,seamCanonicalIds=None):
    """Conforming tetrahedra of sampled fluid implicit field, including named wall patches.
    spacing controls the background grid, not exact wall error. Crop for verification;
    reject poor quality using minQuality (0 disables). Must independently refine.
    """
    if not 0<=minQuality<=1 or cutMethod not in ('centroid','pulling','quality'): raise ValueError('Invalid mesh quality controls')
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
    if background is None:
        x,y,z=_edges(x0,x1,transverseSpacing),_edges(y0,y1,transverseSpacing),_edges(z0,z1,axialSpacing)
        nx,ny,nz=len(x),len(y),len(z); nc=(nx-1)*(ny-1)*(nz-1)
        if nc>maxGridCells: raise MemoryError('3D background cell budget exceeded')
        Z,Y,X=np.meshgrid(z,y,x,indexing='ij'); p=np.column_stack((X.ravel(),Y.ravel(),Z.ravel()))
        eps=min(np.diff(x).min(),np.diff(y).min(),np.diff(z).min())*1e-8
        k,j,i=np.meshgrid(np.arange(nz-1),np.arange(ny-1),np.arange(nx-1),indexing='ij'); base=(k*nx*ny+j*nx+i).ravel()
        offsets=(1,nx,nx*ny); patterns=np.array([[0,offsets[a],offsets[a]+offsets[b],sum(offsets)] for a,b,c in permutations(range(3))]); t=(base[:,None,None]+patterns).reshape(-1,4)
    else:
        p,t,backgroundField=background
        p=np.asarray(p,float); t=np.asarray(t,int)
        nc=len(t)//3
        eps=min(transverseSpacing,axialSpacing)*1e-8
        if len(t)>maxBackgroundTetrahedra: raise MemoryError("Custom background budget exceeded")
        if geometryRefinementIterations: raise ValueError("Custom background refinement must preserve screw seams")
    backgroundHistory=[]
    if geometryRefinementIterations:
        from .backgroundRefinement import refineBackground
        p,t,f,backgroundHistory=refineBackground(p,t,lambda points:geometry.clearance(points)[0],geometryRefinementIterations,wallSpacing if wallSpacing is not None else transverseSpacing/2,wallBand,maxBackgroundTetrahedra,backgroundSplitFraction)
    else: f,_=geometry.clearance(p) if background is None else (np.asarray(backgroundField,float),None)
    f=np.where(np.abs(f)<eps,np.where(f>=0,eps,-eps),f)
    from .interfaceQuality import snapInterface
    p,f,snapMetrics=snapInterface(p,t,f,(x0,y0,z0,x1,y1,z1),snapFraction,snapMinVolumeRatio,lockedNodes=lockedNodes,pairedNodes=pairedNodes)
    positive=(f[t]>0).any(axis=1); negative=(f[t]<0).any(axis=1)
    inside=t[positive&~negative]; mixed=t[positive&negative]
    new=[]; cache={}; cutNodes=set(np.flatnonzero(f==0)); out=[]; n0=len(p)
    seamKeys={} if seamCanonicalIds is None else {int(k):(0,int(v),-1) for k,v in seamCanonicalIds.items()}
    def point(i): return p[i] if i<n0 else new[i-n0]
    def add(v): new.append(v); return n0+len(new)-1
    def cut(a,b):
        key=tuple(sorted((int(a),int(b))))
        if key not in cache:
            a,b=key; cache[key]=add(p[a]+f[a]/(f[a]-f[b])*(p[b]-p[a])); cutNodes.add(cache[key])
            if a in seamKeys and b in seamKeys and p[a,2]==p[b,2]:
                ka,kb=sorted((seamKeys[a][1],seamKeys[b][1]))
                seamKeys[cache[key]]=(1,ka,kb)
        return cache[key]
    def rank(i):
        x=point(i)
        return seamKeys[i] if i in seamKeys else (2,)+tuple(np.round(x if rankTransform is None else rankTransform(x),12))+(i,)
    def triShape(tri):
        x,y,z=np.array([point(i) for i in tri]); u=y-x; v=z-x
        return 2*np.sqrt(3)*np.linalg.norm(np.cross(u,v))/max(np.dot(u,u)+np.dot(v,v)+np.dot(u-v,u-v),1e-300)
    def triangulate(poly):
        j=min(range(len(poly)),key=lambda i:rank(poly[i])); poly=poly[j:]+poly[:j]
        fan=[[poly[0],poly[i],poly[i+1]] for i in range(1,len(poly)-1)]
        if cutMethod=='quality' and len(poly)==4:
            alt=[[poly[1],poly[2],poly[3]],[poly[1],poly[3],poly[0]]]
            if min(map(triShape,alt))>min(map(triShape,fan))+1e-12: return alt
        return fan
    def tetShapes(xyz):
        x,y,z,w=xyz.transpose(1,0,2)
        vol=np.abs(np.einsum('ij,ij->i',y-x,np.cross(z-x,w-x)))/6
        lengths=sum(np.sum((xyz[:,i]-xyz[:,j])**2,axis=1) for i in range(4) for j in range(i))
        return 12*(3*vol)**(2/3)/np.maximum(lengths,1e-300)
    def qualitySplit(polys,allIds):
        # Adjacent cut cells agree on their face diagonals. Find a compatible
        # vertex cone with the best worst quality, or use a central star.
        faces=[triangulate(poly) for poly in polys]
        best=None
        for anchor in allIds:
            if any(anchor in poly and any(anchor not in tr for tr in face) for poly,face in zip(polys,faces)): continue
            candidate=[[anchor,*tr] for poly,face in zip(polys,faces) if anchor not in poly for tr in face]
            if not candidate: continue
            q=tetShapes(np.array([[point(i) for i in tet] for tet in candidate]))
            score=float(q.min())
            if best is None or score>best[0]: best=(score,candidate)
        surface=np.array([[point(i) for i in tr] for face in faces for tr in face])
        verts=np.array([point(i) for i in allIds]); center=verts.mean(axis=0)
        xyz=np.concatenate((np.broadcast_to(center,(len(surface),1,3)),surface),axis=1)
        score=float(tetShapes(xyz).min())
        if best is not None and best[0]>=score: return best[1]
        idx=add(center)
        return [[idx,*tr] for face in faces for tr in face]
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
        if cutMethod=='quality':
            out.extend(qualitySplit(polys,allIds))
        elif cutMethod=='pulling':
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
    from .topology import simplexTopology
    boundary,_,_,components=simplexTopology(tet,len(pp))
    tags=np.full(len(boundary),'',dtype=f'U{max(6,max(len(c.name) for c in geometry.components))}'); bv=pp[boundary]; tol=1e-13
    for ax,lo,hi in ((0,x0,x1),(1,y0,y1),(2,z0,z1)):
        for side,value in enumerate((lo,hi)):
            mask=np.all(np.abs(bv[:,:,ax]-value)<tol,axis=1)
            if ax==2: tag=('inlet' if side==0 else 'outlet') if abs(value-domain[ax+3*side])<tol else 'crop'
            else: tag='crop' if abs(value-domain[ax+3*side])>tol else geometry.duct.name
            tags[mask]=tag
    wall=tags==''; cutmask=np.isin(used,list(cutNodes))
    if not np.all(cutmask[boundary[wall]]): raise RuntimeError('Unexpected interior boundary; nonconforming cut')
    wallResidual,tags[wall]=geometry.clearance(bv[wall].mean(axis=1))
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
