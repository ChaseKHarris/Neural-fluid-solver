"""Conforming local simplex refinement and quality-aware interior smoothing."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .sectionMesh import SectionMesh
from .cutVolume import TetMesh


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


def _topology(e,n):
    dim=e.shape[1]-1; f=np.vstack([np.delete(e,j,axis=1) for j in range(dim+1)]); f=np.sort(f,axis=1)
    u,inv,count=np.unique(f,axis=0,return_inverse=True,return_counts=True)
    if np.any(count>2): raise RuntimeError('Nonmanifold mesh')
    ids=np.tile(np.arange(len(e)),dim+1); order=np.argsort(inv); start=np.r_[0,np.cumsum(count)[:-1]][count==2]; a=ids[order[start]]; b=ids[order[start+1]]
    graph=coo_matrix((np.ones(len(a)),(a,b)),shape=(len(e),len(e))).tocsr()
    return u[count==1],a,b,connected_components(graph,directed=False,return_labels=False)


def qualityDiagnostics(mesh):
    from .prisms import PrismMesh, prismQuality, prismTopology
    if isinstance(mesh,PrismMesh):
        d=prismQuality(mesh.points,mesh.prisms); _,a,b,_=prismTopology(mesh.prisms)
        ratio=np.ones(len(mesh.prisms)); r=np.maximum(d['measure'][a]/d['measure'][b],d['measure'][b]/d['measure'][a]); np.maximum.at(ratio,a,r); np.maximum.at(ratio,b,r); d['sizeRatio']=ratio
        return d
    if not isinstance(mesh,(SectionMesh,TetMesh)): raise TypeError("Quality diagnostics require a simplex mesh")
    e=mesh.triangles if isinstance(mesh,SectionMesh) else mesh.tetrahedra; d=elementQuality(mesh.points,e); _,a,b,_=_topology(e,len(mesh.points))
    ratio=np.ones(len(e)); r=np.maximum(d['measure'][a]/d['measure'][b],d['measure'][b]/d['measure'][a]); np.maximum.at(ratio,a,r); np.maximum.at(ratio,b,r); d['sizeRatio']=ratio
    return d


def refineMesh(mesh,geometry,iterations=2,targetQuality=.12,maxAspectRatio=8.,maxSizeRatio=12.,maxElementSize=np.inf,maxSplits=150,maxSmooth=1000,minEdge=1e-7,minQuality=0.,maxSplitFraction=1.):
    """Target low mean ratio, edge aspect, neighbor measure ratio and element size.

    Interior node moves accept only positive-measure patches with improved minimum
    quality. Disjoint longest-edge stars are bisected conformingly if their worst
    quality does not decrease. Boundary facets split with the same node IDs; the
    current piecewise-linear geometry is unchanged. No guarantee of target quality.
    """
    from numericalResearch.geometry.geometryIO import geometryFingerprint
    if mesh.metrics.get("inflationZones") or mesh.metrics.get("axialPlaneCoordinates"): raise ValueError("Layered mesh requires layer-preserving remeshing; ordinary refinement would invalidate layer ranges")
    if mesh.geometryFingerprint!=geometryFingerprint(geometry): raise ValueError("Geometry mismatch")
    if iterations<0 or not 0<=targetQuality<=1 or maxSplits<0 or maxSmooth<0 or minEdge<=0 or maxAspectRatio<1 or maxSizeRatio<1 or not 0<=maxSplitFraction<=1: raise ValueError('Invalid refinement settings')
    p=mesh.points.copy(); e=(mesh.triangles if isinstance(mesh,SectionMesh) else mesh.tetrahedra).copy(); tags={n:mesh.surface(n).facets.copy() for n in mesh.surfaceNames}; dim=p.shape[1]; hist=[]
    original=elementQuality(p,e)['measure'].sum()
    for it in range(iterations):
        parentCount=len(e); splitBudget=int(np.floor(maxSplitFraction*parentCount))
        d=elementQuality(p,e); bd,a,b,nc=_topology(e,len(p)); ratio=np.ones(len(e)); r=np.maximum(d['measure'][a]/d['measure'][b],d['measure'][b]/d['measure'][a]); np.maximum.at(ratio,a,r); np.maximum.at(ratio,b,r)
        bad=np.flatnonzero((d['quality']<targetQuality)|(d['aspect']>maxAspectRatio)|(ratio>maxSizeRatio)|(d['size']>maxElementSize)); bad=bad[np.argsort(d['quality'][bad])]
        incidence=coo_matrix((np.ones(e.size),(e.ravel(),np.repeat(np.arange(len(e)),dim+1))),shape=(len(p),len(e))).tocsr(); boundary=set(bd.ravel()); smooth=0
        for v in np.unique(e[bad])[:maxSmooth]:
            if v in boundary: continue
            star=incidence.indices[incidence.indptr[v]:incidence.indptr[v+1]]; neighbors=np.unique(e[star]); neighbors=neighbors[neighbors!=v]; before=elementQuality(p,e[star])['quality'].min(); old=p[v].copy(); p[v]=(old+p[neighbors].mean(axis=0))/2; after=elementQuality(p,e[star]);
            if after['measure'].min()>0 and after['quality'].min()>before+1e-10: smooth+=1
            else: p[v]=old
        blocked=set(); remove=set(); new=[]; append=[]; splits=[]
        for i in bad:
            if len(splits)>=maxSplits: break
            if i in blocked: continue
            cell=e[i]; pairs=[(a,b) for a in cell for b in cell if a<b]; a,b=max(pairs,key=lambda ab:np.linalg.norm(p[ab[0]]-p[ab[1]]))
            if np.linalg.norm(p[a]-p[b])<2*minEdge: continue
            star=np.intersect1d(incidence.indices[incidence.indptr[a]:incidence.indptr[a+1]],incidence.indices[incidence.indptr[b]:incidence.indptr[b+1]])
            if any(j in blocked for j in star) or len(remove)+len(star)>splitBudget: continue
            mid=(p[a]+p[b])/2; old=e[star]; local=np.concatenate((p[np.unique(old)],mid[None,:])); ids=np.unique(old); child=np.searchsorted(ids,old); v=len(ids); l=child.copy(); rr=child.copy(); l[child==np.searchsorted(ids,a)]=v; rr[child==np.searchsorted(ids,b)]=v; children=np.vstack((l,rr)); after=elementQuality(local,children); before=elementQuality(p,old)['quality'].min()
            if after['measure'].min()<=0 or after['quality'].min()+1e-12<before: continue
            j=len(p)+len(append); append.append(mid); mapping=np.r_[ids,j]; new.append(mapping[children]); remove.update(star); blocked.update(star); splits.append((a,b,j))
        if append:
            p=np.vstack((p,append)); keep=np.ones(len(e),bool); keep[list(remove)]=False; e=np.vstack((e[keep],*new))
            for a,b,j in splits:
                for name,f in tags.items():
                    hit=np.any(f==a,axis=1)&np.any(f==b,axis=1); l=f[hit].copy(); r=l.copy(); l[l==a]=j; r[r==b]=j; tags[name]=np.vstack((f[~hit],l,r))
        if len(e)!=parentCount+len(remove) or len(e)>2*parentCount: raise RuntimeError('One-bisection-per-parent invariant failed')
        after=elementQuality(p,e); hist.append(dict(iteration=it+1,targeted=int(len(bad)),smoothed=int(smooth),splitEdges=len(splits),parentsBefore=parentCount,bisectedParents=len(remove),maxChildrenPerParent=2 if remove else 1,elements=len(e),growthFactor=len(e)/parentCount,minimumQuality=float(after['quality'].min()),qualityP01=float(np.quantile(after['quality'],.01))))
        if not smooth and not splits: break
    d=elementQuality(p,e); bd,_,_,nc=_topology(e,len(p)); allf=np.concatenate(list(tags.values())) if tags else bd
    if d['measure'].min()<=0 or not np.isclose(d['measure'].sum(),original,rtol=1e-9,atol=1e-18) or not np.array_equal(np.unique(np.sort(allf,axis=1),axis=0),bd) or d['quality'].min()<minQuality: raise RuntimeError('Refined mesh failed quality or conformity check')
    metrics=dict(mesh.metrics,refinementHistory=hist,nodes=len(p),qualityP01=float(np.quantile(d['quality'],.01)),maximumEdgeAspect=float(d['aspect'].max()))
    if dim==2:
        metrics.update(triangles=len(e),boundaryEdges=len(bd),minimumTriangleQuality=float(d['quality'].min()),minimumTriangleArea=float(d['measure'].min()),connectedComponents=int(nc),meshArea=float(d['measure'].sum())); result=SectionMesh(mesh.coordinate,p,e,bd,metrics,mesh.axis)
    else:
        metrics.update(tetrahedra=len(e),boundaryFaces=len(bd),minimumTetQuality=float(d['quality'].min()),minimumVolume=float(d['measure'].min()),faceConnectedComponents=int(nc),volume=float(d['measure'].sum())); result=TetMesh(p,e,bd,metrics)
    if tags: result.bindSurfaces(geometry.components,tags,approximate=mesh._approximateSurfaces)
    result.geometryFingerprint=mesh.geometryFingerprint; return result
