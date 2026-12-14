"""Conforming local simplex refinement and quality-aware interior smoothing."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .mesh import SectionMesh,TetMesh
from .quality import elementQuality
from .topology import simplexTopology, adjacentMeasureRatio


def refineMesh(mesh,geometry,iterations=2,targetQuality=.12,maxAspectRatio=8.,maxSizeRatio=12.,maxElementSize=np.inf,maxSplits=150,maxSmooth=1000,minEdge=1e-7,minQuality=0.,maxSplitFraction=1.,maxFlips=0,maxCollapses=100):
    """Target low mean ratio, edge aspect, neighbor measure ratio and element size.

    Interior node moves accept only positive-measure patches with improved minimum
    quality. Disjoint edge stars are bisected conformingly if their worst quality does
    not decrease. Triangular candidates compete on shape and adjacent-area
    grading; smoothing uses backtracking, and coarse cells are prioritized. Boundary facets split with the same node IDs; the
    current piecewise-linear geometry is unchanged. No guarantee of target quality.
    """
    from numericalResearch.geometry.geometryIO import geometryFingerprint
    if mesh.metrics.get("inflationZones") or mesh.metrics.get("axialPlaneCoordinates"): raise ValueError("Layered mesh requires layer-preserving remeshing; ordinary refinement would invalidate layer ranges")
    if mesh.geometryFingerprint!=geometryFingerprint(geometry): raise ValueError("Geometry mismatch")
    if iterations<0 or not 0<=targetQuality<=1 or maxSplits<0 or maxSmooth<0 or maxFlips<0 or maxCollapses<0 or minEdge<=0 or maxAspectRatio<1 or maxSizeRatio<1 or not 0<=maxSplitFraction<=1: raise ValueError('Invalid refinement settings')
    p=mesh.points.copy(); e=(mesh.triangles if isinstance(mesh,SectionMesh) else mesh.tetrahedra).copy(); tags={n:mesh.surface(n).facets.copy() for n in mesh.surfaceNames}; dim=p.shape[1]; hist=[]
    original=elementQuality(p,e)['measure'].sum()
    protected=set(mesh.metrics.get('protectedNodeIds',[]))
    for it in range(iterations):
        collapses=0
        if dim==2 and maxCollapses and np.isfinite(maxElementSize):
            from .coarsening import collapseTriangleEdges
            boundaryNodes=np.unique(simplexTopology(e,len(p))[0])
            e,collapses=collapseTriangleEdges(p,e,set(boundaryNodes)|protected,maxElementSize,maxCollapses,maxSizeRatio)
        flips=0
        if dim==2 and maxFlips:
            from .triangleOptimization import improveTriangleEdges
            e,flips=improveTriangleEdges(p,e,targetQuality,maxFlips)
        parentCount=len(e); splitBudget=int(np.floor(maxSplitFraction*parentCount))
        d=elementQuality(p,e); bd,a,b,nc=simplexTopology(e,len(p))
        ratio=adjacentMeasureRatio(d['measure'],a,b)
        # A size discontinuity marks the coarse side, not the already fine side.
        coarseRatio=np.ones(len(e))
        np.maximum.at(coarseRatio,a,d['measure'][a]/d['measure'][b])
        np.maximum.at(coarseRatio,b,d['measure'][b]/d['measure'][a])
        severity=np.maximum.reduce((
            targetQuality/np.maximum(d['quality'],1e-30),
            d['aspect']/maxAspectRatio, coarseRatio/maxSizeRatio,
            d['size']/maxElementSize,
        ))
        bad=np.flatnonzero(severity>1.)
        bad=bad[np.argsort(-severity[bad],kind='stable')]
        incidence=coo_matrix((np.ones(e.size),(e.ravel(),np.repeat(np.arange(len(e)),dim+1))),shape=(len(p),len(e))).tocsr()
        boundary=set(bd.ravel())|protected; smooth=0
        # Prioritize vertices of the most severe cells. Backtracking searches
        # several displacements and accepts only improvement of the entire star.
        if len(bad):
            vertices=np.array(list(dict.fromkeys(e[bad].ravel())),dtype=int)
        else:
            vertices=np.empty(0,dtype=int)
        for v in vertices[:maxSmooth]:
            if v in boundary: continue
            star=incidence.indices[incidence.indptr[v]:incidence.indptr[v+1]]
            neighbors=np.unique(e[star]); neighbors=neighbors[neighbors!=v]
            before=elementQuality(p,e[star])['quality'].min()
            old=p[v].copy(); delta=p[neighbors].mean(axis=0)-old
            best=before; bestPoint=old
            for fraction in (1., .5, .25, .125):
                p[v]=old+fraction*delta
                after=elementQuality(p,e[star])
                q=after['quality'].min()
                if after['measure'].min()>0 and q>best+1e-10:
                    best=q; bestPoint=p[v].copy()
            p[v]=bestPoint
            if best>before+1e-10: smooth+=1
        # Reassess the smoothed mesh. An adjacency map permits a candidate split
        # to check its grading against neighbors outside the edge star.
        d=elementQuality(p,e)
        neighborsByCell=[[] for _ in e]
        for i,j in zip(a,b):
            neighborsByCell[i].append(j); neighborsByCell[j].append(i)
        blocked=set(); remove=set(); new=[]; append=[]; splits=[]
        for i in bad:
            if len(splits)>=maxSplits: break
            if i in blocked: continue
            cell=e[i]
            pairs=sorted([(a,b) for a in cell for b in cell if a<b],
                         key=lambda ab:-np.linalg.norm(p[ab[0]]-p[ab[1]]))
            # Tets retain longest-edge bisection; triangles may choose any
            # conforming edge whose children satisfy a quality/gradation gate.
            if dim!=2: pairs=pairs[:1]
            best=None
            for a,b in pairs:
                length=np.linalg.norm(p[a]-p[b])
                if length<2*minEdge: continue
                star=np.intersect1d(incidence.indices[incidence.indptr[a]:incidence.indptr[a+1]],incidence.indices[incidence.indptr[b]:incidence.indptr[b+1]])
                if any(j in blocked for j in star) or len(remove)+len(star)>splitBudget: continue
                mid=(p[a]+p[b])/2; old=e[star]; ids=np.unique(old)
                local=np.concatenate((p[ids],mid[None,:]))
                child=np.searchsorted(ids,old); v=len(ids); l=child.copy(); rr=child.copy()
                l[child==np.searchsorted(ids,a)]=v; rr[child==np.searchsorted(ids,b)]=v
                children=np.vstack((l,rr)); after=elementQuality(local,children)
                before=d['quality'][star].min()
                if after['measure'].min()<=0 or after['quality'].min()+1e-12<before: continue
                if dim==2:
                    # Midpoint bisection halves each parent's area. Reject a
                    # split that worsens an already excessive size jump.
                    oldRatio=1.; newRatio=1.; members=set(star)
                    for j in star:
                        for k in neighborsByCell[j]:
                            if k in members: continue
                            x,y=d['measure'][j],d['measure'][k]
                            oldRatio=max(oldRatio,x/y,y/x)
                            newRatio=max(newRatio,.5*x/y,y/(.5*x))
                    if newRatio>max(maxSizeRatio,oldRatio)+1e-12: continue
                    # Balance shape improvement against grading and edge size.
                    score=(after['quality'].min()-.06*np.log(max(newRatio,1.)),
                           -newRatio, length)
                else:
                    score=(after['quality'].min(),0.,length)
                if best is None or score>best[0]:
                    best=(score,a,b,star,mid,ids,children)
            if best is None: continue
            _,a,b,star,mid,ids,children=best
            j=len(p)+len(append); append.append(mid); mapping=np.r_[ids,j]
            new.append(mapping[children]); remove.update(star); blocked.update(star)
            splits.append((a,b,j))
        if append:
            p=np.vstack((p,append)); keep=np.ones(len(e),bool); keep[list(remove)]=False; e=np.vstack((e[keep],*new))
            for a,b,j in splits:
                for name,f in tags.items():
                    hit=np.any(f==a,axis=1)&np.any(f==b,axis=1); l=f[hit].copy(); r=l.copy(); l[l==a]=j; r[r==b]=j; tags[name]=np.vstack((f[~hit],l,r))
        if len(e)!=parentCount+len(remove) or len(e)>2*parentCount: raise RuntimeError('One-bisection-per-parent invariant failed')
        after=elementQuality(p,e); hist.append(dict(iteration=it+1,targeted=int(len(bad)),smoothed=int(smooth),flippedEdges=int(flips),collapsedEdges=int(collapses),splitEdges=len(splits),parentsBefore=parentCount,bisectedParents=len(remove),maxChildrenPerParent=2 if remove else 1,elements=len(e),growthFactor=len(e)/parentCount,minimumQuality=float(after['quality'].min()),qualityP01=float(np.quantile(after['quality'],.01)),maximumNeighborAreaRatio=float(adjacentMeasureRatio(after['measure'],*simplexTopology(e,len(p))[1:3]).max())))
        if not smooth and not splits and not flips and not collapses: break
    # Collapse leaves unused points; compact once, remapping every physical
    # patch and protected inflation seed consistently.
    used=np.unique(e)
    if len(used)!=len(p):
        remap=np.full(len(p),-1,dtype=int); remap[used]=np.arange(len(used))
        if any(remap[v]<0 for v in protected): raise RuntimeError("Protected seed collapsed")
        p=p[used]; e=remap[e]
        tags={name:remap[facets] for name,facets in tags.items()}
        protected={int(remap[v]) for v in protected}
    d=elementQuality(p,e); bd,_,_,nc=simplexTopology(e,len(p)); allf=np.concatenate(list(tags.values())) if tags else bd
    if d['measure'].min()<=0 or not np.isclose(d['measure'].sum(),original,rtol=1e-9,atol=1e-18) or not np.array_equal(np.unique(np.sort(allf,axis=1),axis=0),bd) or d['quality'].min()<minQuality: raise RuntimeError('Refined mesh failed quality or conformity check')
    metrics=dict(mesh.metrics,refinementHistory=hist,nodes=len(p),qualityP01=float(np.quantile(d['quality'],.01)),maximumEdgeAspect=float(d['aspect'].max()),protectedNodeIds=sorted(protected))
    if dim==2:
        metrics.update(triangles=len(e),boundaryEdges=len(bd),minimumTriangleQuality=float(d['quality'].min()),minimumTriangleArea=float(d['measure'].min()),connectedComponents=int(nc),meshArea=float(d['measure'].sum())); result=SectionMesh(mesh.coordinate,p,e,bd,metrics,mesh.axis)
    else:
        metrics.update(tetrahedra=len(e),boundaryFaces=len(bd),minimumTetQuality=float(d['quality'].min()),minimumVolume=float(d['measure'].min()),faceConnectedComponents=int(nc),volume=float(d['measure'].sum())); result=TetMesh(p,e,bd,metrics)
    if tags: result.bindSurfaces(geometry.components,tags,approximate=mesh._approximateSurfaces)
    result.geometryFingerprint = mesh.geometryFingerprint
    from numericalResearch.geometry import Domain
    if isinstance(geometry, Domain):
        result.bindDomain(geometry)
    return result
