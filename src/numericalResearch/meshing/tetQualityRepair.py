"""Quality-only adaptation of a tetrahedral volume with fixed exterior facets.

Preserve exterior node coordinates and connectivity, including periodic seams.
This is a local shape repair, not a geometry or boundary-layer refinement.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from .quality import elementQuality
from .topology import CellTopology, simplexTopology
from .mesh import TetMesh


def optimizeTetQuality(mesh, geometry, target=.3, passes=8, maxMoves=500, maxSwaps=300):
    """Improve the worst tetrahedra using constrained smoothing and 2-to-3 flips.

    Fixed boundary nodes cannot be moved; every accepted operation preserves
    positive volumes and improves the minimum local mean ratio. Face swaps
    require a convex, volume-preserving cavity and a previously absent edge.
    """
    p=mesh.points.copy(); t=mesh.cells.copy(); bd=mesh.boundaryFaces
    fixed=set(bd.ravel()); start=elementQuality(p,t)
    originalVolume=start["measure"].sum(); history=[]
    for iteration in range(passes):
        d=elementQuality(p,t); bad=np.flatnonzero(d["quality"]<=target)
        if not len(bad): break
        bad=bad[np.argsort(d["quality"][bad],kind="stable")]
        incidence=coo_matrix((np.ones(t.size),(t.ravel(),np.repeat(np.arange(len(t)),4))),
                             shape=(len(p),len(t))).tocsr()
        candidates=list(dict.fromkeys(t[bad].ravel().tolist()))
        moves=0
        for v in candidates:
            if v in fixed or moves>=maxMoves: continue
            star=incidence.indices[incidence.indptr[v]:incidence.indptr[v+1]]
            old=p[v].copy(); d0=elementQuality(p,t[star]); before=d0["quality"].min()
            if before>target: continue
            local=np.unique(t[star]); lengths=np.linalg.norm(p[local]-old,axis=1)
            scale=max(float(lengths.max()),1e-15)
            # Evaluate the whole incident star, in a nondimensional local frame.
            q=(p[local]-old)/scale; localTet=np.searchsorted(local,t[star]); vi=np.searchsorted(local,v)
            def objective(x):
                q[vi]=x
                d=elementQuality(q,localTet)
                if np.any(d["measure"]<=0): return 1.+max(0.,-float(d["measure"].min()))
                return -float(d["quality"].min())
            trials=[np.zeros(3),q[np.arange(len(q))!=vi].mean(axis=0)]
            best=trials[0]; bestValue=objective(best)
            for x in trials[1:]:
                value=objective(x)
                if value<bestValue: best,bestValue=x.copy(),value
            result=minimize(objective,best,method="Powell",bounds=[(-.6,.6)]*3,
                options={"maxiter":35,"xtol":1e-5,"ftol":1e-7})
            if result.fun<bestValue: best,bestValue=result.x,result.fun
            if bestValue< -before-1e-9:
                p[v]=old+scale*best
                after=elementQuality(p,t[star])
                if after["measure"].min()<=0 or after["quality"].min()<=before:
                    p[v]=old
                else: moves+=1
        # Disjoint two-cell cavities, so local changes cannot invalidate
        # incidence or overlap one another during this pass.
        d=elementQuality(p,t); topo=CellTopology.fromCells(t,"tetrahedron",len(p))
        a,b=topo.owner[topo.internalIds],topo.neighbor[topo.internalIds]
        pairQuality=np.minimum(d["quality"][a],d["quality"][b])
        faceIds=topo.internalIds[np.argsort(pairQuality,kind="stable")]
        edges=np.unique(np.sort(t[:,np.array([(i,j) for i in range(4) for j in range(i)])].reshape(-1,2),axis=1),axis=0)
        edgeSet=set(map(tuple,edges)); used=set(); removed=set(); new=[]; swaps=0
        for f in faceIds:
            i,j=topo.owner[f],topo.neighbor[f]
            before=min(d["quality"][i],d["quality"][j])
            if before>target or swaps>=maxSwaps: break
            if i in used or j in used: continue
            face=topo.keys[f]; x=int(np.setdiff1d(t[i],face)[0]); y=int(np.setdiff1d(t[j],face)[0])
            key=tuple(sorted((x,y)))
            if key in edgeSet: continue
            cand=np.array([[x,y,face[k],face[(k+1)%3]] for k in range(3)])
            measure=elementQuality(p,cand)["measure"]
            if np.any(measure==0): continue
            cand[measure<0]=cand[measure<0][:,[0,1,3,2]]
            q=elementQuality(p,cand)
            if q["quality"].min()<=before+1e-9 or not np.isclose(q["measure"].sum(),d["measure"][[i,j]].sum(),rtol=1e-9,atol=1e-20): continue
            # Equal cavity boundary is a hard topological condition.
            oldbd,*_=simplexTopology(t[[i,j]],len(p)); newbd,*_=simplexTopology(cand,len(p))
            if not np.array_equal(oldbd,newbd): continue
            used.update((i,j)); removed.update((i,j)); edgeSet.add(key); new.append(cand); swaps+=1
        if removed:
            keep=np.ones(len(t),bool); keep[list(removed)]=False
            t=np.vstack((t[keep],*new))
        q=elementQuality(p,t)
        history.append(dict(passIndex=iteration+1,movedVertices=moves,flippedFaces=swaps,
            minimumQuality=float(q["quality"].min()),cellsBelowTarget=int(np.count_nonzero(q["quality"]<=target))))
        if not moves and not swaps: break
    boundary,_,_,nc=simplexTopology(t,len(p)); d=elementQuality(p,t)
    if not np.array_equal(boundary,bd) or d["measure"].min()<=0 or not np.isclose(d["measure"].sum(),originalVolume,rtol=1e-9,atol=1e-18):
        raise RuntimeError("Tetrahedral repair changed exterior or validity")
    bad=t[d["quality"]<=target]; allFixed=np.array([all(v in fixed for v in cell) for cell in bad],bool)
    metrics=dict(mesh.metrics,tetrahedra=len(t),minimumTetQuality=float(d["quality"].min()),
        minimumVolume=float(d["measure"].min()),qualityP01=float(np.quantile(d["quality"],.01)),
        faceConnectedComponents=nc,repairHistory=history,
        cellsBelowTarget=int(len(bad)),badCellsAllBoundaryNodes=int(allFixed.sum()),
        qualityTargetMet=bool(d["quality"].min()>target))
    result=TetMesh(p,t,bd,metrics)
    result.bindSurfaces(geometry.components,{name:mesh.surface(name).facets for name in mesh.surfaceNames},approximate=True)
    result.geometryFingerprint=mesh.geometryFingerprint
    return result
