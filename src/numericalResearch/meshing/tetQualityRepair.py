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


def repairWallVertices(mesh,geometry,target=.3,passes=3):
    """Local projected wall repair of an approximate cut mesh.

    End-plane nodes and patch junctions are immutable. A move must improve
    the worst incident tetrahedron, keep positive volumes, and not worsen
    either the wall-node field residual or the maximum/RMS residual over
    the affected exterior facets. This changes the approximate wall within
    those tests; it is not a claim of exact CAD conformity.
    """
    p=mesh.points.copy(); t=mesh.cells; bd=mesh.boundaryFaces
    from scipy.sparse import coo_matrix
    star=coo_matrix((np.ones(t.size),(t.ravel(),np.repeat(np.arange(len(t)),4))),
                    shape=(len(p),len(t))).tocsr()
    boundaryStar=coo_matrix((np.ones(bd.size),(bd.ravel(),np.repeat(np.arange(len(bd)),3))),
                    shape=(len(p),len(bd))).tocsr()
    # A boundary vertex on multiple named patches is a geometric feature.
    names=[set() for _ in p]
    for name in mesh.surfaceNames:
        for v in np.unique(mesh.surface(name).facets): names[v].add(name)
    zlo,zhi=float(p[:,2].min()),float(p[:,2].max())
    original=elementQuality(p,t)["measure"].sum()
    history=[]
    for it in range(passes):
        d=elementQuality(p,t); bad=np.flatnonzero(d["quality"]<=target)
        if not len(bad): break
        candidates=list(dict.fromkeys(t[bad[np.argsort(d["quality"][bad])]].ravel().tolist()))
        moves=0
        for v in candidates:
            if len(names[v])!=1 or names[v]&{"crop","inlet","outlet"} or min(abs(p[v,2]-zlo),abs(p[v,2]-zhi))<1e-13: continue
            cells=star.indices[star.indptr[v]:star.indptr[v+1]]
            faces=boundaryStar.indices[boundaryStar.indptr[v]:boundaryStar.indptr[v+1]]
            old=p[v].copy(); before=elementQuality(p,t[cells])["quality"].min()
            if before>target or not len(faces): continue
            local=np.unique(t[cells]); scale=float(np.linalg.norm(p[local]-old,axis=1).max())
            if scale<=0: continue
            f0,owner=geometry.clearance(old[None]); f0=float(f0[0])
            if owner[0] not in names[v]: continue
            centers=p[bd[faces]].mean(axis=1)
            residual0,tag0=geometry.clearance(centers)
            # Sample directions in the local field tangent plane.
            eps=max(scale*1e-4,1e-10)
            basis=np.eye(3)*eps
            f,_=geometry.clearance(np.vstack((old+basis,old-basis)))
            normal=(f[:3]-f[3:])/(2*eps); length=np.linalg.norm(normal)
            if not np.isfinite(length) or length<.2: continue
            n=normal/length; u=np.eye(3)[np.argmin(np.abs(n))]
            u-=np.dot(u,n)*n; u/=np.linalg.norm(u); w=np.cross(n,u)
            a=np.linspace(0,2*np.pi,24,endpoint=False)
            directions=np.cos(a)[:,None]*u+np.sin(a)[:,None]*w
            samples=np.vstack((old,*(old+scale*r*directions for r in (.025,.05,.10,.15,.22))))
            projected=[]; targets=[]
            for goal in (f0,.5*f0,0.):
                trial=samples.copy()
                # Project onto a level set; reject discontinuity/nonconvergence.
                for step in range(4):
                    field,_=geometry.clearance(trial)
                    f,_=geometry.clearance(np.vstack([trial+e for e in basis]+[trial-e for e in basis]))
                    grad=(f[:3*len(trial)].reshape(3,-1).T-f[3*len(trial):].reshape(3,-1).T)/(2*eps)
                    stepLength=np.maximum(np.sum(grad*grad,axis=1),1e-15)
                    trial-=((field-goal)/stepLength)[:,None]*grad
                projected.append(trial); targets.extend([goal]*len(trial))
            xyz=np.vstack(projected); fnew,tag=geometry.clearance(xyz)
            good=(np.abs(fnew)<=abs(f0)+1e-9)&(tag==owner[0])&(np.linalg.norm(xyz-old,axis=1)<=.25*scale)&(np.abs(fnew-np.asarray(targets))<max(1e-9,eps))
            best=before; bestPoint=old
            for point in xyz[good]:
                p[v]=point
                q=elementQuality(p,t[cells])
                if q["measure"].min()<=0 or q["quality"].min()<=best+1e-9: continue
                residual,tags=geometry.clearance(p[bd[faces]].mean(axis=1))
                if np.any(tags!=tag0) or np.max(np.abs(residual))>np.max(np.abs(residual0))+1e-9 or np.linalg.norm(residual)>np.linalg.norm(residual0)+1e-9: continue
                best=float(q["quality"].min()); bestPoint=point.copy()
            p[v]=bestPoint
            if best>before+1e-9: moves+=1
        d=elementQuality(p,t)
        history.append(dict(passIndex=it+1,wallMoves=moves,minimumQuality=float(d["quality"].min()),
            cellsBelowTarget=int(np.count_nonzero(d["quality"]<=target))))
        if not moves: break
    d=elementQuality(p,t)
    if np.any(d["measure"]<=0): raise RuntimeError("Wall repair inverted a cell")
    z=p[bd,2]
    physicalWall=~(np.all(np.abs(z-zlo)<1e-13,axis=1)|np.all(np.abs(z-zhi)<1e-13,axis=1))
    residual,_=geometry.clearance(p[bd[physicalWall]].mean(axis=1))
    bad=np.flatnonzero(d["quality"]<=target)
    fixed=set(bd.ravel())
    metrics=dict(mesh.metrics,wallRepairHistory=history,
        minimumTetQuality=float(d["quality"].min()),qualityP01=float(np.quantile(d["quality"],.01)),
        minimumVolume=float(d["measure"].min()),volume=float(d["measure"].sum()),
        wallRepairRelativeVolumeChange=float(abs(d["measure"].sum()-original)/original),
        wallCentroidResidualMax=float(np.max(np.abs(residual))) if len(residual) else 0.,
        cellsBelowTarget=len(bad),badCellsAllBoundaryNodes=sum(all(v in fixed for v in t[i]) for i in bad),qualityTargetMet=bool(d["quality"].min()>target),
        remainingBadCellCenters=p[t[bad]].mean(axis=1).tolist())
    result=TetMesh(p,t,bd,metrics)
    result.bindSurfaces(geometry.components,{name:mesh.surface(name).facets for name in mesh.surfaceNames},approximate=True)
    result.geometryFingerprint=mesh.geometryFingerprint
    return result
