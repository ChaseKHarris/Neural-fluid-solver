"""Conforming pre-cut refinement: resample the physical geometry on newly added nodes."""
import numpy as np
from scipy.sparse import coo_matrix


def refineBackground(points,tetrahedra,field,iterations,targetSpacing,band,maxTetrahedra,maxSplitFraction=1.):
    """Longest-edge star bisection near the implicit wall, no hanging faces.

    field(newPoints) must evaluate the original implicit geometry, not interpolate
    old values. band is a dimensionless proximity multiplier. A positive clearance
    Lipschitz bound is not assumed; hidden gaps can still be missed.
    """
    if iterations<0 or targetSpacing<=0 or band<=0 or maxTetrahedra<len(tetrahedra) or not 0<=maxSplitFraction<=1: raise ValueError('Invalid background refinement controls')
    p=points.copy(); t=tetrahedra.copy(); f=field(p); history=[]
    edgePairs=np.array([(i,j) for i in range(4) for j in range(i)])
    for k in range(iterations):
        parentCount=len(t); splitBudget=int(np.floor(maxSplitFraction*parentCount))
        edges=t[:,edgePairs]; lens=np.linalg.norm(p[edges[:,:,0]]-p[edges[:,:,1]],axis=-1); j=lens.argmax(axis=1); sizes=lens[np.arange(len(t)),j]
        vals=f[t]; near=(np.min(np.abs(vals),axis=1)<=band*sizes)|((vals.min(axis=1)<=0)&(vals.max(axis=1)>=0)); selected=np.flatnonzero(near&(sizes>targetSpacing))
        selected=selected[np.argsort(-sizes[selected])]; incidence=coo_matrix((np.ones(t.size),(t.ravel(),np.repeat(np.arange(len(t)),4))),shape=(len(p),len(t))).tocsr()
        used=set(); remove=set(); new=[]; mids=[]
        for i in selected:
            if i in used: continue
            a,b=edges[i,j[i]]; star=np.intersect1d(incidence.indices[incidence.indptr[a]:incidence.indptr[a+1]],incidence.indices[incidence.indptr[b]:incidence.indptr[b+1]])
            if any(x in used for x in star): continue
            if len(t)+len(remove)+len(star)>maxTetrahedra or len(remove)+len(star)>splitBudget: continue
            idx=len(p)+len(mids); mids.append((p[a]+p[b])/2); l=t[star].copy(); r=l.copy(); l[l==a]=idx; r[r==b]=idx; new.extend((l,r)); used.update(star); remove.update(star)
        if not mids: history.append(dict(iteration=k+1,targeted=len(selected),splitEdges=0,parentsBefore=parentCount,bisectedParents=0,maxChildrenPerParent=1,growthFactor=1.,tetrahedra=len(t))); break
        mids=np.asarray(mids); p=np.vstack((p,mids)); f=np.r_[f,field(mids)]; keep=np.ones(len(t),bool); keep[list(remove)]=False; t=np.vstack((t[keep],*new)); history.append(dict(iteration=k+1,targeted=len(selected),splitEdges=len(mids),parentsBefore=parentCount,bisectedParents=len(remove),maxChildrenPerParent=2,growthFactor=len(t)/parentCount,tetrahedra=len(t)))
        if len(t)!=parentCount+len(remove) or len(t)>2*parentCount: raise RuntimeError("One-bisection-per-parent invariant failed")
    return p,t,f,history
