"""Quality-directed conforming edge flips on a shared transverse topology."""
import numpy as np
from .topology import CellTopology
from .quality import elementQuality


def improveTriangleEdges(points, triangles, targetQuality=.8, maxFlips=300, protected=None):
    """Try replacing the shared diagonal of two triangles, without adding cells.

    points may be (node,2) or (station,node,2). Accept a disjoint pair only if
    the minimum quality improves across sampled stations (global pair
    minimum), all new triangles are positive and the patch area is preserved.
    Protected cells are excluded, e.g. reserved inflation strips.
    """
    p=np.asarray(points,float); p=p[None] if p.ndim==2 else p
    e=np.array(triangles,copy=True); topo=CellTopology.fromCells(e,'triangle',p.shape[1]); ids=topo.internalIds
    a,b=topo.owner[ids],topo.neighbor[ids]; edges=topo.keys[ids]
    q=np.min([elementQuality(x,e)['quality'] for x in p],axis=0)
    order=np.argsort(np.minimum(q[a],q[b])); locked=set(); count=0
    protected=np.zeros(len(e),bool) if protected is None else np.asarray(protected,bool)
    existing={tuple(x) for x in topo.keys}
    for j in order:
        i,k=int(a[j]),int(b[j]); u,v=edges[j]
        if count>=maxFlips or min(q[i],q[k])>=targetQuality: break
        if i in locked or k in locked or protected[i] or protected[k]: continue
        x=int(e[i][~np.isin(e[i],[u,v])][0]); y=int(e[k][~np.isin(e[k],[u,v])][0]); key=tuple(sorted((x,y)))
        if x==y or key in existing: continue
        candidate=np.array([[x,y,u],[y,x,v]])
        if elementQuality(p[0],candidate)['measure'][0]<0: candidate=candidate[:,[0,2,1]]
        before=np.array([elementQuality(s,e[[i,k]])['measure'].sum() for s in p]); after=[elementQuality(s,candidate) for s in p]
        if any(np.any(z['measure']<=0) for z in after) or not np.allclose(before,[z['measure'].sum() for z in after],rtol=1e-10,atol=1e-20): continue
        if min(z['quality'].min() for z in after)<=min(q[i],q[k])+1e-10: continue
        e[[i,k]]=candidate; locked.update((i,k)); existing.remove(tuple((u,v))); existing.add(key); count+=1
    return e,count


def optimizeStripDiagonals(points,triangles,strips):
    """Select the better diagonal of each annular quad over all sampled planes.

    Each strip is two contiguous batches of n triangles, plus an alternate
    triangulation with the same boundary. No nodes are added or moved.
    """
    e=triangles.copy(); count=0
    for start,n,alternate in strips:
        original=e[start:start+2*n]; q0=np.ones(n); q1=np.ones(n)
        for p in points:
            a=elementQuality(p,original); b=elementQuality(p,alternate)
            q0=np.minimum(q0,a['quality'].reshape(2,n).min(axis=0)); q1=np.minimum(q1,b['quality'].reshape(2,n).min(axis=0))
        take=np.flatnonzero(q1>q0+1e-10); ids=np.r_[take,take+n]; e[start+ids]=alternate[ids]; count+=len(take)
    return e,count
