"""Quality- and size-constrained interior triangular edge collapse."""
import numpy as np
from .quality import elementQuality
from .topology import CellTopology


def collapseTriangleEdges(points, cells, fixedNodes, maxElementSize, maxCollapses,
                          maxSizeRatio=4.):
    """Collapse short interior edges without moving or deleting prescribed seeds.

    The link condition preserves manifold connectivity. Accept only a positive,
    area-preserving cavity with improved worst quality and no edge exceeding the
    maximum mesh size. Returns unchanged node IDs; caller compacts afterward.
    """
    if not np.isfinite(maxElementSize) or maxCollapses<=0:
        return cells,0
    e=cells.copy(); topology=CellTopology.fromCells(e,"triangle",len(points))
    boundary=set(topology.keys[topology.boundaryIds].ravel())|set(fixedNodes)
    edges=topology.keys[topology.internalIds]
    lengths=np.linalg.norm(points[edges[:,0]]-points[edges[:,1]],axis=1)
    candidates=edges[np.argsort(lengths,kind="stable")]
    incidence=[set() for _ in points]
    for i,tri in enumerate(e):
        for v in tri: incidence[v].add(i)
    removed=set(); locked=set(); count=0
    for a,b in candidates:
        if count>=maxCollapses: break
        if a in boundary or b in boundary or a in locked or b in locked: continue
        if np.linalg.norm(points[a]-points[b])>=.7*maxElementSize: continue
        starA,starB=incidence[a],incidence[b]
        cavity=sorted(starA|starB); shared=starA&starB
        if len(shared)!=2 or not cavity or any(i in removed for i in cavity): continue
        vertices=set(e[cavity].ravel())
        if vertices&locked: continue
        linkA=set(e[list(starA)].ravel())-{a,b}
        linkB=set(e[list(starB)].ravel())-{a,b}
        if linkA&linkB != set(e[list(shared)].ravel())-{a,b}: continue
        old=e[cavity]; before=elementQuality(points,old)
        keep=np.array([i not in shared for i in cavity]); surviving=np.array(cavity)[keep]
        best=None
        for source,target in ((a,b),(b,a)):
            trial=old[keep].copy(); trial[trial==source]=target
            if len(np.unique(np.sort(trial,axis=1),axis=0))!=len(trial): continue
            after=elementQuality(points,trial)
            if (not len(trial) or np.any(after["measure"]<=0)
                or after["size"].max()>maxElementSize*(1+1e-12)
                or not np.isclose(before["measure"].sum(),after["measure"].sum(),rtol=1e-10,atol=1e-20)
                or after["quality"].min()<=before["quality"].min()+1e-10): continue
            # Protect grading at the cavity perimeter, not just its interior.
            from .topology import simplexTopology
            _,i,j,_=simplexTopology(trial,len(points))
            ratio=np.maximum(after["measure"][i]/after["measure"][j],after["measure"][j]/after["measure"][i])
            if len(ratio) and ratio.max()>max(maxSizeRatio,before["measure"].max()/before["measure"].min()): continue
            score=(after["quality"].min(),after["quality"].mean())
            if best is None or score>best[0]: best=(score,trial)
        if best is None: continue
        e[surviving]=best[1]; removed.update(shared); locked.update(vertices); count+=1
    keep=np.ones(len(e),bool); keep[list(removed)]=False
    return e[keep],count
