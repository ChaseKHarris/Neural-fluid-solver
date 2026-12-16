"""Geometric nested-dissection ordering with graph-checked separators.

The permutation affects factorization only: no coupling, DOF or equation is
discarded. The mesh's axial and co-rotating transverse coordinates determine
candidate partitions; the actual undirected sparse graph defines separators.
"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee

def geometricOrdering(A, coordinates, leaf=384):
    A=A.tocsr(); x=np.asarray(coordinates,float)
    if x.ndim!=2 or len(x)!=A.shape[0] or A.shape[0]!=A.shape[1] or not np.isfinite(x).all() or leaf<4:
        raise ValueError("Invalid geometric ordering")
    # The graph is symmetric even for non-symmetric advection and saddle blocks.
    G=A.copy();G.data=np.ones(len(G.data),dtype=np.int8)
    G=(G+G.T).tocsr();G.data[:]=1
    parts=[]
    def divide(ids,g):
        if len(ids)<=leaf:
            parts.append(ids[reverse_cuthill_mckee(g,symmetric_mode=True)]);return
        coords=x[ids];best=None
        for axis in range(coords.shape[1]):
            col=coords[:,axis]
            values=np.unique(col)
            if len(values)<3:continue
            mid=np.median(col)
            left=col<mid
            if left.sum()<len(ids)*.2 or left.sum()>len(ids)*.8:
                left=col<=mid
            if left.sum()<len(ids)*.2 or left.sum()>len(ids)*.8:continue
            # Remove right-side vertices touching the left; then no edge
            # connects the two retained domains. Separator remains last.
            sep=(~left)&((g@left.astype(np.int32))!=0)
            right=(~left)&(~sep)
            if right.sum()<len(ids)*.12:continue
            score=sep.sum()+.2*abs(left.sum()-right.sum())
            if best is None or score<best[0]:best=(score,left,right,sep)
        if best is None:
            parts.append(ids[reverse_cuthill_mckee(g,symmetric_mode=True)]);return
        _,l,r,s=best
        for mask in (l,r):
            j=np.flatnonzero(mask);divide(ids[j],g[j][:,j].tocsr())
        parts.append(ids[s])
    divide(np.arange(A.shape[0]),G)
    p=np.concatenate(parts)
    if len(p)!=len(x) or len(np.unique(p))!=len(p):raise RuntimeError("Invalid dissection permutation")
    return p
