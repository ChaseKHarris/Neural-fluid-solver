"""Cell incidence independent of geometry, mesh generation and solver physics."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# Outward face order for positively oriented cells; padded triangular prism faces.
FACE_LAYOUTS = {
    'triangle': ((0,1),(1,2),(2,0)),
    'tetrahedron': ((0,2,1),(0,1,3),(1,2,3),(2,0,3)),
    'prism': ((0,2,1,1),(3,4,5,5),(0,1,4,3),(1,2,5,4),(2,0,3,5)),
    'hexahedron': ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)),
}
CELL_WIDTHS = dict(triangle=3,tetrahedron=4,prism=6,hexahedron=8)


def canonicalFaces(faces):
    """Sorted face keys, with triangular padding canonicalized to last node."""
    a=np.sort(np.asarray(faces),axis=1)
    if a.shape[1]==4:
        tri=np.any(a[:,1:]==a[:,:-1],axis=1); rows=a[tri]
        if len(rows):
            distinct=np.ones_like(rows,bool); distinct[:,1:]=rows[:,1:]!=rows[:,:-1]
            if np.any(distinct.sum(axis=1)!=3): raise ValueError('Degenerate face')
            a[tri,:3]=rows[distinct].reshape(-1,3); a[tri,3]=a[tri,2]
    elif np.any(a[:,1:]==a[:,:-1]): raise ValueError('Degenerate face')
    return a


@dataclass(frozen=True)
class CellTopology:
    """Deterministic face IDs; owner-oriented facets and owner/neighbor cell IDs.

    Boundary neighbor is -1. Triangle edge orientation is in local plane axes.
    For positively oriented 3D cells, face ordering is outward from owner.
    """
    faces: np.ndarray
    keys: np.ndarray
    owner: np.ndarray
    neighbor: np.ndarray
    cellFaces: np.ndarray
    componentCount: int

    @classmethod
    def fromCells(cls,cells,kind,nodeCount=None):
        e=np.asarray(cells)
        if kind not in CELL_WIDTHS or e.ndim!=2 or e.shape[1]!=CELL_WIDTHS[kind] or not len(e) or not np.issubdtype(e.dtype,np.integer): raise ValueError('Invalid cell connectivity')
        if np.any(e<0) or (nodeCount is not None and np.any(e>=nodeCount)) or np.any(np.diff(np.sort(e,axis=1),axis=1)==0): raise ValueError('Invalid cell nodes')
        layout=FACE_LAYOUTS[kind]; raw=np.vstack([e[:,f] for f in layout]); keys=canonicalFaces(raw)
        unique,first,inv,count=np.unique(keys,axis=0,return_index=True,return_inverse=True,return_counts=True)
        if np.any(count>2): raise RuntimeError('Nonmanifold mesh')
        order=np.argsort(inv,kind='stable'); start=np.r_[0,np.cumsum(count)[:-1]]; owner=order[start]%len(e); neighbor=np.full(len(unique),-1,dtype=int); internal=count==2; neighbor[internal]=order[start[internal]+1]%len(e)
        if np.any(owner[internal]==neighbor[internal]): raise RuntimeError('Cell shares face with itself')
        a,b=owner[internal],neighbor[internal]; graph=coo_matrix((np.ones(len(a)),(a,b)),shape=(len(e),len(e))).tocsr(); nc=connected_components(graph,directed=False,return_labels=False)
        arrays=(raw[order[start]],unique,owner,neighbor,inv.reshape(len(layout),len(e)).T)
        for v in arrays: v.setflags(write=False)
        return cls(*arrays,int(nc))

    @property
    def boundaryIds(self): return np.flatnonzero(self.neighbor<0)

    @property
    def internalIds(self): return np.flatnonzero(self.neighbor>=0)

    def faceIds(self,facets,boundaryOnly=False):
        """Resolve arbitrary facet ordering to canonical mesh face IDs."""
        keys=canonicalFaces(facets); table={tuple(row):i for i,row in enumerate(self.keys)}
        try: ids=np.asarray([table[tuple(row)] for row in keys],dtype=int)
        except KeyError as exc: raise ValueError('Facet is not in mesh') from exc
        if boundaryOnly and np.any(self.neighbor[ids]>=0): raise ValueError('Expected exposed boundary faces')
        return ids

    def summary(self):
        """Boundary keys, adjacent cell pairs, connected components."""
        i=self.internalIds; return self.keys[self.boundaryIds],self.owner[i],self.neighbor[i],self.componentCount


def simplexTopology(elements,nodeCount=None):
    kind={3:'triangle',4:'tetrahedron'}[elements.shape[1]]
    return CellTopology.fromCells(elements,kind,nodeCount).summary()


def adjacentMeasureRatio(measure,owner,neighbor):
    """Maximum adjacent area/volume ratio per cell."""
    v=np.asarray(measure,float)
    if np.any(v<=0): raise ValueError('Expected positive cell measure')
    ratio=np.ones(len(v)); r=np.maximum(v[owner]/v[neighbor],v[neighbor]/v[owner]); np.maximum.at(ratio,owner,r); np.maximum.at(ratio,neighbor,r); return ratio
