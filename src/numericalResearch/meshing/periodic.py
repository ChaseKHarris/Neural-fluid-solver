"""Pure mesh correspondence for translated end patches; no flow BC assumptions."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from .topology import canonicalFaces

@dataclass(frozen=True)
class PeriodicPair:
    sourceNodes: np.ndarray
    targetNodes: np.ndarray
    sourceFaces: np.ndarray
    targetFaces: np.ndarray
    translation: tuple
    maximumMismatch: float

    @classmethod
    def fromFacets(cls,points,source,target,translation,tolerance=1e-10):
        p=np.asarray(points,float); source=np.asarray(source,int); target=np.asarray(target,int); shift=np.asarray(translation,float)
        if tolerance<=0 or shift.shape!=(3,) or not np.isfinite(shift).all() or source.ndim!=2 or target.ndim!=2 or not len(source) or source.shape!=target.shape: raise ValueError('Invalid periodic patch request')
        a,b=np.unique(source),np.unique(target)
        if len(a)!=len(b): raise ValueError('Periodic patch node counts differ')
        dist,ix=cKDTree(p[b]).query(p[a]+shift); mapped=b[ix]
        if np.max(dist)>tolerance or len(np.unique(mapped))!=len(b): raise ValueError('Periodic patches do not match by translation')
        nodes=mapped[np.searchsorted(a,source)]; keys=canonicalFaces(target); table={tuple(row):i for i,row in enumerate(keys)}
        try: ids=np.asarray([table[tuple(row)] for row in canonicalFaces(nodes)],int)
        except KeyError as exc: raise ValueError('Periodic face connectivity differs') from exc
        if len(np.unique(ids))!=len(target): raise ValueError('Periodic faces do not match one-to-one')
        src=np.arange(len(source))
        for x in (a,mapped,src,ids): x.setflags(write=False)
        return cls(a,mapped,src,ids,tuple(shift),float(np.max(dist)))

    @classmethod
    def fromMesh(cls,mesh,source,target,translation,tolerance=1e-10):
        """Face indices refer to the selected patches' facet arrays, not solver BCs."""
        return cls.fromFacets(mesh.nodeCoordinates(np.arange(mesh.nodeCount)),mesh.surface(source).facets,mesh.surface(target).facets,translation,tolerance)
