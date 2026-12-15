"""Distance-based initial point placement with a bounded local size field."""
import numpy as np
import shapely as sh
from scipy.spatial import cKDTree


def gradedInteriorPoints(section, boundaryPoints, edges, size, levels, growth, maxGridCells, targetField=None):
    """Generate triangular point lattices across size bands.

    A boundary node contributes its shorter adjacent edge length, bounded by
    size/2**levels. The size field grows linearly away from the fine boundary
    towards the global target. Finer bands are seeded first; subsequent bands
    exclude nearby points to avoid coincident or excessively close sites.
    This is a sampled initial size field, not a strict edge-length guarantee.
    """
    if not isinstance(levels,int) or levels<0 or levels>6 or not np.isfinite(growth) or growth<=1:
        raise ValueError("gradingLevels must be 0..6 and sizeGrowth must exceed one")
    p=np.asarray(boundaryPoints,float)
    h=np.full(len(p),size)
    lengths=np.linalg.norm(p[edges[:,0]]-p[edges[:,1]],axis=1)
    np.minimum.at(h,edges[:,0],lengths)
    np.minimum.at(h,edges[:,1],lengths)
    scales=size/2.**np.arange(levels,-1,-1)
    local=scales[np.argmin(np.abs(np.log(np.clip(h,scales[0],size)[:,None]/scales)),axis=1)]
    trees=[(scale,cKDTree(p[local==scale])) for scale in scales if np.any(local==scale)]
    lo,bot,hi,top=section.bounds
    accepted=[]; sizes=[]; proposed=0
    wallTree=cKDTree(p)
    for i,scale in enumerate(scales):
        yy=np.arange(bot+scale*np.sqrt(3)/4,top,scale*np.sqrt(3)/2)
        xx=np.arange(lo+scale/2,hi,scale)
        proposed+=len(xx)*len(yy)
        if proposed>maxGridCells: raise MemoryError("Graded point-placement budget exceeded")
        X,Y=np.meshgrid(xx,yy); X[1::2]+=scale/2
        points=np.column_stack((X.ravel(),Y.ravel()))
        points=points[sh.contains_xy(section,points[:,0],points[:,1])]
        if not len(points): continue
        field=np.full(len(points),size)
        for h0,tree in trees:
            field=np.minimum(field,h0+(growth-1)*tree.query(points)[0])
        if targetField is not None:
            field=np.minimum(field,np.maximum(scales[0],targetField(points)))
        # Nearest geometric progression band (with no gaps between bands).
        lower=0. if i==0 else np.sqrt(scales[i-1]*scale)
        upper=np.inf if i==len(scales)-1 else np.sqrt(scale*scales[i+1])
        keep=(field>=lower)&(field<upper)
        keep &= sh.distance(sh.points(points),section.boundary)>.30*scale
        keep &= wallTree.query(points)[0]>.35*scale
        points=points[keep]
        if accepted and len(points):
            points=points[cKDTree(np.vstack(accepted)).query(points)[0]>.60*scale]
        if len(points):
            accepted.append(points); sizes.extend([scale]*len(points))
    return (np.vstack(accepted) if accepted else np.empty((0,2))),np.asarray(sizes)
