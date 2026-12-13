"""Transverse quality visualization for a matching planar prism sweep only."""
import numpy as np
from .quality import elementQuality, prismQuality


def prismLayerQuality(mesh,station=None,metric='prism',threshold=.05):
    """Map adjacent prism quality to its corresponding triangle on a node plane.

    This is a diagnostic view, not an independently generated 2D solver mesh.
    At an interior station, use the worse of the two neighboring prisms.
    """
    if mesh.cellType!='prism' or metric not in ('prism','triangle') or not 0<threshold<=1: raise ValueError('Expected prism sweep and valid metric')
    n=mesh.metrics['sectionNodeCount']; nz=mesh.metrics['axialStations']-1
    if mesh.nodeCount!=n*(nz+1) or mesh.cellCount%nz: raise ValueError('Not a matching planar sweep')
    c=mesh.cells.reshape(-1,nz,6); tri=c[:,0,:3]; expected=np.concatenate((tri,tri+n),axis=1)[:,None,:]+np.arange(nz)[None,:,None]*n
    if not np.array_equal(c,expected): raise ValueError('Prism ordering is not a matching sweep')
    if metric=='prism':
        q=prismQuality(mesh.points,mesh.cells)['quality'].reshape(-1,nz)
        if station is None: station=int(np.unravel_index(q.argmin(),q.shape)[1])
    else:
        q=np.stack([elementQuality(mesh.points[i*n:(i+1)*n,:2],tri)['quality'] for i in range(nz+1)],axis=1)
        if station is None: station=int(np.unravel_index(q.argmin(),q.shape)[1])
    if not 0<=station<=nz: raise ValueError('Invalid axial station')
    if metric=='triangle': values=q[:,station]; ids=np.full(len(tri),-1)
    else:
        slabs=np.array(sorted(set((max(0,station-1),min(station,nz-1))))); local=q[:,slabs]; choice=slabs[local.argmin(axis=1)]; values=q[np.arange(len(tri)),choice]; ids=np.arange(len(tri))*nz+choice
    p=mesh.points[station*n:(station+1)*n]; return dict(points=p[:,:2],triangles=tri,quality=values,prismIds=ids,station=int(station),z=float(p[0,2]),threshold=threshold,bad=np.flatnonzero(values<threshold),worst=int(values.argmin()),metric=metric)


def plotPrismLayer(mesh,station=None,metric='prism',threshold=.05):
    """Whole transverse plane and actual worst-triangle neighborhood."""
    d=prismLayerQuality(mesh,station,metric,threshold)
    return _plotLayer(d)


def plotTriangleQuality(mesh,threshold=.05):
    """Plot actual triangles of an independently meshed section."""
    if mesh.cellType!="triangle" or not 0<threshold<=1: raise ValueError("Expected triangle mesh and valid threshold")
    q=elementQuality(mesh.points,mesh.cells)["quality"]
    return _plotLayer(dict(points=mesh.points,triangles=mesh.cells,quality=q,bad=np.flatnonzero(q<threshold),worst=int(q.argmin()),station=0,z=mesh.coordinate,metric="triangle",planeAxis=mesh.axis))


def _plotLayer(d):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    metric=d["metric"]; p=d['points']*1000; e=d['triangles']; i=d['worst']; bad=d['bad']; fig,axes=plt.subplots(1,2,figsize=(11,5)); color='#b32230' if len(bad) else '#c47b20'
    show=bad if len(bad) else np.array([i]); neighbors=np.flatnonzero(np.isin(e,e[i]).any(axis=1))
    axis=d.get("planeAxis","z"); labels=[a+" (mm)" for a in "xyz" if a!=axis]
    for ax,idx,title in [(axes[0],np.arange(len(e)),f'Plane {d["station"]}, {axis}={d["z"]*1000:.3f} mm'),(axes[1],neighbors,f'Worst triangle {i}, q={d["quality"][i]:.4f}')]:
        ax.add_collection(PolyCollection(p[e[idx]],facecolors='none',edgecolors='#84939b',linewidths=.35)); marked=np.intersect1d(idx,show)
        ax.add_collection(PolyCollection(p[e[marked]],facecolors=color,edgecolors=color,alpha=.75)); ax.add_collection(PolyCollection(p[e[[i]]],facecolors='none',edgecolors='#171717',linewidths=1.3)); ax.autoscale(); ax.set_aspect('equal'); ax.set(xlabel=labels[0],ylabel=labels[1],title=title)
    fig.suptitle(f'{metric} quality: {len(bad)} flagged triangles on this plane; ' + ('red = below threshold' if len(bad) else 'amber = worst, no failures')); fig.tight_layout(); return fig
