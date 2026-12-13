"""Spatial diagnostics for simplex element quality (not a mesh optimizer)."""
import numpy as np
from .refinement import elementQuality
from .sectionMesh import SectionMesh
from numericalResearch.geometry.fields import clearance
from .prisms import prismQuality


def hotspotData(mesh, geometry, threshold=.05, maxRegions=15):
    """All low-quality cells and the worst cell near each controlling wall ID."""
    if not 0<threshold<=1 or maxRegions<1: raise ValueError('Invalid hotspot controls')
    e=mesh.triangles if isinstance(mesh,SectionMesh) else mesh.prisms if hasattr(mesh,"prisms") else mesh.tetrahedra
    p=mesh.points; q=(prismQuality(p,e) if hasattr(mesh,'prisms') else elementQuality(p,e))['quality']; centers=p[e].mean(axis=1)
    bad=np.flatnonzero(q<threshold); ids=bad if len(bad) else np.array([q.argmin()])
    if p.shape[1]==2:
        from .planes import liftPlane
        xyz=liftPlane(centers[ids],mesh.axis,mesh.coordinate)
    else: xyz=centers[ids]
    _,tags=clearance(geometry,xyz); regions=[]
    for name in np.unique(tags):
        here=ids[tags==name]; worst=here[np.argmin(q[here])]
        regions.append(dict(surface=str(name),count=int(len(here)) if len(bad) else 0,element=int(worst),quality=float(q[worst]),center=centers[worst].tolist()))
    regions.sort(key=lambda row:row['quality'])
    return dict(threshold=float(threshold),badIds=bad,centers=centers,quality=q,regions=regions,shownRegions=regions[:maxRegions])


def _edgeLines(points,elements):
    n=elements.shape[1]; pairs=np.array([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)] if n==6 else [(i,j) for i in range(n) for j in range(i)])
    edge=np.unique(np.sort(elements[:,pairs].reshape(-1,2),axis=1),axis=0)
    return points[edge]


def plotQualityHotspots(mesh,geometry,threshold=.05,maxRegions=15):
    """Plot ALL flagged elements and the worst cell's actual neighboring mesh per region.
    For intentionally anisotropic wall layers, interpret mean ratio with layer spacing.
    If no cells fail, highlight the worst cell in orange as a diagnostic.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    d=hotspotData(mesh,geometry,threshold,maxRegions); p=mesh.points*1000
    e=mesh.triangles if isinstance(mesh,SectionMesh) else mesh.prisms if hasattr(mesh,"prisms") else mesh.tetrahedra
    bad=d['badIds']; ids=bad if len(bad) else np.array([d['quality'].argmin()]); color='#bc292c' if len(bad) else '#c5771d'
    regions=d['shownRegions']; nrow=1+int(np.ceil(len(regions)/2)); fig,axes=plt.subplots(nrow,2,figsize=(11,3.7*nrow),squeeze=False)
    boundary=mesh.boundaryEdges if isinstance(mesh,SectionMesh) else mesh.boundaryFaces
    bg=_edgeLines(p,boundary); hot=_edgeLines(p,e[ids]); projections=[(0,1),(0,2)] if p.shape[1]==3 else [(0,1),(0,1)]
    for k,proj in enumerate(projections):
        ax=axes[0,k]; ax.add_collection(LineCollection(bg[:,:,list(proj)],colors='#87949e',linewidths=.15,alpha=.22,rasterized=True)); ax.add_collection(LineCollection(hot[:,:,list(proj)],colors=color,linewidths=.55,alpha=.75,rasterized=True)); ax.autoscale(); ax.set_aspect('equal'); ax.set_title(f'{len(bad):,} cells below q={threshold:g}' if len(bad) else 'No failures; worst cell highlighted'); ax.set(xlabel=f'{"xyz"[proj[0]]} (mm)',ylabel=f'{"xyz"[proj[1]]} (mm)')
    for ax,row in zip(axes[1:].ravel(),regions):
        i=row['element']; neighbors=np.flatnonzero(np.isin(e,e[i]).any(axis=1)); lines=_edgeLines(p,e[neighbors]); flagged=neighbors[np.isin(neighbors,ids)]; red=_edgeLines(p,e[flagged])
        if p.shape[1]==3:
            basis=np.array([[.866,.0,-.5],[-.25,.866,-.433]]).T; lines=lines@basis; red=red@basis; worst=_edgeLines(p,e[[i]])@basis
        else: worst=_edgeLines(p,e[[i]])
        ax.add_collection(LineCollection(lines,colors='#85939f',linewidths=.45,alpha=.6)); ax.add_collection(LineCollection(red,colors=color,linewidths=1.1)); ax.add_collection(LineCollection(worst,colors=color,linewidths=2.2)); ax.autoscale(); ax.set_aspect('equal'); ax.set_title(f'{row["surface"]}: cell {i}, q={row["quality"]:.4g}\n{row["count"]} flagged cells in region'); ax.set(xlabel='Projected distance (mm)',ylabel='Projected distance (mm)')
    for ax in axes[1:].ravel()[len(regions):]: ax.axis('off')
    fig.tight_layout(); return fig
