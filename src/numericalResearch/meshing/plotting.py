"""Optional diagnostic plots. Each function returns a Matplotlib figure."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import PathPatch
from matplotlib.path import Path
import shapely as sh


def plotSection(geometry,z,chordTolerance=1e-5,ax=None):
    """Preview physical transverse plane before meshing, including all holes."""
    if ax is None: fig,ax=plt.subplots(figsize=(6,6))
    else: fig=ax.figure
    for poly in sh.get_parts(geometry.section(z,chordTolerance)):
        poly=sh.orient_polygons(poly); rings=[poly.exterior,*poly.interiors]
        vertices=np.vstack([np.asarray(r.coords) for r in rings]); codes=np.concatenate([np.r_[Path.MOVETO,np.full(len(r.coords)-2,Path.LINETO),Path.CLOSEPOLY] for r in rings])
        ax.add_patch(PathPatch(Path(vertices*1000,codes),facecolor='#93cfe4',edgecolor='#334155',lw=.7))
    ax.autoscale(); ax.set_aspect('equal'); ax.set(xlabel='x (mm)',ylabel='y (mm)',title=f'Geometry at z = {z*1000:g} mm'); return fig


def plotSectionMesh(mesh,ax=None,limits=None):
    if ax is None: fig,ax=plt.subplots(figsize=(6,6))
    else: fig=ax.figure
    t=mesh.triangles; e=np.unique(np.sort(np.vstack((t[:,[0,1]],t[:,[1,2]],t[:,[2,0]])),axis=1),axis=0)
    p=mesh.points*1000; ax.add_collection(LineCollection(p[e],linewidths=.35,colors='#25658a')); ax.add_collection(LineCollection(p[mesh.boundaryEdges],linewidths=.9,colors='#172b3c'))
    ax.autoscale(); ax.set_aspect('equal'); labels=[a+' (mm)' for a in 'xyz' if a!=mesh.axis]; ax.set(xlabel=labels[0],ylabel=labels[1],title=f'Triangular mesh at {mesh.axis} = {mesh.coordinate*1000:g} mm')
    if limits: ax.set(xlim=limits[:2],ylim=limits[2:])
    return fig


def plotVolumeMesh(mesh,layer=None):
    """Plot actual active voxel cells in a selected axial layer; or 3D active-cell preview.
    3D plotting is capped to avoid allocating huge face arrays; crop volume first.
    """
    if layer is not None:
        if not 0<=layer<len(mesh.z)-1: raise IndexError('Invalid layer')
        fig,ax=plt.subplots(figsize=(6,6)); ax.pcolormesh(mesh.x*1000,mesh.y*1000,np.ma.masked_where(~mesh.occupied[layer],mesh.occupied[layer]),edgecolors='#64748b',linewidth=.2,shading='flat',cmap='Blues'); ax.set_aspect('equal'); ax.set(xlabel='x (mm)',ylabel='y (mm)',title=f'Voxel mesh at z ≈ {(mesh.z[layer]+mesh.z[layer+1])*500:g} mm'); return fig
    if mesh.occupied.size>500_000: raise ValueError('Crop mesh or plot one layer for large volume')
    fig=plt.figure(figsize=(7,6)); ax=fig.add_subplot(111,projection='3d'); X,Y,Z=np.meshgrid(mesh.x*1000,mesh.y*1000,mesh.z*1000,indexing='ij'); ax.voxels(X,Y,Z,mesh.occupied.transpose(2,1,0),facecolors='#82b9d3',edgecolor='#36566b',linewidth=.15); ax.set(xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='Active hexahedra (stair-step preview)'); ax.set_box_aspect([np.ptp(mesh.x),np.ptp(mesh.y),np.ptp(mesh.z)]); return fig


def plotGeometry(geometry,stations=8,selectedZ=None,chordTolerance=1e-5):
    """3D section-outline preview and highlighted selected transverse plane."""
    x0,y0,z0,x1,y1,z1=geometry.bounds
    if stations<2: raise ValueError('Require at least two stations')
    fig=plt.figure(figsize=(8,6)); ax=fig.add_subplot(111,projection='3d')
    for z in np.linspace(z0,z1,stations):
        for poly in sh.get_parts(geometry.section(float(z),chordTolerance)):
            for ring in (poly.exterior,*poly.interiors):
                xy=np.asarray(ring.coords)*1000; ax.plot(xy[:,0],xy[:,1],np.full(len(xy),z*1000),color='#44758c',lw=.55)
    if selectedZ is not None:
        for poly in sh.get_parts(geometry.section(selectedZ,chordTolerance)):
            for ring in (poly.exterior,*poly.interiors):
                xy=np.asarray(ring.coords)*1000; ax.plot(xy[:,0],xy[:,1],np.full(len(xy),selectedZ*1000),color='#c45329',lw=1.4)
    ax.set(xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='Sectioned geometry preview (orange: selected plane)'); ax.set_box_aspect([x1-x0,y1-y0,z1-z0]); return fig


def plotSurface(mesh,components,nodalValues=None):
    """Plot selected exposed mesh nodes, optionally colored by one scalar nodal field."""
    s=mesh.surface(*components); p=s.coordinates*1000
    if not len(p): raise ValueError('Selection contains no resolved nodes')
    v=None if nodalValues is None else s.values(nodalValues)
    if v is not None and v.ndim!=1: raise ValueError('Supply one scalar nodal field')
    fig=plt.figure(figsize=(7,5)); is3d=np.ptp(p[:,2])>0
    if is3d:
        ax=fig.add_subplot(111,projection='3d'); artist=ax.scatter(*p.T,c=v,s=4); ax.set_zlabel('z (mm)'); ax.set_box_aspect(np.maximum(np.ptp(p,axis=0),1e-9))
    else:
        ax=fig.add_subplot(111); artist=ax.scatter(p[:,0],p[:,1],c=v,s=8); ax.set_aspect('equal')
    ax.set(xlabel='x (mm)',ylabel='y (mm)',title=', '.join(s.names)+(' (voxel approximation)' if s.approximate else ''))
    if v is not None: fig.colorbar(artist,ax=ax,label='Nodal value')
    return fig


def plotSurfaceHistory(mesh,components,time,nodalValues,fluctuation=False):
    """Plot unweighted nodal mean and min/max envelope of a (time,node) field."""
    s=mesh.surface(*components); a=s.values(nodalValues); time=np.asarray(time)
    if a.ndim!=2 or a.shape[0]!=len(time) or not a.shape[1]: raise ValueError('Expected nonempty (time,node) field')
    if fluctuation: a=a-a.mean(axis=0)
    fig,ax=plt.subplots(); ax.plot(time,a.mean(axis=1),label='Nodal mean'); ax.fill_between(time,a.min(axis=1),a.max(axis=1),alpha=.25,label='Nodal min/max'); ax.set(xlabel='Time (s)',ylabel='Fluctuation' if fluctuation else 'Nodal value',title=', '.join(s.names)); ax.legend(); return fig


def plotTetMesh(mesh,components=None):
    """Plot actual boundary triangles, optionally restricted to named surfaces."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    facets=mesh.boundaryFaces if components is None else mesh.surface(*components).facets
    if not len(facets): raise ValueError('No selected boundary faces')
    if len(facets)>200_000: raise ValueError('Select surfaces or crop before plotting')
    p=mesh.points*1000; fig=plt.figure(figsize=(8,6)); ax=fig.add_subplot(111,projection='3d')
    ax.add_collection3d(Poly3DCollection(p[facets],facecolors='#86b9cf',edgecolors='#34546b',linewidths=.15,alpha=.8))
    bounds=p[np.unique(facets)]; ax.auto_scale_xyz(*bounds.T); ax.set_box_aspect(np.maximum(np.ptp(bounds,axis=0),1e-8)); ax.set(xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='Triangular-prism boundary mesh' if hasattr(mesh,'prisms') else 'Tetrahedral boundary mesh'); return fig


def plotPlane(geometry,axis,coordinate,chordTolerance=1e-5,sampleSpacing=.0005):
    """Preview an X-, Y- or Z-normal plane, before meshing."""
    from numericalResearch.geometry.planes import planePolygon
    fig,ax=plt.subplots(figsize=(8,5))
    for poly in sh.get_parts(planePolygon(geometry,axis,coordinate,chordTolerance,sampleSpacing)):
        poly=sh.orient_polygons(poly); rings=[poly.exterior,*poly.interiors]
        vertices=np.vstack([np.asarray(r.coords) for r in rings]); codes=np.concatenate([np.r_[Path.MOVETO,np.full(len(r.coords)-2,Path.LINETO),Path.CLOSEPOLY] for r in rings])
        ax.add_patch(PathPatch(Path(vertices*1000,codes),facecolor='#93cfe4',edgecolor='#334155',lw=.7))
    labels=[a+' (mm)' for a in 'xyz' if a!=axis]; ax.autoscale(); ax.set_aspect('equal'); ax.set(xlabel=labels[0],ylabel=labels[1],title=f'Fluid plane {axis} = {coordinate*1000:g} mm'); return fig


def plotMeshQuality(mesh,threshold=.1):
    """Mean-ratio histogram and positions of cells below a specified quality."""
    from .quality import qualityDiagnostics
    from .mesh import SectionMesh
    q=qualityDiagnostics(mesh); e=mesh.triangles if isinstance(mesh,SectionMesh) else mesh.prisms if hasattr(mesh,"prisms") else mesh.tetrahedra; centers=mesh.points[e].mean(axis=1)*1000; bad=q['quality']<threshold
    fig=plt.figure(figsize=(10,4)); ax=fig.add_subplot(121); ax.hist(q['quality'],bins=np.linspace(0,1,41)); ax.axvline(threshold,ls='--'); ax.set(xlabel='Mean-ratio quality',ylabel='Elements',title=f'{bad.sum()} below threshold')
    ax=fig.add_subplot(122,projection='3d' if centers.shape[1]==3 else None); ax.scatter(*centers[bad].T,c=q['quality'][bad],s=5); ax.set_title('Targeted low-quality cells'); ax.set_xlabel('Local coordinate 1 (mm)'); ax.set_ylabel('Local coordinate 2 (mm)')
    if centers.shape[1]==2: ax.set_aspect('equal')
    else: ax.set_zlabel('z (mm)')
    fig.tight_layout(); return fig


def plotMeshArchive(directory,geometry,quality=False,**options):
    """Read an exported mesh and plot it without generating a new mesh."""
    from .meshIO import importMesh
    from .mesh import SectionMesh,VoxelMesh
    from numericalResearch.geometry.geometryIO import importGeometry
    import os
    if isinstance(geometry,(str,os.PathLike)): geometry=importGeometry(geometry)
    mesh=importMesh(directory,geometry)
    if quality: return plotMeshQuality(mesh,**options)
    if isinstance(mesh,SectionMesh): return plotSectionMesh(mesh,**options)
    if isinstance(mesh,VoxelMesh): return plotVolumeMesh(mesh,**options)
    return plotTetMesh(mesh,**options)



def plotInflationLayers(mesh,station=0,limits=None):
    """Plot actual cells of a layered transverse mesh or a swept axial station."""
    from matplotlib.collections import PolyCollection
    from .mesh import SectionMesh
    zones=mesh.metrics.get('inflationZones')
    if not zones: raise ValueError('Mesh contains no inflation zones')
    if isinstance(mesh,SectionMesh):
        p=mesh.points*1000; cells=mesh.triangles; labels=np.zeros(len(cells),int); factor=1
    else:
        n=mesh.metrics['sectionNodeCount']; count=mesh.metrics['axialStations']; nz=count-1
        if not 0<=station<count: raise ValueError('Invalid axial station')
        if hasattr(mesh,'prisms'):
            cells=mesh.prisms.reshape(-1,nz,6)[:,0,:3]%n; factor=nz
        else:
            t=mesh.tetrahedra.reshape(-1,nz,3,4); k=min(station,nz-1); slab=t[:,k,0 if station<nz else 2,:]
            cells=np.array([row[row//n==station]%n for row in slab]); factor=3*nz
        p=mesh.points[station*n:(station+1)*n,:2]*1000; labels=np.zeros(len(cells),int)
    if any('seedNodeIds' in zone for zone in zones):
        fig,ax=plt.subplots(figsize=(7,6))
        ax.triplot(p[:,0],p[:,1],cells,color='#a0a0a0',linewidth=.3)
        for zone in zones:
            ids=np.asarray(zone.get('seedNodeIds',[]),int)
            if ids.size:
                ax.scatter(p[ids,0],p[ids,1],s=6,label=zone['requestedSurface'])
                for column in ids: ax.plot(p[column,0],p[column,1],linewidth=.5)
        ax.set_aspect('equal'); ax.set(xlabel='x (mm)',ylabel='y (mm)',title='Protected inflation seed columns')
        ax.legend(fontsize=7)
        if limits: ax.set(xlim=limits[:2],ylim=limits[2:])
        return fig
    for zone in zones:
        for r in zone['ranges']: labels[r['start']//factor:r['stop']//factor]=r['layer']
    fig,ax=plt.subplots(figsize=(7,6)); poly=PolyCollection(p[cells],array=labels.astype(float),cmap='viridis',edgecolors='#465767',linewidths=.25); ax.add_collection(poly); ax.autoscale(); ax.set_aspect('equal'); ax.set(xlabel='x (mm)',ylabel='y (mm)',title='Inflation layers (0 = core)'); fig.colorbar(poly,ax=ax,label='Layer from wall')
    if limits: ax.set(xlim=limits[:2],ylim=limits[2:])
    return fig
