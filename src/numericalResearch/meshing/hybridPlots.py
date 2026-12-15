"""Actual mesh-only hybrid figures in the benchmark quality-gallery style."""
from pathlib import Path
import numpy as np
from .topology import FACE_LAYOUTS,canonicalFaces


def plotHybridPlanes(mesh,geometry,path: Path):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from numericalResearch.geometry.domainProfiles import bundleProfile
    g=bundleProfile(geometry);nz=len(mesh.stations)-1;n=mesh.sectionNodes
    fig,axes=plt.subplots(1+len(g.pins),3,figsize=(13,3.8*(1+len(g.pins))),layout="constrained",squeeze=False)
    norm=Normalize(0,1);cm="RdYlGn"
    for j,i in enumerate((0,nz//2,nz)):
        xy=mesh.points[i*n:(i+1)*n,:2]*1000
        for k,ax in enumerate(axes[:,j]):
            for cells,q in ((mesh.triangles,mesh.wedgeQuality),(mesh.quads,mesh.hexQuality)):
                if not len(cells):continue
                values=q["quality"].reshape(len(cells),nz)[:,min(i,nz-1)]
                polygons=xy[cells]
                pc=PolyCollection(polygons,cmap=cm,norm=norm,edgecolors="0.25",linewidths=.35)
                pc.set_array(values);ax.add_collection(pc)
            ax.autoscale();ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)",title=f"z = {mesh.stations[i]*1000:.2f} mm")
            if k:
                p=g.pins[k-1];c=np.asarray(p.wire.center(p,float(mesh.stations[i])))*1000;w=p.wire.diameter*1000
                ax.set(xlim=(c[0]-1.6*w,c[0]+1.6*w),ylim=(c[1]-1.6*w,c[1]+1.6*w),title=f"{p.name} | z = {mesh.stations[i]*1000:.2f} mm")
    fig.colorbar(ScalarMappable(norm=norm,cmap=cm),ax=axes.ravel(),label="Physical mean ratio (element-specific ideal; 1 best)",shrink=.7)
    fig.suptitle("Actual hybrid transverse mesh | qualified quads in local strips, remaining triangles retained")
    fig.savefig(path,dpi=145);plt.close(fig)


def plotHybridHotspots(mesh,path: Path):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig=plt.figure(figsize=(12,6),layout="constrained");norm=Normalize(0,1);cm="RdYlGn"
    for i,(cells,q,kind) in enumerate(((mesh.wedges,mesh.wedgeQuality,"prism"),(mesh.hexes,mesh.hexQuality,"hexahedron"))):
        ax=fig.add_subplot(1,2,i+1,projection="3d")
        values=q["quality"];ids=np.flatnonzero(values<.30)
        if len(ids)>2500:ids=ids[np.argsort(values[ids])[:2500]]
        if len(ids):
            c=cells[ids];raw=np.vstack([c[:,f] for f in FACE_LAYOUTS[kind]])
            keys=canonicalFaces(raw);_,first,count=np.unique(keys,axis=0,return_index=True,return_counts=True)
            idsFace=first[count==1];v=values[ids][idsFace%len(ids)]
            ax.add_collection3d(Poly3DCollection(mesh.points[raw[idsFace]]*1000,facecolors=plt.get_cmap(cm)(norm(v)),edgecolors="none"))
        xyz=mesh.points*1000;ax.auto_scale_xyz(*xyz.T);ax.set_box_aspect(np.maximum(np.ptp(xyz,axis=0),1e-9))
        ax.set(xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",title=f"{kind}: {len(ids):,}/{len(cells):,} shown\nq < 0.30, worst 2500 cap")
        fig.colorbar(ScalarMappable(norm=norm,cmap=cm),ax=ax,shrink=.7)
    fig.suptitle("Mixed sweep quality hotspots | other cells transparent, not removed")
    fig.savefig(path,dpi=145);plt.close(fig)


def plotAssembly(result,path):
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(11,3.5),layout="constrained")
    for ax,k,title in zip(axes,("medianAssemblySeconds","matrixNonzeros","quadraturePoints"),("Mass + diffusion assembly (s)","Scalar stiffness nonzeros","Quadrature evaluations")):
        ax.bar(["Wedge6","Hybrid"],[result[a][k] for a in ("prism","hybrid")],color=["#94a3b8","#18816c"])
        ax.set_title(title);ax.grid(axis="y",alpha=.25)
    fig.suptitle("Matched mesh, identical corner nodes | scalar assembly proxy only")
    fig.savefig(path,dpi=145);plt.close(fig)


def plotCurvature(a,b,path):
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    for x,name in ((a,"Linear Q4 face"),(b,"Geometry-only Q8 face")):
        xx=np.sort(x)*1e6;ax.plot(np.linspace(0,100,len(xx)),xx,label=name)
    ax.set(xlabel="Sample percentile",ylabel="Absolute wall residual (µm)",title="Measured boundary geometry approximation")
    ax.legend();ax.grid(alpha=.25);fig.savefig(path,dpi=145);plt.close(fig)
