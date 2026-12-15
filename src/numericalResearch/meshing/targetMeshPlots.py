"""Mesh-only figures: spatial quality, node layers, distributions, worst cells."""
from pathlib import Path
import numpy as np
from .quality import elementQuality


def plotMetricPlanes(mesh,values: dict,path: Path) -> None:
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    from matplotlib.colors import Normalize, LogNorm
    from matplotlib.cm import ScalarMappable
    n=mesh.metrics["sectionNodeCount"]; z=np.asarray(mesh.metrics["axialPlaneCoordinates"]);nz=len(z)-1
    tri=mesh.cells.reshape(-1,nz,6)[:,0,:3]
    specs=(("quality","Physical prism mean ratio","RdYlGn",Normalize(0,1)),
           ("metricQuality","Target-metric mean ratio","RdYlGn",Normalize(0,1)),
           ("scaledJacobian","Scaled Jacobian","RdYlGn",Normalize(0,1)),
           ("skewness","Jacobian nonorthogonality","RdYlGn_r",Normalize(0,1)),
           ("aspect","Edge aspect ratio","viridis",LogNorm(1,max(1.01,float(values["aspect"].max())))),
           ("minimumDeterminant","Minimum determinant (m³)","viridis",LogNorm(max(1e-30,float(values["minimumDeterminant"].min())),max(1.01*float(values["minimumDeterminant"].min()),float(values["minimumDeterminant"].max())))))
    stations=np.unique(np.rint(np.linspace(0,len(z)-1,3)).astype(int))
    fig,axes=plt.subplots(len(stations),len(specs),figsize=(19,3.5*len(stations)),squeeze=False,layout="constrained")
    for i,j in enumerate(stations):
        xy=mesh.points[j*n:(j+1)*n,:2]*1000
        tr=mtri.Triangulation(*xy.T,tri)
        for k,(key,title,cm,norm) in enumerate(specs):
            v=values[key].reshape(len(tri),nz)
            # Worst adjacent interval at an interior node plane.
            v=v[:,0] if j==0 else v[:,-1] if j==nz else (np.maximum(v[:,j-1],v[:,j]) if key in ("skewness","aspect") else np.minimum(v[:,j-1],v[:,j]))
            ax=axes[i,k];ax.tripcolor(tr,facecolors=v,shading="flat",cmap=cm,norm=norm,edgecolors="0.25",linewidth=.1)
            ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)",title=f"{title}\nz = {z[j]*1000:.2f} mm")
    for k,(_,title,cm,norm) in enumerate(specs):fig.colorbar(ScalarMappable(norm=norm,cmap=cm),ax=axes[:,k],orientation="horizontal",shrink=.9)
    fig.suptitle("Actual mesh planes | adjacent prism worst value at each section")
    fig.savefig(path,dpi=135);plt.close(fig)


def plotMetricHotspots(mesh,values: dict,path: Path,maxFaces: int=80_000) -> dict:
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    topo=mesh.faceTopology();owner=topo.owner;neighbor=topo.neighbor;internal=neighbor>=0
    xyz=mesh.points*1000
    fig=plt.figure(figsize=(14,10),layout="constrained");details={}
    for i,(key,title,cut,low) in enumerate((
        ("quality","Physical mean ratio",.30,True),("metricQuality","Target-metric mean ratio",.15,True),
        ("scaledJacobian","Scaled Jacobian",.20,True),("skewness","Jacobian nonorthogonality",.90,False))):
        v=values[key];selected=v<cut if low else v>cut
        # Cap the rendering work without hiding the very worst cells.
        # Explicit quantile threshold if the requested subset is too large.
        actual=cut
        def faces():
            other=np.zeros(len(owner),bool);other[internal]=selected[neighbor[internal]]
            ids=np.flatnonzero(selected[owner]!=other)
            return ids
        ids=faces()
        for fraction in (.02,.01,.005,.001):
            if len(ids)<=maxFaces:break
            actual=float(np.quantile(v,fraction if low else 1-fraction))
            selected=v<=actual if low else v>=actual
            ids=faces()
        if len(ids)>maxFaces:
            # Deterministic worst-cell budget, including ties. Selection is
            # explicitly labelled, and not a computational-domain deletion.
            count=maxFaces//5
            ix=np.argsort(v if low else -v,kind="stable")[:count]
            selected=np.zeros(len(v),bool);selected[ix]=True
            actual=float(v[ix[-1]]);ids=faces()
        ax=fig.add_subplot(2,2,i+1,projection="3d")
        norm=Normalize(0,1);cm="RdYlGn" if low else "RdYlGn_r"
        if len(ids):
            cell=np.where(selected[owner[ids]],owner[ids],neighbor[ids])
            ax.add_collection3d(Poly3DCollection(xyz[topo.faces[ids]],facecolors=plt.get_cmap(cm)(norm(v[cell])),
                edgecolors="none",alpha=.95))
        ax.auto_scale_xyz(*xyz.T);ax.set_box_aspect(np.maximum(np.ptp(xyz,axis=0),1e-9))
        ax.set(xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",title=f"{title}\n{'≤' if low else '≥'} {actual:.4g}: {selected.sum():,}/{len(v):,} cells")
        fig.colorbar(ScalarMappable(norm=norm,cmap=cm),ax=ax,shrink=.65)
        details[key]=dict(displayThreshold=actual,visibleCells=int(selected.sum()),totalCells=len(v),requestedThreshold=cut)
    fig.suptitle("3D quality hotspots | other elements transparent, all retained in solver mesh")
    fig.savefig(path,dpi=145);plt.close(fig)
    return details


def plotQualityDistributions(mesh,values,path):
    import matplotlib.pyplot as plt
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"]);nz=len(z)-1
    fig,axes=plt.subplots(2,3,figsize=(13,7),layout="constrained")
    for ax,(key,title,low) in zip(axes.flat,(("quality","Physical mean ratio",True),
            ("metricQuality","Metric mean ratio",True),("scaledJacobian","Scaled Jacobian",True),
            ("skewness","Jacobian nonorthogonality",False),("aspect","Edge aspect ratio",False),
            ("metricCondition","Metric Jacobian condition",False))):
        v=values[key].reshape(-1,nz);mid=(z[1:]+z[:-1])*500
        ax.plot(mid,np.median(v,axis=0),label="Median")
        ax.plot(mid,np.quantile(v,.01 if low else .99,axis=0),label="Worst 1%")
        ax.plot(mid,v.min(axis=0) if low else v.max(axis=0),label="Worst")
        if key in ("aspect","metricCondition"):ax.set_yscale("log")
        ax.set(xlabel="z (mm)",ylabel=title);ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.suptitle("Spatial quality distribution throughout the complete half-pitch")
    fig.savefig(path,dpi=140);plt.close(fig)


def plotInflationDetail(mesh,geometry,path):
    import matplotlib.pyplot as plt
    from numericalResearch.geometry.domainProfiles import bundleProfile
    g=bundleProfile(geometry);n=mesh.metrics["sectionNodeCount"];z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    fig,axes=plt.subplots(len(g.pins),3,figsize=(12,3.9*len(g.pins)),squeeze=False,layout="constrained")
    for row,pin in zip(axes,g.pins):
        for ax,i in zip(row,(0,len(z)//2,len(z)-1)):
            xy=mesh.points[i*n:(i+1)*n,:2]*1000;center=np.asarray(pin.wire.center(pin,float(z[i])))*1000
            w=pin.wire.diameter*1000;mask=np.linalg.norm(xy[tri].mean(axis=1)-center,axis=1)<2*w
            ax.triplot(*xy.T,tri[mask],color="#334155",lw=.5)
            ids=np.unique(tri[mask]);ax.scatter(*xy[ids].T,s=3,color="#1762a3")
            # Overlay the actual nominal geometry independently of nodal edges.
            poly=pin.solidSection(float(z[i]),10e-6)
            ax.plot(*(np.asarray(poly.exterior.coords)*1000).T,color="#d66a29",lw=1.1,label="Geometry")
            ax.set(xlim=(center[0]-1.5*w,center[0]+1.5*w),ylim=(center[1]-1.5*w,center[1]+1.5*w),aspect="equal",
                   xlabel="x (mm)",ylabel="y (mm)",title=f"{pin.name} | z = {z[i]*1000:.2f} mm")
    fig.suptitle("Actual near-wire nodes and patch-layer placement | orange: nominal solid contour")
    fig.savefig(path,dpi=150);plt.close(fig)


def plotMeshTrends(rows,path):
    import matplotlib.pyplot as plt
    data=[r for r in rows if "quality" in r]
    if not data:return
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout="constrained")
    for ax,key,title in zip(axes.flat,("quality","metricQuality","scaledJacobian","skewness","aspect","metricCondition"),
        ("Physical mean ratio","Metric mean ratio","Scaled Jacobian","Jacobian nonorthogonality","Edge aspect ratio","Metric condition")):
        x=[r["cells"] for r in data]
        low=key in ("quality","metricQuality","scaledJacobian")
        for k,label in (("median","Median"),("p01" if low else "p99","Worst 1%"),("min" if low else "max","Worst")):
            ax.semilogx(x,[r["quality"][key][k] for r in data],"o-",label=label)
        if key in ("aspect","metricCondition"):ax.set_yscale("log")
        ax.set(xlabel="Prism count",ylabel=title);ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.suptitle("Mesh-only refinement comparison — no flow or thermal solution")
    fig.savefig(path,dpi=150);plt.close(fig)


def plotWireTriangleAngles(mesh,geometry,path):
    """Close-up physical and metric minimum triangle angles, common 0–60° scale."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import PolyCollection
    from numericalResearch.geometry.domainProfiles import bundleProfile
    from .triangleAngles import triangleAngles,transverseMetricTriangles
    g=bundleProfile(geometry);n=mesh.metrics["sectionNodeCount"]
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"]);nz=len(z)-1
    tri=mesh.cells.reshape(-1,nz,6)[:,0,:3]
    axesField=mesh.targetMetricAxes.reshape(-1,nz,3,3)
    spacing=mesh.targetMetricSpacing.reshape(-1,nz,3)
    stations=(0,nz//2,nz);norm=Normalize(0,60);cm="RdYlGn"
    fig,axes=plt.subplots(2*len(g.pins),3,figsize=(12,3.4*2*len(g.pins)),squeeze=False,layout="constrained")
    for j,i in enumerate(stations):
        xyz=mesh.points[i*n:(i+1)*n];xy=xyz[:,:2]*1000
        a=triangleAngles(xyz[tri]).min(axis=1)
        b=triangleAngles(transverseMetricTriangles(xyz,tri,axesField[:,min(i,nz-1)],spacing[:,min(i,nz-1)])).min(axis=1)
        for k,pin in enumerate(g.pins):
            w=pin.wire.diameter*1000;c=np.asarray(pin.wire.center(pin,float(z[i])))*1000
            radial=c-np.asarray(pin.center)*1000;radial/=np.linalg.norm(radial)
            tangent=np.array([-radial[1],radial[0]])
            # Rotate the close-up with the wire so all phases have the
            # same view: pin below, clearance above, junction pockets left/right.
            local=(xy-c)@np.column_stack((tangent,radial))
            mask=np.linalg.norm(local[tri].mean(axis=1),axis=1)<2.5*w
            poly=pin.solidSection(float(z[i]),10e-6)
            outline=(np.asarray(poly.exterior.coords)*1000-c)@np.column_stack((tangent,radial))
            for l,(values,label) in enumerate(((a,"Physical"),(b,"Target metric"))):
                ax=axes[2*k+l,j]
                pc=PolyCollection(local[tri[mask]],cmap=cm,norm=norm,edgecolors="0.28",linewidths=.26)
                pc.set_array(values[mask]);ax.add_collection(pc)
                ax.plot(*outline.T,color="#d66a29",lw=1.15)
                ax.set(xlim=(-1.35*w,1.35*w),ylim=(-1.05*w,1.5*w),aspect="equal",
                    xlabel="Tangential distance (mm)",ylabel="Radial distance (mm)",
                    title=f"{pin.name} | {label} | z={z[i]*1000:.2f} mm")
    fig.colorbar(ScalarMappable(norm=norm,cmap=cm),ax=axes.ravel(),label="Minimum internal triangle angle (deg; 60° ideal)",shrink=.7)
    fig.suptitle("Wire-relative close-up | actual tip gap and pin–wire side pockets")
    fig.savefig(path,dpi=145);plt.close(fig)


def plotStaggerComparison(ringSearch,path):
    """Matched-count candidate angle comparison, including rejected offsets."""
    import matplotlib.pyplot as plt
    entries=[(name,next((a["staggerComparison"] for a in reversed(rows) if "staggerComparison" in a),[])) for name,rows in ringSearch.items()]
    if not any(rows for _,rows in entries):return
    fig,axes=plt.subplots(len(entries),2,figsize=(10,3.4*len(entries)),squeeze=False,layout="constrained")
    for axs,(name,rows) in zip(axes,entries):
        labels=[f'{a["stagger"]:.2f}/{a["inflationStagger"]:.2f}'+(" arc" if a.get("arcStagger") else " ang")+(" *" if a.get("selected") else "") for a in rows]
        for ax,key,ylabel in ((axs[0],"regionalAngleDeviation","90th percentile metric angle deviation (deg)"),
                              (axs[1],"sampledMetricQuality","Minimum sampled prism metric quality")):
            for i,a in enumerate(rows):
                if key in a:ax.bar(i,a[key],color="#18816c" if a.get("selected") else "#94a3b8")
                else:ax.text(i,.05,"invalid",rotation=90,transform=ax.get_xaxis_transform(),ha="center",va="bottom",fontsize=9)
            ax.set(xticks=np.arange(len(rows)),xticklabels=labels,xlabel="Gap / inflation offset (fraction of angular cell)",
                ylabel=ylabel,title=name);ax.grid(axis="y",alpha=.25)
    fig.suptitle("Matched-count stagger trials | * selected candidate")
    fig.savefig(path,dpi=145);plt.close(fig)


def plotTransitionComparison(ringSearch,path):
    import matplotlib.pyplot as plt
    entries=[(name,next((a["transitionComparison"] for a in reversed(rows) if "transitionComparison" in a),[])) for name,rows in ringSearch.items()]
    if not any(rows for _,rows in entries):return
    fig,axes=plt.subplots(len(entries),2,figsize=(10,3.4*len(entries)),squeeze=False,layout="constrained")
    for axs,(name,rows) in zip(axes,entries):
        labels=[f'{a["iterations"]}/{a["contourBlend"]:.1f}/{a.get("displacementBlend",1.):.3g}'+(" *" if a.get("selected") else "") for a in rows]
        for ax,key,ylabel in ((axs[0],"minimumTransitionQuality","Worst physical triangle quality"),
                              (axs[1],"transitionQualityP01","First-percentile physical triangle quality")):
            ax.bar(np.arange(len(rows)),[a[key] for a in rows],color=["#18816c" if a.get("selected") else "#94a3b8" for a in rows])
            ax.set(xticks=np.arange(len(rows)),xticklabels=labels,xlabel="Iterations / contour blend / displacement blend",ylabel=ylabel,title=name,ylim=(0,1));ax.tick_params(axis="x",labelrotation=30)
            ax.grid(axis="y",alpha=.25)
    fig.suptitle("Matched-count transition optimization | fixed inflation and support rows | * selected")
    fig.savefig(path,dpi=145);plt.close(fig)
