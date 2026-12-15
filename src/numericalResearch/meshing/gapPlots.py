"""Actual 2D node planes and filtered 3D quality plots for mesh review."""
import numpy as np
from .quality import elementQuality,prismQuality


def plotGapPlanes(mesh,audit,path):
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    n=mesh.metrics["sectionNodeCount"]; z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    stations=audit["stationChecks"]; count=len(stations)
    fig,axes=plt.subplots((count+2)//3,3,figsize=(15,5*((count+2)//3)),squeeze=False,layout="constrained")
    for ax,row in zip(axes.flat,stations):
        i=row["station"]; xy=mesh.points[i*n:(i+1)*n,:2]*1000
        q=elementQuality(xy,tri)["quality"]
        ax.tripcolor(mtri.Triangulation(*xy.T,tri),facecolors=q,shading="flat",
                     cmap="RdYlGn",vmin=0,vmax=1,edgecolors="0.3",linewidth=.16)
        # Show the smallest open gap and the actual edge intersections.
        if row["probes"]:
            p=min(row["probes"],key=lambda p:p["gap"])
            a,b=np.asarray(p["endpoints"])*1000
            samples=a+np.asarray(p["intersectionFractions"])[:,None]*(b-a)
            ax.plot([a[0],b[0]],[a[1],b[1]],color="#124aff",lw=1.6)
            ax.scatter(*samples.T,s=9,color="#124aff",zorder=5)
            detail=f'\nsmallest gap {p["gap"]*1000:.3f} mm: {p["resolvedIntervals"]}/{p["targetCells"]} intervals'
        else:detail="\nNo open gap probe"
        ax.set(title=f'z = {z[i]*1000:.3f} mm | min q = {q.min():.3f}'+detail,
               xlabel="x (mm)",ylabel="y (mm)",aspect="equal")
    for ax in list(axes.flat)[count:]:ax.set_visible(False)
    fig.colorbar(ScalarMappable(norm=Normalize(0,1),cmap="RdYlGn"),ax=list(axes.flat),
                 label="Triangle mean-ratio quality (1 = best)",shrink=.75)
    fig.suptitle("Actual swept node layers | blue dots = gap/mesh edge intersections")
    fig.savefig(path,dpi=150);plt.close(fig)


def plotPoorCells(mesh,path,threshold=.45):
    import matplotlib.pyplot as plt
    q=prismQuality(mesh.points,mesh.cells)["quality"]
    # Bound rendering cost without downsampling or hiding worse elements.
    # If needed, lower the displayed threshold and explicitly label it.
    actual=threshold
    for limit in (threshold,.40,.35,.30):
        if limit>threshold:continue
        try:
            fig=mesh.plot(mode="quality",metric="quality",cmap="RdYlGn",
                vmin=0.,vmax=1.,transparentAbove=limit,edges=False,maxFaces=250_000)
            actual=limit;break
        except ValueError as exc:
            if "maxFaces" not in str(exc):raise
    else:raise RuntimeError("Poor-cell plot exceeds rendering budget even at q<0.30")
    ax=fig.axes[0]
    ax.set_title(f"Full 3D mesh | q < {actual:.2f} shown ({int((q<actual).sum()):,} cells)\n"
                 f"q ≥ {actual:.2f} transparent; all cells retained in CFD")
    # Existing plot helper handles an empty filtered mesh; preserve domain axes.
    p=mesh.points*1000;ax.auto_scale_xyz(*p.T);ax.set_box_aspect(np.maximum(np.ptp(p,axis=0),1e-9))
    ax.set(xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)")
    fig.savefig(path,dpi=160);plt.close(fig)
    return dict(threshold=actual,visibleCells=int((q<actual).sum()),totalCells=len(q))


def plotGapCounts(audit,path):
    import matplotlib.pyplot as plt
    probes=[(row["z"],p) for row in audit["stationChecks"] for p in row["probes"]]
    if not probes:return
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    z=[a*1000 for a,p in probes]; gap=[p["gap"]*1000 for a,p in probes]
    count=[p["resolvedIntervals"] for a,p in probes]
    colors=axes[0].scatter(gap,count,c=z,cmap="viridis",s=24)
    axes[0].axhline(audit["targetCells"],ls="--",color="0.3",label="Requested intervals")
    axes[0].set(xlabel="Actual mesh gap (mm)",ylabel="Intersected cell intervals");axes[0].legend()
    fig.colorbar(colors,ax=axes[0],label="z (mm)")
    for row in audit["stationChecks"]:
        if not row["probes"]:continue
        p=min(row["probes"],key=lambda p:p["gap"])
        axes[1].scatter(row["z"]*1000,p["maxInterval"]*1000,c="tab:blue")
    axes[1].set(xlabel="z (mm)",ylabel="Largest interval in smallest gap (mm)")
    for ax in axes:ax.grid(alpha=.25)
    fig.savefig(path,dpi=145);plt.close(fig)
