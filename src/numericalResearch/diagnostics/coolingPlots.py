"""Physical cross-sectional profiles and wire-relative heated surface maps."""
from pathlib import Path
import numpy as np


def sectionProfiles(mesh,state,fractions=(.1,.5,.9)):
    """Actual nodal velocities, and exact in-plane curl of linear triangles."""
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
    n=int(mesh.metrics["sectionNodeCount"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    ids=np.unique([np.argmin(abs(z-z[0]-a*(z[-1]-z[0]))) for a in fractions])
    rows=[]
    for i in ids:
        sl=slice(i*n,(i+1)*n)
        xy=mesh.points[sl,:2]; u=state.velocity[sl]
        p=xy[tri]; v=u[tri,:2]
        J=p[:,1:]-p[:,:1]; du=v[:,1:]-v[:,:1]
        grad=np.linalg.solve(J,du)
        omega=grad[:,0,1]-grad[:,1,0]
        rows.append(dict(z=float(z[i]),xy=xy,triangles=tri,velocity=u,
            axialVorticity=omega,temperature=state.temperature[sl]))
    return rows


def profileLimits(profiles):
    """Common scales for all plotted planes; can be reused across time."""
    return dict(axial=max(max(abs(p["velocity"][:,2]).max() for p in profiles),1e-12),
        cross=max(max(np.linalg.norm(p["velocity"][:,:2],axis=1).max() for p in profiles),1e-12),
        vorticity=max(max(abs(p["axialVorticity"]).max() for p in profiles),1e-12))


def plotVelocityProfiles(mesh,state,path,*,limits=None,fractions=(.1,.5,.9)):
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    profiles=sectionProfiles(mesh,state,fractions)
    lim=profileLimits(profiles) if limits is None else limits
    fig,axes=plt.subplots(len(profiles),3,figsize=(12,3.4*len(profiles)),
                         squeeze=False,layout="constrained")
    for i,p in enumerate(profiles):
        xy=p["xy"]*1000; u=p["velocity"]; tri=mtri.Triangulation(*xy.T,p["triangles"])
        speed=np.linalg.norm(u[:,:2],axis=1)
        values=(u[:,2],speed,p["axialVorticity"])
        for j,(v,title,cmap,lo,hi) in enumerate(zip(values,
                ("Axial velocity (m/s)","Transverse velocity + vectors (m/s)","Signed axial vorticity (1/s)"),
                ("coolwarm","viridis","RdBu_r"),(-lim["axial"],0.,-lim["vorticity"]),
                (lim["axial"],lim["cross"],lim["vorticity"]))):
            ax=axes[i,j]
            if j==2: im=ax.tripcolor(tri,facecolors=v,shading="flat",cmap=cmap,vmin=lo,vmax=hi)
            else: im=ax.tripcolor(tri,v,shading="gouraud",cmap=cmap,vmin=lo,vmax=hi)
            if j==1:
                # One deterministic spatial sample per plotting bin; arrows
                # share a physical scale, not one independently normalized per node.
                span=max(float(np.ptp(xy,axis=0).max()),1e-9)
                bins=np.floor((xy-xy.min(axis=0))/(span/22)).astype(int)
                _,idx=np.unique(bins,axis=0,return_index=True)
                q=ax.quiver(xy[idx,0],xy[idx,1],u[idx,0],u[idx,1],
                            angles="xy",scale_units="xy",scale=lim["cross"]/(span*.08),
                            color="black",width=.003)
                ax.quiverkey(q,.82,1.03,lim["cross"],f'{lim["cross"]:.2g} m/s',labelpos="E")
            fig.colorbar(im,ax=ax,shrink=.82,extend="both" if j!=1 else "max")
            ax.set(title=f'{title}\nz = {p["z"]*1000:.2f} mm',xlabel="x (mm)",ylabel="y (mm)",aspect="equal")
    fig.suptitle(f"Physical Cartesian velocity and coherent axial curl | t = {state.time*1000:.3f} ms")
    fig.savefig(path,dpi=135);plt.close(fig)
    return lim


def plotWallMaps(row,path,*,limits=None):
    """Vertical angle is always measured from the wire at that local z."""
    import matplotlib.pyplot as plt
    maps=row["wallMaps"]
    fields=("wallRise","wallToBulk","heatTransferCoefficient")
    titles=("Wall temperature rise (K)","Wall minus local bulk (K)","Derived h (W/m² K)")
    if limits is None:
        limits={}
        for key in fields:
            a=np.concatenate([np.asarray(m[key],float).ravel() for m in maps.values()])
            a=a[np.isfinite(a)]
            if len(a):
                lo=float(a.min());hi=float(a.max())
                if key=="wallRise":lo=0.
                if hi<=lo:hi=lo+max(abs(lo)*.01,1e-9)
                limits[key]=(lo,hi)
    fig,axes=plt.subplots(len(maps),3,figsize=(13,3.6*len(maps)),squeeze=False,layout="constrained")
    for i,(name,m) in enumerate(maps.items()):
        for j,(key,title) in enumerate(zip(fields,titles)):
            ax=axes[i,j]
            a=np.ma.masked_invalid(np.asarray(m[key],float).T)
            cmap=plt.get_cmap("inferno" if j<2 else "viridis").copy()
            cmap.set_bad("#d7d7d7")
            lo,hi=limits.get(key,(0.,1.))
            im=ax.pcolormesh(np.asarray(m["axialEdgesM"])*1000,m["azimuthEdgesDeg"],a,
                             shading="flat",vmin=lo,vmax=hi,cmap=cmap)
            fig.colorbar(im,ax=ax,extend="both")
            ax.set(title=f"{name}: {title}",xlabel="Axial position z (mm)",
                   ylabel="Angle from wire at z (deg)",ylim=(0,360),yticks=np.arange(0,361,60))
    fig.suptitle(f'Wire-relative heated pin surface | t = {row.get("time",0.)*1000:.3f} ms')
    fig.savefig(path,dpi=135);plt.close(fig)
    return limits


def plotMeshSections(mesh,path):
    import matplotlib.pyplot as plt
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"]); n=int(mesh.metrics["sectionNodeCount"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    fig,axes=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for ax,i in zip(axes,(0,len(z)//2,len(z)-1)):
        xy=mesh.points[i*n:(i+1)*n,:2]*1000
        ax.triplot(*xy.T,tri,lw=.35,color="0.25")
        ax.set(title=f"z = {z[i]*1000:.2f} mm",xlabel="x (mm)",ylabel="y (mm)",aspect="equal")
    fig.suptitle(f"{mesh.cellCount:,} volume cells | {len(z)} axial stations")
    fig.savefig(path,dpi=150);plt.close(fig)


def plotMeshConvergence(rows,path):
    import matplotlib.pyplot as plt
    valid=[r for r in rows if r.get("accepted") and "mesh" in r]
    if not valid:return
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout="constrained")
    keys=("pressureDropPa","bulkRiseK","peakWallRiseK","crossflowRMS","axialVorticityRMS","elapsedSeconds")
    labels=("Pressure drop (Pa)","Bulk rise (K)","Peak wall rise (K)","Transverse velocity RMS (m/s)",
            "Axial vorticity RMS (1/s)","Steady solve + metrics (s)")
    for ax,k,label in zip(axes.flat,keys,labels):
        x=[r["mesh"]["cells"] for r in valid]; y=[r[k] for r in valid]
        ax.semilogx(x,y,"o-")
        for a,b,r in zip(x,y,valid):ax.annotate(r["level"],(a,b),xytext=(4,4),textcoords="offset points")
        ax.set(xlabel="Volume cell count",ylabel=label);ax.grid(alpha=.25)
    fig.savefig(path,dpi=140);plt.close(fig)


def animateFrames(folder,path,durationMS=125):
    """Optional GIF from time-ordered PNGs; no interpolation of CFD fields."""
    from PIL import Image
    paths=sorted(Path(folder).glob("step*.png"))
    if len(paths)<2:return
    images=[]
    try:
        for p in paths:
            with Image.open(p) as im:
                frame=im.convert("RGB");frame.thumbnail((1100,850))
                images.append(frame.quantize(colors=128));frame.close()
        images[0].save(path,save_all=True,append_images=images[1:],duration=durationMS,loop=0)
    finally:
        for im in images:im.close()
