"""Draw actual curved cell boundaries, exact screw sections and regression results."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy.integrate import cumulative_trapezoid,trapezoid
from numericalResearch.meshing.quadraticBasis import edgeCurve
HERE=Path(__file__).resolve().parent;OUT=HERE/"results"
def read(name):return dict(np.load(OUT/(name+"_mesh.npz")))
def polygons(m):
    p=m["points"]*1000;poly=[]
    for c in [m["quads"],m["tri"]]:
        n=c.shape[1]//2
        if len(c):
            es=np.stack((c[:,:n],np.roll(c[:,:n],-1,axis=1),c[:,n:]),axis=-1)
            poly.extend(edgeCurve(p,es.reshape(-1,3),8).reshape(len(c),-1,2))
    return poly
def section(ax,m,quality=True,metric="Scaled"):
    pc=PolyCollection(polygons(m),cmap="viridis",edgecolors="#293442",linewidths=.35)
    q=np.r_[m["q"+metric],m["t"+metric]];pc.set_array(q);pc.set_clim(0,1);ax.add_collection(pc);ax.autoscale();ax.set_aspect("equal");ax.set(xlabel="x (mm)",ylabel="y (mm)");return pc
def meshPlot(names,filename):
    fig,axes=plt.subplots(1,len(names),figsize=(5*len(names)+.6,5.8),layout="constrained")
    for ax,name in zip(np.atleast_1d(axes),names):
        m=read(name);pc=section(ax,m);a=np.diff(np.r_[m["angles"],m["angles"][0]+2*np.pi]) if "angles" in m else np.array([0])
        ax.set_title(name.replace("_"," ")+"\n"+f"{len(m['points']):,} nodes · min SJ {min(np.r_[m['qScaled'],m['tScaled']]):.3f}"+(f"\nΔθ {np.degrees(a.min()):.1f}–{np.degrees(a.max()):.1f}°" if a.max() else ""))
    fig.colorbar(pc,ax=np.atleast_1d(axes),shrink=.75,label="Minimum sampled curved scaled Jacobian");fig.savefig(OUT/filename,dpi=160,bbox_inches="tight",pad_inches=.12);plt.close(fig)
def spatial():
    names=["legacy_0","wire_40_bias0","wire_40_bias2","wire_64_bias2"]
    fig=plt.figure(figsize=(17,6.5));fig.subplots_adjust(left=.03,right=.91,bottom=.08,top=.85,wspace=.10)
    for j,name in enumerate(names):
        ax=fig.add_subplot(1,4,j+1,projection="3d");m=read(name);polys=polygons(m);q=np.r_[m["qScaled"],m["tScaled"]]
        for z in [0.,12.7,25.4,38.1,50.8]:
            a=2*np.pi*z/50.8;rot=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
            pc=Poly3DCollection([np.c_[p@rot.T,np.full(len(p),z)] for p in polys],cmap="viridis",edgecolors="#243342",linewidths=.15,alpha=.93)
            pc.set_array(q);pc.set_clim(0,1);ax.add_collection3d(pc)
        z=np.linspace(0,50.8,161);a=2*np.pi*z/50.8
        for i in np.unique(m["edges"][m["tags"]=="wire"][:,:2]):
            x,y=m["points"][i]*1000;ax.plot(x*np.cos(a)-y*np.sin(a),x*np.sin(a)+y*np.cos(a),z,c="#c25b22",lw=.55,alpha=.65)
        ax.set(xlim=(-6,6),ylim=(-6,6),zlim=(0,50.8),xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",title=name.replace("_"," ")+" · "+f"\n{len(m['points'])} nodes/section")
        ax.set_box_aspect((12,12,34));ax.view_init(22,-60)
    fig.colorbar(pc,cax=fig.add_axes([.93,.2,.015,.58]),label="Transverse scaled Jacobian (not 3D cell metric)");fig.suptitle("Exact screw mapping: five actual cross-sections and helical wire boundary lines");fig.savefig(OUT/"wrapped_spatial.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)
def bareSpatial():
    fig=plt.figure(figsize=(10,5),layout="constrained")
    for j,name in enumerate(("bare_24","bare_64")):
        ax=fig.add_subplot(1,2,j+1,projection="3d");m=read(name);polys=polygons(m);q=np.r_[m["qScaled"],m["tScaled"]]
        for z in np.linspace(0,25.4,4):
            pc=Poly3DCollection([np.c_[p,np.full(len(p),z)] for p in polys],cmap="viridis",edgecolors="#243342",linewidths=.2);pc.set_array(q);pc.set_clim(0,1);ax.add_collection3d(pc)
        for i in m["edges"][m["tags"]=="pin"][::2,0]:
            x,y=m["points"][i]*1000;ax.plot([x,x],[y,y],[0,25.4],c="#c25b22",lw=.6)
        ax.set(xlim=(-8,8),ylim=(-8,8),zlim=(0,25.4),xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",title=name);ax.set_box_aspect((16,16,25.4))
    fig.colorbar(pc,ax=fig.axes,shrink=.65,label="Transverse scaled Jacobian");fig.savefig(OUT/"bare_spatial.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)
def exact():
    a=.00381;b=.008;L=.0254;U=.05;mu=.001;rho=1000;cp=4180;k=.6;q=5000
    r=np.linspace(a,b,30001);G=8*mu*U/(a*a+b*b-(b*b-a*a)/np.log(b/a));u=G/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/np.log(b/a))
    g=2*a*q/(rho*cp*U*(b*b-a*a));dT=(-a*q/k+rho*cp*g/k*cumulative_trapezoid(r*u,r,initial=0))/r
    theta=cumulative_trapezoid(dT,r,initial=0);theta-=trapezoid(theta*u*r,r)/trapezoid(u*r,r)
    return r,u,theta,G*L,g*L
def bareResults():
    r,u,theta,dp,bulk=exact();names=["bare_24","bare_40","bare_64"]
    fig,axes=plt.subplots(1,3,figsize=(14,4.3),layout="constrained")
    axes[0].plot(r*1000,u,c="k",lw=2,label="Exact radial");axes[1].plot(r*1000,theta,c="k",lw=2,label="Exact developed")
    metrics=[]
    for name in names:
        f=dict(np.load(OUT/(name+"_fields.npz")));row=json.loads((OUT/(name+".json")).read_text());rr=np.linalg.norm(f["points"],axis=1)
        axes[0].scatter(rr*1000,f["velocity"][:,2],s=5,alpha=.45,label=name);axes[1].scatter(rr*1000,f["theta"],s=5,alpha=.45,label=name)
        eu=np.sqrt(np.mean((f["velocity"][:,2]-np.interp(rr,r,u))**2))/np.sqrt(np.mean(np.interp(rr,r,u)**2));et=np.sqrt(np.mean((f["theta"]-np.interp(rr,r,theta))**2))/np.sqrt(np.mean(np.interp(rr,r,theta)**2))
        metrics.append(dict(name=name,velocityNodalRelativeL2=eu,thetaNodalRelativeL2=et,pressurePercentError=(row["pressureDropPa"]/dp-1)*100,wallExcessPercentError=(row["maxPinExcessK"]/theta[0]-1)*100,exactPressure=dp,exactBulk=bulk,exactWallExcess=theta[0]))
    for ax,label in zip(axes[:2],["Axial velocity (m/s)","Temperature above bulk (K)"]):ax.set(xlabel="Radius (mm)",ylabel=label);ax.legend(fontsize=8);ax.grid(alpha=.2)
    axes[2].plot([552,920,1984],[x["pressurePercentError"] for x in metrics],"o-",label="Pressure loss")
    axes[2].plot([552,920,1984],[x["wallExcessPercentError"] for x in metrics],"s-",label="Peak wall excess")
    axes[2].set(xlabel="Transverse quadratic nodes",ylabel="Signed error vs exact (%)");axes[2].grid(alpha=.2);axes[2].legend()
    fig.suptitle("002 bare annulus · fully developed laminar verification (not the 1 s transient)");fig.savefig(OUT/"bare_profiles.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)
    (OUT/"bare_exact_errors.json").write_text(json.dumps(metrics,indent=2))
def setup():
    fig,axs=plt.subplots(1,2,figsize=(10,5),layout="constrained")
    for ax,name,title,R,L,U,q in [(axs[0],"bare_24","002 bare annulus",8,25.4,.05,5000),(axs[1],"wire_64_bias2","004 wrapped pin",5.61,50.8,.8,50000)]:
        m=read(name);th=np.linspace(0,2*np.pi,361);ax.fill(R*np.cos(th),R*np.sin(th),color="#dceef8")
        for tag,col in [("pin","#b34f35"),("wire","#6b7280"),("duct","#284b63")]:
            ed=m["edges"][m["tags"]==tag];curves=edgeCurve(m["points"]*1000,ed,15)
            for i,c in enumerate(curves):ax.plot(c[:,0],c[:,1],color=col,lw=2,label=tag if i==0 else None)
        ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)",title=title+f"\nL={L:g} mm · U={U:g} m/s · q={q/1000:g} kW/m²");ax.legend(loc="lower right");ax.grid(alpha=.2)
    fig.suptitle("Steady developed BCs: fixed axial mass flux; no-slip all walls; pin heated; duct/wire adiabatic");fig.savefig(OUT/"setup.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)
if __name__=="__main__":
    meshPlot(["bare_24","bare_40","bare_64"],"bare_mesh_quality.png")
    meshPlot(["wire_40_bias0","wire_40_bias2","wire_64_bias2"],"wire_mesh_quality.png")
    spatial();bareSpatial();bareResults();setup()

def wrapResults():
    import matplotlib.tri as mtri
    from numericalResearch.meshing.quadraticBasis import q8Basis
    names=["legacy_1","wire_40_bias2","wire_64_bias2"];labels=["Legacy 944 T6","Biased 40 Q8/T6","Biased 64 Q8/T6"];rows=[];fields=[]
    for name in names:
        key=name+"_nu1e-06";m=read(name);f=dict(np.load(OUT/(key+"_fields.npz")));g=dict(np.load(OUT/(key+"_graph_fields.npz")));r=json.loads((OUT/(key+".json")).read_text());r.update(json.loads((OUT/(key+"_graph.json")).read_text()));rows.append(r)
        v=f["velocity"];q=m["quads"]
        if len(q):v=np.vstack((v,np.einsum("a,eai->ei",q8Basis(0.,0.),v[q])))
        fields.append((g["points"]*1000,g["tri"],v[:,2],np.linalg.norm(v[:,:2],axis=1),g["temperature"]))
    fig,axs=plt.subplots(3,3,figsize=(13,12),layout="constrained")
    for k,(label,unit) in enumerate([("Axial velocity","m/s"),("Crossflow magnitude","m/s"),("Historical graph temperature","K")]):
        lo=min(f[k+2].min() for f in fields);hi=max(f[k+2].max() for f in fields)
        for j,(xy,t,*v) in enumerate(fields):
            ax=axs[k,j];im=ax.tripcolor(mtri.Triangulation(xy[:,0],xy[:,1],t),v[k],shading="gouraud",vmin=lo,vmax=hi,cmap="viridis" if k<2 else "inferno");ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)",title=labels[j] if k==0 else label)
        fig.colorbar(im,ax=axs[k],label=f"{label} ({unit})",shrink=.8)
    fig.suptitle("004 · fully developed laminar, matched continuation; graph temperature on subtriangles")
    fig.savefig(OUT/"wrapped_fields.png",dpi=150,bbox_inches="tight",pad_inches=.15);plt.close(fig)
    fig,ax=plt.subplots(1,3,figsize=(13,4.5),layout="constrained");x=np.arange(3);cols=["#667085","#25877a","#0d5e8b"]
    times=[]
    for name in names:
        times.append(sum(json.loads((OUT/(name+f"_nu{nu:.0e}.json")).read_text())["elapsedSeconds"] for nu in [4e-6,2e-6,1e-6]))
    ax[0].bar(x,[r["pressureDropPa"] for r in rows],color=cols);ax[0].axhline(268.974651458,color="#b45309",ls="--",label="Archived 15104 T6");ax[0].set(ylabel="Pressure drop (Pa)");ax[0].legend(fontsize=8)
    ax[1].bar(x-.18,[r["graphMaxPinTemperatureK"]-293.15 for r in rows],.36,label="Historical graph");ax[1].bar(x+.18,[r["maxPinTemperatureK"]-293.15 for r in rows],.36,label="Quadratic weak form");ax[1].axhline(317.104872736-293.15,color="#b45309",ls="--",label="Archived fine thermal graph");ax[1].set(ylabel="Peak pin above inlet (K)");ax[1].legend(fontsize=7)
    ax[2].bar(x,times,color=cols);ax[2].set(ylabel="Complete continuation time (s)")
    for a in ax:a.set_xticks(x,labels,rotation=17,ha="right");a.grid(axis="y",alpha=.2)
    fig.suptitle("Matched 2D3C solver study · timings are local and overlapped, not production 3D speedup");fig.savefig(OUT/"wrapped_regression.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)
if __name__=="__main__":wrapResults()

def bareLegacyComparison():
    names=["bare_legacy_4x28","bare_24"];r,u,T,dp,bulk=exact()
    fig,axs=plt.subplots(2,2,figsize=(10,9),layout="constrained")
    for j,name in enumerate(names):
        m=read(name);pc=section(axs[0,j],m);axs[0,j].set_title(("Original 4×28 geometry, T6" if j==0 else "New curved Q8/T6")+f"\n{len(m['points'])} nodes")
        f=dict(np.load(OUT/(name+"_fields.npz")));rr=np.linalg.norm(f["points"],axis=1);label="Original geometry" if j==0 else "New curved geometry"
        axs[1,0].scatter(rr*1000,f["velocity"][:,2],s=8,alpha=.53,label=label);axs[1,1].scatter(rr*1000,f["theta"],s=8,alpha=.53,label=label)
    axs[1,0].plot(r*1000,u,c="k",lw=1.5,label="Exact");axs[1,1].plot(r*1000,T,c="k",lw=1.5,label="Exact")
    for ax,label in zip(axs[1],["Axial velocity (m/s)","Temperature above bulk (K)"]):ax.set(xlabel="Radius (mm)",ylabel=label);ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.colorbar(pc,ax=axs[0],shrink=.8,label="Minimum sampled curved scaled Jacobian")
    fig.suptitle("002 · matched steady solver; legacy polygonal vs new curved geometry")
    fig.savefig(OUT/"bare_legacy_comparison.png",dpi=170,bbox_inches="tight",pad_inches=.12);plt.close(fig)

if __name__=="__main__":bareLegacyComparison()
