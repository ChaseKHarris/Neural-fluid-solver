"""Uncontacted modal and first-gap-closure screen, separate from CFD."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from numericalResearch.structures.beam import BeamConfig, BeamModel

INCH=.0254
L=156*INCH
PITCH=7.42*INCH
D=.00762
WIRE=GAP=.0015
E=193e9
RHO=8000.
RHO_WATER=1000.
ZETA=.02
AREA=np.pi*D**2/4
INERTIA=np.pi*D**4/64

def contacts():
    # Start phase halfway between faces at the bottom. Only at the
    # wire/face alignment stations; no restraint on bare-pin surfaces.
    j=np.arange(int(np.floor(6*L/PITCH+.5)))
    angle=j*np.pi/3
    return (j+.5)*PITCH/6,j%6,np.column_stack((np.cos(angle),np.sin(angle)))

def interpolate(x,Z,modes):
    j=np.clip(np.searchsorted(x,Z,side="right")-1,0,len(x)-2)
    h=x[j+1]-x[j];u=(Z-x[j])/h
    shape=np.column_stack((1-3*u*u+2*u**3,h*(u-2*u*u+u**3),3*u*u-2*u**3,h*(-u*u+u**3)))
    ids=2*j[:,None]+np.arange(4)
    return np.einsum("zi,zim->zm",shape,modes[ids])

def model(elements,count,added):
    # A rectangular surrogate encodes circular A and I in the reusable
    # one-plane beam assembly only; copy it into both transverse directions.
    depth=np.sqrt(12*INERTIA/AREA)
    b=BeamModel(BeamConfig(length=L,width=AREA/depth,depth=depth,
        youngsModulus=E,density=RHO+added*RHO_WATER,elements=elements))
    free=np.arange(1,2*len(b.x))  # pin the base displacement, not its rotation
    ix=np.ix_(free,free)
    K,M=b._K[ix],b._M[ix]
    vals,phi=eigh(K,M,subset_by_index=(0,count-1))
    rigid=np.empty(2*len(b.x));rigid[::2]=b.x;rigid[1::2]=1.
    assert abs(vals[0]) < vals[1]*1e-3 and np.all(vals[1:]>0),vals[:3]
    rigid/=np.sqrt(rigid@b._M@rigid)
    modes=np.zeros((len(rigid),count)); modes[free,1:]=phi[:,1:];modes[:,0]=rigid
    # Consistent load vector for a uniform lateral load totaling one newton.
    h=L/elements
    load=np.zeros_like(rigid)
    for j in range(elements):
        load[2*j:2*j+4]+=np.array([h/2,h*h/12,h/2,-h*h/12])/L
    return b.x,np.r_[0.,np.sqrt(vals[1:])/(2*np.pi)],modes,load

def response(elements,count,added,f,z):
    x,fn,P,F=model(elements,count,added)
    w=2*np.pi*f[:,None];wn=2*np.pi*fn
    den=wn**2-w*w+2j*ZETA*w*wn
    H=((P.T@F)[None,:]/den)@interpolate(x,z,P).T
    return fn,H

def main():
    out=Path(__file__).parent/"results";out.mkdir(exist_ok=True)
    z,face,n=contacts()
    assert len(z)==126 and np.all(z<L) and np.allclose(np.bincount(face),21)
    f=np.geomspace(.035,40.,1350)
    dry,H=response(120,32,0.,f,z)
    wet,Hw=response(120,32,1.,f,z)
    reference=brentq(lambda b:np.tan(b)-np.tanh(b),3.5,4.3)
    exact=reference**2/(2*np.pi*L**2)*np.sqrt(E*INERTIA/(RHO*AREA))
    assert abs(dry[1]/exact-1)<1e-5
    _,Hc=response(90,24,0.,f,z)
    envelopes=lambda u:GAP/np.max(abs(u),axis=1)
    conv=float(np.max(np.abs(envelopes(Hc)/envelopes(H)-1)))
    assert conv<.01,conv
    fixed_x=abs(H*n[:,0])
    best=envelopes(H);wet_best=envelopes(Hw)
    fixed=GAP/np.max(fixed_x,axis=1)
    # Near zero frequency the nonzero rigid-mode compliance dominates.
    J=(RHO*AREA)*L**3/3
    rigid_amp=z[None,:]*(L/2)/(J*(2*np.pi*f[:,None])**2)
    assert np.max(abs(abs(H[0])-rigid_amp[0]))/rigid_amp[0,-1]<.01
    rigid_limit=envelopes(rigid_amp)
    angle=np.linspace(0,2*np.pi,361)
    ray=np.maximum(0,np.column_stack((np.cos(angle),np.sin(angle)))@n.T)
    ix=np.argmax(ray*z[None,:]/L,axis=1)
    top_close=GAP/np.max(ray*z[None,:]/L,axis=1)
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"axes.titleweight":"bold"})
    fig,ax=plt.subplots(3,1,figsize=(7.4,10.7),layout="constrained")
    fig.suptitle("156-inch wrapped pin: first-contact screen\nBottom pinned • top free • no wire stiffness or mass",fontsize=17,fontweight="bold",color="#173042")
    color=["#105f7f","#ad542c","#427e68","#735890","#827044","#4d70ae"]
    for k in range(6):
        i=(face==k)&(z<2*PITCH)
        ax[0].scatter(z[i]/INCH,face[i]+1,color=color[k],s=39)
    ax[0].set(xlabel="Elevation above base (in), first two turns shown",ylabel="Hex face",yticks=np.arange(1,7),title="1   Wire-only contact stations")
    ax[1].loglog(f,best,label="Dry, force along governing face normal",c=color[0],lw=2)
    ax[1].loglog(f,wet_best,label="Illustrative water added mass",c=color[1],lw=1.7)
    ax[1].loglog(f,rigid_limit,ls=":",label="Rigid tilt alone (dry)",c="#536170")
    for fn in dry[1:6]:
        ax[1].axvline(fn,color="#A9B5BF",lw=.7,alpha=.7)
    ax[1].set(xlabel="Forcing frequency (Hz)",ylabel="Total lateral force at\nfirst gap closure (N)",title="2   Rigid tilt at low frequency, bending resonances above it")
    ax[1].legend(frameon=False,fontsize=9)
    ax[2].plot(np.degrees(angle),top_close*1e3,c=color[0],lw=2)
    ax[2].set(xlim=(0,360),xticks=np.arange(0,361,60),xlabel="Tilt direction in plan (deg)",ylabel="Top translation\nat first contact (mm)",title="3   First wire contact under rigid-body tilt")
    for a in ax:a.grid(alpha=.20,which="major")
    fig.savefig(out/"pin-modal-closure.png",dpi=160)
    plt.close(fig)

    fig,ax=plt.subplots(2,1,figsize=(7.4,8.2),layout="constrained")
    fig.suptitle("Where the wire closes first",fontsize=17,fontweight="bold",color="#173042")
    freqs=[.10,dry[1],dry[2]]
    for tt,co in zip(freqs,color):
        k=np.argmin(abs(f-tt))
        ax[0].plot(z/INCH,abs(H[k])*1e3,label=f"{f[k]:.2f} Hz",c=co)
    ax[0].set(xlabel="Elevation (in)",ylabel="Approach amplitude\n(mm per N total force)",title="4   Contact-normal drive: response along the span")
    ax[0].legend(frameon=False)
    ratio=np.clip(fixed_x/(GAP),1e-3,1e4)
    im=ax[1].pcolormesh(f,z/INCH,ratio.T,norm=LogNorm(vmin=1e-3,vmax=1e4),cmap="cividis",shading="auto")
    ax[1].set(xscale="log",xlabel="Forcing frequency (Hz)",ylabel="Elevation (in)",title="5   Fixed lateral direction: gap fraction per newton")
    fig.colorbar(im,ax=ax[1],label="Pre-contact approach / gap per N")
    fig.savefig(out/"pin-elevation-screen.png",dpi=160)
    plt.close(fig)
    with (out/"closure-force.csv").open("w",newline="") as fp:
        w=csv.writer(fp);w.writerow(["frequency_Hz","dry_first_closure_N","wet_example_first_closure_N","dry_fixed_x_first_closure_N"]);w.writerows(zip(f,best,wet_best,fixed))
    with (out/"contact-stations.csv").open("w",newline="") as fp:
        w=csv.writer(fp);w.writerow(["z_m","face","normal_x","normal_y","gap_m"]);w.writerows(zip(z,face+1,n[:,0],n[:,1],np.full(len(z),GAP)))
    picks={}
    for name,target in (("0.1_Hz",.1),("first_elastic",dry[1]),("second_elastic",dry[2])):
        k=int(np.argmin(abs(f-target)));j=int(np.argmax(abs(H[k])))
        picks[name]=dict(f_Hz=float(f[k]),force_N=float(best[k]),face=int(face[j]+1),elevation_in=float(z[j]/INCH))
    report=dict(length_m=L,pitch_m=PITCH,turns=L/PITCH,contacts=int(len(z)),gap_m=GAP,
        dry_modes_Hz=dry[:9].tolist(),wet_example_modes_Hz=wet[:9].tolist(),first_bending_closed_form_Hz=exact,
        max_threshold_mesh_and_mode_sensitivity=conv,top_closure_mm=[float(top_close.min()*1000),float(top_close.max()*1000)],sample_thresholds=picks)
    (out/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
