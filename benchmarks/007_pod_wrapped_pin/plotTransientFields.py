"""Postprocess the two transient SST field archives without rerunning CFD.

Read actual saved fields, use matched physical times and common color scales.
Turbulence quantities are modeled URANS fields, not resolved eddies.
"""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"transientResults"

def run(source=SOURCE):
    source=Path(source)
    a=np.load(source/"cartesian"/"fields.npz");b=np.load(source/"pod"/"fields.npz")
    assert np.array_equal(a["cells"],b["cells"]) and np.allclose(a["points"],b["points"],rtol=0,atol=1e-14)
    common,ia,ib=np.intersect1d(a["steps"],b["steps"],return_indices=True)
    if len(common)<2:raise ValueError("No common accepted trajectory samples")
    assert np.allclose(a["times"][ia],b["times"][ib])
    p=a["points"];n=np.count_nonzero(p[:,2]==p[:,2].min());nz=len(p)//n
    tri=a["cells"].reshape(-1,nz-1,6)[:,0,:3]
    z=3*(nz-1)//4;ids=np.arange(z*n,(z+1)*n)
    t=mtri.Triangulation(1000*p[ids,0],1000*p[ids,1],tri)
    chosen=np.unique(np.linspace(1,len(common)-1,4,dtype=int))
    for key,units in (("k","m²/s²"),("omega","1/s"),("temperature","K above inlet"),("velocity","m/s axial")):
        f=a[key][ia[chosen]][:,ids].copy();g=b[key][ib[chosen]][:,ids].copy()
        if key=="temperature":f-=293.15;g-=293.15
        if key=="velocity":f=f[...,2];g=g[...,2]
        if key=="omega":
            f=np.log10(np.maximum(f,1e-10));g=np.log10(np.maximum(g,1e-10));units="log10(1/s)"
        mn=float(min(f.min(),g.min()));mx=float(max(f.max(),g.max()))
        if mx==mn:mx=mn+1e-12
        d=g-f;err=max(float(np.abs(d).max()),1e-15)
        fig,axes=plt.subplots(3,len(chosen),figsize=(3.2*len(chosen),8),layout="constrained",squeeze=False)
        for j,idx in enumerate(chosen):
            for i,(field,label) in enumerate(zip((f,g,d),("Cartesian SST","POD SST","POD minus Cartesian"))):
                ax=axes[i,j];im=ax.tripcolor(t,field[j],shading="gouraud",vmin=-err if i==2 else mn,vmax=err if i==2 else mx,cmap="RdBu_r" if i==2 else "viridis")
                ax.set_aspect("equal");ax.set_title(f"{a['times'][ia[idx]]*1000:.1f} ms");ax.set(xlabel="x (mm)",ylabel=label if j==0 else "")
                if j==len(chosen)-1:fig.colorbar(im,ax=axes[i,:],shrink=.65,label=units)
        fig.suptitle(f"{key} at z = {p[ids[0],2]*1000:.2f} mm; common scale per field")
        fig.savefig(source/f"{key}_evolution.png",dpi=170);plt.close(fig)
    report=json.loads((source/"comparison.json").read_text())
    errs=[x for x in report["errors"] if x["heldOut"]]
    if errs:
        print("HELD_OUT_MAX_ERRORS_PERCENT",json.dumps({key:100*max(x[key] for x in errs) for key in errs[0] if key.endswith("RelativeL2")}))
    return report

if __name__=="__main__":run()
