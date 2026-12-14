"""Offline mass-weighted snapshot POD study for benchmark 004.

Run directly after 004 has produced the three fields.npz files. To reuse
the verified Actions archives, extract them into SOURCE. This is a basis
compression and axial interpolation study, not an online Galerkin ROM.
"""
from pathlib import Path
import json
import numpy as np
from scipy.interpolate import CubicSpline
from numericalResearch.reduction.pod import fitPod,reconstructPod

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"004_heated_wrapped_pin"/"results"
OUTPUT=HERE/"podResults"
CASES=("laminar","prescribed_sst","k_omega_sst")
RANK_TOLERANCE=1e-12


def analyze(source=SOURCE):
    files=[np.load(Path(source)/case/"fields.npz") for case in CASES]
    p=files[0]["points"];n=int(np.count_nonzero(p[:,2]==p[0,2]));nz=len(p)//n
    tri=files[0]["cells"].reshape(-1,nz-1,6)[:,0,:3]
    q=p[:n,:2];a,b,c=q[tri].transpose(1,0,2);u=b-a;v=c-a
    area=.5*(u[:,0]*v[:,1]-u[:,1]*v[:,0])
    mass=np.bincount(tri.ravel(),weights=np.repeat(area/3,3),minlength=n);mass/=mass.sum()
    if np.any(mass<=0):raise ValueError("Nonpositive nodal section mass")
    for f in files:
        if not np.array_equal(f["cells"],files[0]["cells"]) or not np.allclose(f["points"],p,rtol=0,atol=1e-14):
            raise ValueError("Incompatible reference mesh")
    z=p.reshape(nz,n,3)[:,0,2];angle=2*np.pi*(z-z[0])/(z[-1]-z[0]);c=np.cos(angle)[:,None];s=np.sin(angle)[:,None]
    def snapshots(key):
        use=files if key not in ("k","omega") else files[1:]
        values=[]
        for f in use:
            v=f["velocity" if key=="velocityRotating" else key].reshape(nz,n,-1).copy()
            if key=="velocityRotating":
                x,y=v[:,:,0].copy(),v[:,:,1].copy();v[:,:,0]=c*x+s*y;v[:,:,1]=-s*x+c*y
            if key=="temperature":v-=293.15
            values.append(v)
        return np.concatenate(values),len(use)

    def study(X,ns,holdout):
        weight=np.repeat(np.sqrt(mass),X.shape[-1])
        Y=X.reshape(len(X),-1)*weight
        train=np.tile(np.arange(nz)%2==0,ns) if holdout else np.ones(len(X),bool)
        test=~train if holdout else train
        avg,V,sig=fitPod(Y[train],min(Y[train].shape))
        rank=int(np.count_nonzero(sig>sig[0]*RANK_TOLERANCE));m=(rank+1)//2
        V=V[:,:m];R=reconstructPod(Y[test],avg,V);err=R-Y[test];norm=np.linalg.norm
        denominator=np.linalg.norm(Y[test],axis=1);valid=denominator>1e-12*np.linalg.norm(Y,axis=1).max()
        result=dict(trainingSnapshots=int(train.sum()),testSnapshots=int(test.sum()),rank=rank,modes=m,
            retainedEnergy=float(np.sum(sig[:m]**2)/np.sum(sig**2)),relativeL2=float(norm(err)/max(norm(Y[test]),1e-30)),
            relativeFluctuationL2=float(norm(err)/max(norm(Y[test]-avg),1e-30)),
            maxNonzeroSnapshotRelativeL2=float((np.linalg.norm(err,axis=1)[valid]/denominator[valid]).max()))
        if holdout:
            coefficients=((Y[train]-avg)@V).reshape(ns,-1,m)
            interp=np.stack([CubicSpline(z[::2],a,axis=0)(z[1::2]) for a in coefficients]).reshape(-1,m)
            pred=interp@V.T+avg
            linear=(.5*(Y.reshape(ns,nz,-1)[:,0:-1:2]+Y.reshape(ns,nz,-1)[:,2::2])).reshape(len(Y[test]),-1)
            result.update(cubicModalInterpolationL2=float(norm(pred-Y[test])/max(norm(Y[test]),1e-30)),
                directLinearInterpolationL2=float(norm(linear-Y[test])/max(norm(Y[test]),1e-30)))
        return result,sig

    rows=[];spectra={}
    for key in ("velocity","velocityRotating","staticPressure","temperature","k","omega"):
        X,ns=snapshots(key);full,sig=study(X,ns,False);held,_=study(X,ns,True)
        rows.append(dict(field=key,components=X.shape[-1],full=full,holdout=held));spectra[key]=sig
    return dict(sectionNodes=n,sectionTriangles=len(tri),axialStations=nz,rankRelativeTolerance=RANK_TOLERANCE,results=rows),spectra


def run():
    import matplotlib.pyplot as plt
    result,spectra=analyze();OUTPUT.mkdir(parents=True,exist_ok=True)
    (OUTPUT/"podSummary.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    for name in ("velocity","velocityRotating","staticPressure","temperature"):
        sig=spectra[name];tail=np.cumsum(sig[::-1]**2)[::-1]
        ax.semilogy(np.arange(len(sig)),np.sqrt(tail/np.sum(sig**2)),label=name)
    ax.set(xlabel="Retained modes",ylabel="Training fluctuation projection error",ylim=(1e-14,1))
    ax.grid(True,which="both",alpha=.25);ax.legend();fig.savefig(OUTPUT/"podSpectrum.png",dpi=160);plt.close(fig)
    print(json.dumps(result,indent=2))
    return result

if __name__=="__main__":run()
