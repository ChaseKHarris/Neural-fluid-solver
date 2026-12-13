"""Run a compact rotationally periodic 3D stepped-annulus refinement."""
import argparse,json,time
from pathlib import Path
import numpy as np
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.compactPeriodicPrismFlow import CompactPeriodicPrismFlow

def run(level: int, nt: int, mode: str, dt: float, end: float, out: Path) -> dict:
    """Build geometry and mesh, integrate the flow and save transient fields."""
    specs={2:(.0008,3),3:(.0004,4),4:(.0002,5),5:(.0001,6)}
    if dt<=0 or end<=0 or abs(round(end/dt)*dt-end)>1e-10:
        raise ValueError('Invalid timestep or duration')
    h,l=specs[level]
    # Define the concentric domain from physical dimensions and axial radius changes.
    g = annularDomain(
        innerRadius=0.00762,
        outerRadius=0.01270,
        length=0.02540,
        radiusChanges=((0.01016, 0.01016), (0.01524, 0.00762)),
    )
    m=GradedAnnulusMesher(
        coreSpacing=h,
        layers=l,
        totalThickness=.00035,
        growth=1.25,
        angularPoints=nt,
        symmetricDiagonals=True,
    )
    start=time.time()
    s=CompactPeriodicPrismFlow(g, m, mode=mode, dt=dt, heat=20000.0, speed=0.05)
    hist=[]
    U=[]
    T=[]
    P=[]
    K=[]
    W=[]
    # Time integration and snapshot sampling.
    for j in range(round(end/dt)):
        s.step()
        if (j+1)%max(1,round(.1/dt))==0 or j==round(end/dt)-1:
            d=s.metrics()
            hist.append(d)
            U.append(s.u.copy())
            T.append(s.T.copy())
            P.append(s.p.copy())
            K.append(s.k.copy())
            W.append(s.omega.copy())
            print(d,flush=True)
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    name=f'L{level}_A{nt}_{mode}_{dt:g}'
    # Export fields and numerical diagnostics.
    np.savez_compressed(out/(name+'.npz'),points=s.repPoints,r=s.r,z=s.z,times=[x['t'] for x in hist],velocity=U,T=T,p=P,k=K,omega=W,mass=s.mass,angular=nt,stencilPoints=s.e.p,stencilCells=s.e.c,periodicMap=s.map,representativeIds=s.mid)
    data=dict(level=level,angular=nt,mode=mode,dt=dt,fullNodes=s.fullNodeCount,cells=s.fullCount,independentNodes=s.n,quality=s.quality,history=hist,seconds=time.time()-start,maxRelativeLinearResidual=s.linearResidual,luFallbacks=s.fallbacks,solveCalls=s.solveCalls)
    (out/(name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--level',type=int,choices=[2,3,4,5],required=True)
    p.add_argument('--angular',type=int,required=True)
    p.add_argument('--mode',choices=['laminar','sst'],required=True)
    p.add_argument('--dt',type=float,default=.02)
    p.add_argument('--end',type=float,default=1.)
    p.add_argument('--output',type=Path,default=Path('compact-results'))
    a=p.parse_args()
    run(a.level,a.angular,a.mode,a.dt,a.end,a.output)
