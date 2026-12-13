"""Reproduce the rotationally periodic 3D prism refinement; all lengths SI."""
import argparse,json,time
from pathlib import Path
import numpy as np
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.periodicPrismFlow import PeriodicPrismFlow

def run(level: int, nt: int, mode: str, dt: float, end: float, out: Path) -> dict:
    """Build geometry and mesh, integrate the flow and save transient fields."""
    specs={1:(.0013,2),2:(.0008,3),3:(.0004,4),4:(.0002,5)}
    h,l=specs[level]
    # Define the concentric domain from physical dimensions and axial radius changes.
    g = annularDomain(
        innerRadius=0.00762,
        outerRadius=0.01270,
        length=0.02540,
        radiusChanges=((0.01016, 0.01016), (0.01524, 0.00762)),
    )
    # Configure the graded prism mesh.
    m = GradedAnnulusMesher(
        coreSpacing=h,
        layers=l,
        totalThickness=.00035,
        growth=1.25,
        angularPoints=nt,
        symmetricDiagonals=True,
    )
    # Configure the historical full-stencil periodic solver.
    start = time.time()
    s = PeriodicPrismFlow(g, m, mode=mode, dt=dt, heat=20000.0, speed=0.05)
    hist = []
    U = []
    T = []
    P = []
    if dt<=0 or abs(round(end/dt)*dt-end)>1e-10:
        raise ValueError('Timestep must divide end')
    # Time integration and snapshot sampling.
    for j in range(round(end/dt)):
        s.step()
        if (j+1)%max(1,round(.1/dt))==0 or j==round(end/dt)-1:
            hist.append(s.metrics())
            u,t,p=s.fullFields()
            U.append(u)
            T.append(t)
            P.append(p)
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    name=f'L{level}_A{nt}_{mode}_{dt:g}'
    # Export fields and numerical diagnostics.
    np.savez_compressed(out/(name+'.npz'),points=s.fullPoints,cells=s.fullCells,r=s.r,z=s.z,times=[x['t'] for x in hist],velocity=U,T=T,p=P)
    data=dict(level=level,angular=nt,mode=mode,dt=dt,fullNodes=len(s.fullPoints),cells=len(s.fullCells),independentNodes=s.n,quality=s.quality,history=hist,seconds=time.time()-start)
    (out/(name+'.json')).write_text(json.dumps(data,indent=2))
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--level',type=int,choices=[1,2,3,4],required=True)
    p.add_argument('--angular',type=int,required=True)
    p.add_argument('--mode',choices=['laminar','sst'],required=True)
    p.add_argument('--dt',type=float,default=.02)
    p.add_argument('--end',type=float,default=1.)
    p.add_argument('--output',type=Path,default=Path('refined-results'))
    a=p.parse_args()
    print(run(a.level,a.angular,a.mode,a.dt,a.end,a.output)['history'][-1])
