"""Run the matched triangular/prism stepped annulus with the public mesh objects."""
import json,time
from pathlib import Path
import numpy as np
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.projectedFlow import ProjectedFlow

import argparse

# Inputs: SI geometry, mesh resolution, material, solver and sampling.
CASE = {
    "status": "research_comparison",
    "geometry": {"a": 0.00762, "b": 0.0127, "c": 0.01016, "length": 0.0254, "z0": 0.01016, "z1": 0.01524},
    "heat": 20000,
    "speed": 0.05,
    "endTime": 1,
    "growth": 1.25,
    "levels": [[0.002, 1, 0.00035, 12], [0.0013, 2, 0.00035, 16], [0.0008, 3, 0.00035, 24], [0.0004, 4, 0.00035, 32], [0.0002, 5, 0.00035, 48], [0.0001, 6, 0.00035, 64]],
    "note": "Level rows: core spacing, inflation layer count, total inflation thickness, circumferential divisions. Mirror grading at all radial and axial partition ends. No fixed-topology helical sweep through the step.",
}


def runGradedStep(cfg: dict, d: int, level: int, mode: str, dt: float, out: Path, symmetric: bool = False) -> dict:
    """Create mesh, integrate the selected model and save its fields."""
    # Geometry and discretization.
    geometry = cfg['geometry']
    g = annularDomain(
        innerRadius=geometry['a'],
        outerRadius=geometry['b'],
        length=geometry['length'],
        radiusChanges=((geometry['z0'], geometry['c']), (geometry['z1'], geometry['a'])),
    )
    h,l,H,nt=cfg['levels'][level]
    m = GradedAnnulusMesher(coreSpacing=h, layers=l, totalThickness=H,
                           growth=cfg['growth'], angularPoints=nt, symmetricDiagonals=symmetric)
    mesh=m.mesh(g,d)
    _,_,_,r,z=m.arrays(g,d)
    # Solver and physical conditions.
    begin=time.time()
    s = ProjectedFlow(g, mesh, mode=mode, speed=cfg['speed'], heat=cfg['heat'], dt=dt)
    hist=[]
    uu=[]
    TT=[]
    pp=[]
    end=cfg['endTime']
    steps=round(end/dt)
    if abs(steps*dt-end)>1e-10:
        raise ValueError('Timestep must divide end')
    # Integrate the model or solve each refinement level.
    for j in range(steps):
        s.step()
        if (j+1)%max(1,round(.1/dt))==0 or j==steps-1:
            hist.append(s.metrics())
            uu.append(s.u.copy())
            TT.append(s.T.copy())
            pp.append(s.p.copy())
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    name=f'{d}d_{level}_{mode}_{dt:g}'+('_symmetric' if symmetric else '')
    # Postprocess and persist numerical evidence.
    np.savez_compressed(out/(name+'.npz'),points=s.e.p,cells=s.e.c,r=r,z=z,times=[x['t'] for x in hist],velocity=uu,T=TT,p=pp)
    data=dict(dim=d,level=level,mode=mode,dt=dt,symmetric=symmetric,heat=cfg['heat'],points=s.e.n,cells=len(s.e.c),radial=len(r)-1,axial=len(z)-1,angular=nt if d==3 else 0,firstHeight=H/np.sum(cfg['growth']**np.arange(l)),layers=l,volume=s.e.mass.sum(),heatedArea=s.weights['heated'].sum(),history=hist,seconds=time.time()-begin,quality=mesh.metrics)
    (out/(name+'.json')).write_text(json.dumps(data,indent=2))
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimension', type=int, choices=[2, 3], required=True)
    parser.add_argument('--level', type=int, choices=range(6), required=True)
    parser.add_argument('--mode', choices=['laminar', 'sst'], required=True)
    parser.add_argument('--dt', type=float, default=.02)
    parser.add_argument('--symmetric', action='store_true')
    parser.add_argument('--output', type=Path, default=Path('graded-results'))
    args = parser.parse_args()
    print(runGradedStep(CASE, args.dimension, args.level, args.mode, args.dt, args.output, args.symmetric)['history'][-1])
