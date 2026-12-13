"""Run the matched triangular/prism stepped annulus with the public mesh objects."""
import json,time
from pathlib import Path
import numpy as np
from numericalResearch.geometry.steppedAnnulus import StepGeometry
from numericalResearch.meshing.steppedMesh import GradedStepMesher
from numericalResearch.solvers.projectedFlow import ProjectedFlow

def runGradedStep(cfg,d,level,mode,dt,out,symmetric=False):
    g=StepGeometry(**cfg['geometry']); h,l,H,nt=cfg['levels'][level]
    m=GradedStepMesher(h,l,H,cfg['growth'],nt,symmetric)
    mesh=m.mesh(g,d); _,_,_,r,z=m.arrays(g,d)
    begin=time.time();s=ProjectedFlow(g,mesh,mode,cfg['speed'],cfg['heat'],dt);hist=[];uu=[];TT=[];pp=[]
    end=cfg['endTime'];steps=round(end/dt)
    if abs(steps*dt-end)>1e-10:raise ValueError('Timestep must divide end')
    for j in range(steps):
        s.step()
        if (j+1)%max(1,round(.1/dt))==0 or j==steps-1:
            hist.append(s.metrics());uu.append(s.u.copy());TT.append(s.T.copy());pp.append(s.p.copy())
    out=Path(out);out.mkdir(parents=True,exist_ok=True);name=f'{d}d_{level}_{mode}_{dt:g}'+('_symmetric' if symmetric else '')
    np.savez_compressed(out/(name+'.npz'),points=s.e.p,cells=s.e.c,r=r,z=z,times=[x['t'] for x in hist],velocity=uu,T=TT,p=pp)
    data=dict(dim=d,level=level,mode=mode,dt=dt,symmetric=symmetric,heat=cfg['heat'],points=s.e.n,cells=len(s.e.c),radial=len(r)-1,axial=len(z)-1,angular=nt if d==3 else 0,firstHeight=H/np.sum(cfg['growth']**np.arange(l)),layers=l,volume=s.e.mass.sum(),heatedArea=s.weights['heated'].sum(),history=hist,seconds=time.time()-begin,quality=mesh.metrics)
    (out/(name+'.json')).write_text(json.dumps(data,indent=2));return data
