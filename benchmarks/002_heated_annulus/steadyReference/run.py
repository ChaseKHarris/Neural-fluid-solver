"""Steady laminar bare-annulus verification, original benchmark 002 inputs."""
from pathlib import Path
import json,time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numericalResearch.solvers.steadyAnnularEnergy import solveSteadyAnnularEnergy,gradedRadius
H=Path(__file__).resolve().parent
def run():
    a,b,L=.00381,.008,.0254
    records=[];fields={}
    for nr,nz in [(16,32),(32,32),(64,32),(64,64),(64,128),(128,128),(128,256),(32,256),(64,256),(128,64),(256,256),(256,512)]:
        t=time.perf_counter();rE=gradedRadius(a,b,nr,2.5);zE=L*np.linspace(0,1,nz+1)**2
        r,z,T,u,g,m=solveSteadyAnnularEnergy(a,b,L,.05,1000,.001,.6,4180,5000,rE,zE)
        m.update(nr=nr,nz=nz,nodes=len(r)*len(z),seconds=time.perf_counter()-t)
        records.append(m);fields[nr,nz]=(r,z,T,u,g,rE,zE);print(m,flush=True)
        (H/'results.json').write_text(json.dumps(records,indent=2,default=float))
    fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained')
    for key in [(16,32),(64,128),(256,512)]:
        r,z,T,u,g,rE,zE=fields[key];ax[0].plot(z*1000,T[:,0],label=str(key));ax[1].plot(z*1000,g/8333.333,label=str(key))
    ax[0].set(xlabel='z (mm)',ylabel='Wall temperature rise (K)');ax[1].set(xlabel='z (mm)',ylabel='Recovered gradient / target',ylim=(.8,1.2));ax[0].legend();ax[1].axhline(1,c='k',ls='--')
    ax[2].loglog([m['nodes'] for m in records],[m['gradientRelativeL2'] for m in records],'o-',label='Wall gradient L2');ax[2].loglog([m['nodes'] for m in records],[m['energyError'] for m in records],'s-',label='Physical energy closure');ax[2].set(xlabel='Nodes',ylabel='Relative error');ax[2].legend();fig.savefig(H/'convergence.png',dpi=150)
    r,z,T,u,g,rE,zE=fields[64,128];fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained');ax[0].pcolormesh(zE*1000,rE*1000,np.zeros((len(rE)-1,len(zE)-1)),edgecolors='#246b88',linewidth=.35,cmap='Greys');ax[0].set(xlim=(0,3),ylim=(a*1000,(a+.0005)*1000),xlabel='z (mm)',ylabel='r (mm)',title='Wall / inlet cell detail (64 × 128)');im=ax[1].pcolormesh(z*1000,r*1000,T.T,shading='auto');fig.colorbar(im,ax=ax[1],label='Temperature rise (K)');ax[1].set(xlabel='z (mm)',ylabel='r (mm)',title='Computed steady temperature');fig.savefig(H/'mesh_and_field.png',dpi=150)
if __name__=='__main__':run()
