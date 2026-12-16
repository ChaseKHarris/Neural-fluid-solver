"""Plot measured annular volume fields and the independent 2D reference."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import reference,a,b,L,U,uexact
from numericalResearch.meshing.quadraticBasis import q8Basis
H=Path(__file__).resolve().parent; O=H/'results'
rows=[json.loads(p.read_text()) for p in O.glob('*.json')]
rows=[x for x in rows if 'galerkin' in x and not x.get('rethermalOnly')]
def series(mode,flag=None):
    return sorted([r for r in rows if r['mode']==mode and (flag is None or r.get('quadraticStrongResidual',False)==flag)],key=lambda r:r['nodes'])
fine=series('exact-velocity')[-1]
d=np.load(O/(fine['name']+'_galerkin.npz'));xy=d['sectionPoints'];z=d['z'];quads=d['quads'];qT=d['temperature'].reshape(len(z),len(xy))-293.15
r2,z2,T2,u2,_,_=reference()
fig,ax=plt.subplots(1,3,figsize=(15,4.6),layout='constrained')
# Draw the actual curved Q8 edges, not straight corner chords.
t=np.linspace(-1,1,13)
for c in quads:
    for rs in [(-np.ones(len(t)),t),(np.ones(len(t)),t),(t,-np.ones(len(t))),(t,np.ones(len(t)))]:
        w=np.array([q8Basis(r,s) for r,s in zip(*rs)])@xy[c]
        ax[0].plot(w[:,0]*1e3,w[:,1]*1e3,c='#24485d',lw=.37)
ax[0].set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)',title='Actual curved transverse elements')
r=np.linalg.norm(xy,axis=1);ids=np.flatnonzero((abs(xy[:,1])<1e-10)&(xy[:,0]>0));ids=ids[np.argsort(r[ids])]
rr=r[ids]
for rad in rr:ax[1].plot([0,z[::2][-1]*1e3],[rad*1e3]*2,c='#24485d',lw=.35)
for zi in z:ax[1].plot([a*1e3,b*1e3],[zi*1e3]*2) if False else ax[1].plot([zi*1e3]*2,[a*1e3,b*1e3],c='#24485d',lw=.35)
ax[1].set(xlim=(0,2.5),ylim=(a*1e3,(a+.001)*1e3),xlabel='z (mm)',ylabel='r (mm)',title='Inlet / heated-wall nodes (zoom)')
im=ax[2].pcolormesh(z*1e3,rr*1e3,qT[:,ids].T,shading='auto',cmap='inferno');fig.colorbar(im,ax=ax[2],label='Temperature rise (K)')
ax[2].set(xlabel='z (mm)',ylabel='r (mm)',title='Solved 3D energy field, prescribed flow')
fig.suptitle(f"Benchmark 002 — {fine['nt']} × {fine['nr']} × {fine['nz']} curved quadratic volume mesh");fig.savefig(H/'mesh_and_field.jpg',dpi=155);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(14,4.4),layout='constrained');ax[0].plot(z2*1e3,T2[:,0],c='k',lw=2,label='2D reference')
ax[1].plot(r2*1e3,uexact(np.column_stack((r2,0*r2,0*r2)))[:,2]*1e3,c='k',lw=2,label='Analytical')
for mode,flag,label in [('exact-velocity',None,'3D energy only'),('coupled',False,'Original stabilization'),('coupled',True,'Corrected, zero traction'),('developed-traction',True,'Corrected, matched traction')]:
    v=series(mode,flag)
    if not v:continue
    x=v[-1];f=np.load(O/(x['name']+'_galerkin.npz'));p=f['sectionPoints'];zz=f['z'];rad=np.linalg.norm(p,axis=1);pids=np.flatnonzero((abs(p[:,1])<1e-10)&(p[:,0]>0));pids=pids[np.argsort(rad[pids])];T=f['temperature'].reshape(len(zz),len(p))-293.15;vel=f['velocity'].reshape(len(zz),len(p),3)
    ax[0].plot(zz*1e3,T[:,pids[0]],'--',label=label);ax[1].plot(rad[pids]*1e3,vel[np.argmin(abs(zz-L/2)),pids,2]*1e3,'--',label=label)
    ax[2].loglog([x['nodes'] for x in v],[x['galerkin']['gradientRelativeL2']*100 for x in v],'o-',label=label)
ax[0].set(xlabel='z (mm)',ylabel='Pin-wall rise (K)',title='Wall temperature');ax[1].set(xlabel='r (mm)',ylabel='Axial velocity (mm/s)',title='Midspan velocity');ax[2].axhline(1,color='k',ls=':',label='1% gradient gate');ax[2].set(xlabel='3D nodes',ylabel='Wall-gradient L2 error (%)',title='Direct wall-flux recovery');ax[0].legend(fontsize=7);ax[2].legend(fontsize=7)
for a0 in ax:a0.grid(alpha=.2)
fig.savefig(H/'comparison.jpg',dpi=155);plt.close(fig)
