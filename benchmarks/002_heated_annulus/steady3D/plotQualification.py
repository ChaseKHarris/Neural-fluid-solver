"""Measured fields and physical gate comparisons, no synthetic results."""
from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import reference,a,b,L
H=Path(__file__).resolve().parent;O=H/'results'
cases=[
 ('developed-traction_n8_r8_z8_mixed','conservative-galerkin','8×8×8 matched'),
 ('developed-traction_n8_r12_z16_mixed_graded','conservative-supg','8×12×16 matched'),
 ('coupled_n8_r8_z8_mixed_gd01','conservative-supg','8×8×8 zero traction'),
 ('coupled_n8_r12_z16_mixed_graded_supg','conservative-supg','8×12×16 inlet grading'),
 ('coupled_n8_r12_z16_mixed_both_ends','conservative-supg','8×12×16 both ends')]
colors=['#658cb7','#163d70','#be8f4a','#ad494b','#25877a']
fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained');r,z,T,_,_,_=reference()
ax[0,0].plot(z*1000,T[:,0],'k-',lw=2,label='2D developed reference')
values=[]
for (name,scheme,label),c in zip(cases,colors):
    row=json.loads((O/(name+'.json')).read_text());x=row[scheme];values.append(x)
    f=np.load(O/(name+'_'+scheme+'.npz'));xy=f['sectionPoints'];zz=f['z'];rad=np.linalg.norm(xy,axis=1)
    ids=np.flatnonzero(np.isclose(rad,a,atol=1e-10));theta=f['temperature'].reshape(len(zz),len(xy))[:,ids]-293.15
    ax[0,0].plot(zz*1000,theta.max(axis=1),label=label,color=c)
    ax[0,1].scatter(row['nodes'],x['pressureDrop_Pa'],s=70,color=c,label=label)
ax[0,0].set(xlabel='z (mm)',ylabel='Maximum circumferential pin rise (K)',title='Solved wall temperature');ax[0,0].legend(fontsize=8)
ax[0,1].axhline(.860336112,color='k',ls='--',label='Developed analytical pressure');ax[0,1].set(xlabel='Velocity nodes',ylabel='Pressure drop (Pa)',title='Hydraulic check (different outlets)');ax[0,1].legend(fontsize=7)
ids=np.arange(len(cases));width=.35
ax[1,0].bar(ids-width/2,[v['gradientRelativeL2']*100 for v in values],width,label='Wall gradient L2',color='#427b9c')
ax[1,0].bar(ids+width/2,[v['energyError']*100 for v in values],width,label='Physical heat imbalance',color='#bd764c');ax[1,0].axhline(1,color='#427b9c',ls='--');ax[1,0].axhline(.1,color='#bd764c',ls='--');ax[1,0].set(yscale='log',ylabel='Error (%)',title='Gradient and energy gates');ax[1,0].legend()
ax[1,1].bar(ids,[-min(0,v['minimumRise_K'])*1000 for v in values],color=colors);ax[1,1].axhline(1,c='k',ls='--',label='1 mK gate');ax[1,1].set(ylabel='Temperature undershoot (mK)',title='Positivity gate (no clipping)');ax[1,1].legend()
for a0 in ax[1]:a0.set_xticks(ids,[x[2] for x in cases],rotation=20,ha='right',fontsize=8)
for a0 in ax.flat:a0.grid(alpha=.2,axis='y')
fig.suptitle('002 steady annulus — mixed pressure, physical qualification checks')
fig.savefig(H/'mixed_qualification.jpg',dpi=150);plt.close(fig)

# Selected accepted matched-traction volume solution, acquired from the CI artifact.
from numericalResearch.meshing.quadraticBasis import q8Basis
from run import uexact
p=O/'developed-traction_n8_r20_z24_mixed_ci_conservative-supg.npz'
if p.exists():
    d=np.load(p);xy=d['sectionPoints'];zz=d['z'];rad=np.linalg.norm(xy,axis=1)
    ids=np.flatnonzero((abs(xy[:,1])<1e-10)&(xy[:,0]>0));ids=ids[np.argsort(rad[ids])]
    wall=np.flatnonzero(np.isclose(rad,a,atol=1e-10))
    T=d['temperature'].reshape(len(zz),len(xy))-293.15
    v=d['velocity'].reshape(len(zz),len(xy),3)
    pr=d['pressure'].reshape(len(zz),len(xy))
    fig,ax=plt.subplots(2,3,figsize=(15,8),layout='constrained')
    t=np.linspace(-1,1,10)
    for c in d['quads']:
        for rs in [(-np.ones(len(t)),t),(np.ones(len(t)),t),(t,-np.ones(len(t))),(t,np.ones(len(t)))]:
            w=np.array([q8Basis(r,s) for r,s in zip(*rs)])@xy[c]
            ax[0,0].plot(w[:,0]*1e3,w[:,1]*1e3,c='#1c5775',lw=.35)
    ax[0,0].set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)',title='Selected curved transverse mesh')
    for rr in rad[ids][::2]:ax[0,1].plot([0,L*1e3],[rr*1e3]*2,c='#1c5775',lw=.4)
    for uz in zz[::2]:ax[0,1].plot([uz*1e3]*2,[a*1e3,b*1e3],c='#1c5775',lw=.4)
    ax[0,1].set(xlim=(0,2),ylim=(a*1e3,(a+.0005)*1e3),xlabel='z (mm)',ylabel='r (mm)',title='Inlet / pin refinement')
    im=ax[0,2].pcolormesh(zz*1e3,rad[ids]*1e3,T[:,ids].T,shading='auto',cmap='inferno')
    fig.colorbar(im,ax=ax[0,2],label='Temperature rise (K)')
    ax[0,2].set(xlabel='z (mm)',ylabel='r (mm)',title='Solved 3D temperature field')
    rr,rz,rt,_,_,_=reference()
    ax[1,0].plot(rz*1e3,rt[:,0],'k-',lw=2,label='2D reference')
    ax[1,0].plot(zz*1e3,T[:,wall].max(axis=1),'--',c='#25877a',label='3D peak circumferential')
    ax[1,0].set(xlabel='z (mm)',ylabel='Pin rise (K)',title='Wall temperature');ax[1,0].legend()
    ax[1,1].plot(rr*1e3,uexact(np.column_stack((rr,0*rr,0*rr)))[:,2]*1e3,'k-',label='Analytical')
    ax[1,1].plot(rad[ids]*1e3,v[np.argmin(abs(zz-L/2)),ids,2]*1e3,'--',c='#25877a',label='3D solved')
    ax[1,1].set(xlabel='r (mm)',ylabel='Axial velocity (mm/s)',title='Midspan velocity');ax[1,1].legend()
    ax[1,2].plot(zz*1e3,.860336112*(1-zz/L),'k-',lw=2,label='Analytical')
    ax[1,2].plot(zz*1e3,pr[:,ids].mean(axis=1),'--',c='#25877a',label='3D radial-node mean')
    ax[1,2].set(xlabel='z (mm)',ylabel='Pressure (Pa)',title='Axial pressure');ax[1,2].legend()
    for a0 in ax[1]:a0.grid(alpha=.2)
    fig.suptitle('Accepted matched-traction 3D benchmark — 8 × 20 × 24 quadratic cells')
    fig.savefig(H/'selected_matched_reference.jpg',dpi=150);plt.close(fig)
