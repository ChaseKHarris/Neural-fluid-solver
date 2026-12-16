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
