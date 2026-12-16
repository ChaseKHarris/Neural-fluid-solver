"""Mesh-quality and rejected diagnostic figures for steady 004."""
import run as r
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection,LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from numericalResearch.meshing.quadraticBasis import auditQ8,auditT6,edgeCurve
from numericalResearch.meshing.quality import elementQuality
F=r.H/'figures';F.mkdir(exist_ok=True)
def faces(s,family):
    p=s['points'];polys=[];quality=[]
    if family=='legacy':
        # All triangles use an equilateral-reference scaled Jacobian at vertices.
        X=p[s['tri']];a=X[:,1]-X[:,0];b=X[:,2]-X[:,0];c=(2*b-a)/np.sqrt(3);det=np.cross(a,c);quality=det/(np.linalg.norm(a,axis=1)*np.linalg.norm(c,axis=1));return X,quality
    for key,audit in [('quads',auditQ8),('tri',auditT6)]:
        cells=s[key];n=cells.shape[1]//2
        for c in cells:
            ed=np.array([[c[i],c[(i+1)%n],c[i+n]] for i in range(n)]);polys.append(edgeCurve(p,ed,12).reshape(-1,2))
        quality.extend(audit(p,cells)['scaled'])
    return polys,np.asarray(quality)
fig,ax=plt.subplots(2,3,figsize=(14,9),layout='constrained')
sections={}
for i,family in enumerate(('legacy','quadratic')):
    for j in range(3):
        s=r.legacy_section(j) if family=='legacy' else r.quadratic_section(j);sections[family,j]=s;poly,q=faces(s,family);coll=PolyCollection([x*1000 for x in poly],array=q,cmap='viridis',clim=(0,1),edgecolors='#172335',linewidth=.18);a=ax[i,j];a.add_collection(coll);a.autoscale();a.set_aspect('equal');a.set_title(f'{family} level {j} • {len(s["points"]):,} nodes / section\nmin sampled scaled Jacobian {q.min():.3f}');a.set_xlabel('x (mm)');a.set_ylabel('y (mm)');
fig.colorbar(coll,ax=ax,label='Transverse scaled Jacobian (1 = orthogonal reference directions)');fig.suptitle('Refinement meshes • same physical cross-section');fig.savefig(F/'section_quality.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(2,3,figsize=(14,8),layout='constrained')
for i,family in enumerate(('legacy','quadratic')):
    for j in range(3):
        s=sections[family,j];poly,q=faces(s,family);coll=PolyCollection([x*1000 for x in poly],array=q,cmap='viridis',clim=(0,1),edgecolors='#172335',linewidth=.3);a=ax[i,j];a.add_collection(coll);a.set_xlim(3.5,5.7);a.set_ylim(-1.5,1.5);a.set_aspect('equal');a.set_title(f'{family} level {j}');a.set_xlabel('x (mm)');a.set_ylabel('y (mm)')
fig.colorbar(coll,ax=ax,label='Transverse scaled Jacobian');fig.suptitle('Wire and pin junction • circumferential / radial refinement');fig.savefig(F/'wire_detail.png',dpi=180);plt.close(fig)
fig=plt.figure(figsize=(14,8),layout='constrained')
for i,f in enumerate(('legacy','quadratic')):
 for j,n in enumerate((18,36,72)):
    a=fig.add_subplot(2,3,i*3+j+1,projection='3d');s=sections[f,0];p=s['points'];ed=s['edges'][np.isin(s['tags'],['pin','wire'])];v=p[np.unique(ed)];z=np.linspace(0,r.L,n+1);ll=[]
    for zz in z:
        h=r.rotate(p,2*np.pi*zz/r.L)*1000
        for e in ed:
            cur=h[e] if f=='legacy' else edgeCurve(h,[e],8)[0];ll.append(np.column_stack((cur,np.full(len(cur),zz*1000))))
    for point in v[::max(1,len(v)//28)]:
        xy=r.rotate(np.tile(point,(len(z),1)),2*np.pi*z/r.L)*1000;ll.append(np.column_stack((xy,z*1000)))
    a.add_collection3d(Line3DCollection(ll,colors='#166b8b',linewidths=.34,alpha=.7),autolim=False);a.set(xlim=(-6,6),ylim=(-6,6),zlim=(0,r.L*1000),xlabel='x mm',ylabel='y mm',zlabel='z mm',title=f'{f}: {360/n:g}° / {n+1} nodal planes');a.set_box_aspect((1,1,2.5));a.view_init(15,-65)
fig.suptitle('Spatial sweep • actual pin and wire boundary mesh lines');fig.savefig(F/'spatial_mesh.png',dpi=170);plt.close(fig)
# Diagnostic temperature views, strictly separate from a qualified comparison.
a=r.O/'legacy_t0_a36_supg_wall.npz';b=r.O/'legacy_t0_a72_supg_wall.npz'
if a.exists() and b.exists():
 fig,axs=plt.subplots(1,2,figsize=(12,4),layout='constrained')
 for ax,p in zip(axs,(a,b)):
    d=np.load(p);im=ax.pcolormesh(np.degrees(d['theta']),d['z']/r.L,d['rise'],shading='auto',cmap='coolwarm');fig.colorbar(im,ax=ax,label='Temperature rise (K)');ax.set(xlabel='Co-rotating pin angle (°)',ylabel='z/L',title=f'{p.stem}: REJECTED')
 fig.suptitle('Unphysical SUPG temperature fields — not reference solutions');fig.savefig(F/'rejected_thermal.png',dpi=170);plt.close(fig)
