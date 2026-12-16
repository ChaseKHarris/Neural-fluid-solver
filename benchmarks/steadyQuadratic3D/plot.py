"""Plot measured meshes and thermal benchmark results, including rejected variants."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from local_bootstrap import activate
activate()
from numericalResearch.meshing.quadraticBasis import edgeCurve
from numericalResearch.meshing.quality import prismQuality
H=Path(__file__).resolve().parent;O=H/'results';F=H/'figures';F.mkdir(exist_ok=True)
def read(name):return dict(np.load(O/(name+'_mesh.npz')))
def polys(m):
    p=m['points']*1000;out=[]
    for c in (m['quads'],m['tri']):
        n=c.shape[1]//2
        e=np.stack((c[:,:n],np.roll(c[:,:n],-1,axis=1),c[:,n:]),axis=-1)
        out.extend(edgeCurve(p,e.reshape(-1,3),6).reshape(len(c),-1,2))
    return out
def mesh(ax,m,zoom=False):
    pc=PolyCollection(polys(m),array=np.r_[m['qScaled'],m['tScaled']],cmap='viridis',edgecolors='#26333d',linewidths=.18)
    pc.set_clim(0,1);ax.add_collection(pc);ax.autoscale();ax.set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)')
    if zoom:ax.set(xlim=(3.55,5.65),ylim=(-1.5,1.5))
    return pc
def save(fig,n):fig.savefig(F/n,dpi=165,bbox_inches='tight',pad_inches=.12);plt.close(fig)
def trigrid(m,T):
    q=m['quads'];t=m['tri'];a,b,c,d,e,f=t.T;tri=np.vstack((np.c_[a,d,f],np.c_[d,b,e],np.c_[f,e,c],np.c_[d,e,f]))
    from numericalResearch.meshing.quadraticBasis import q8Basis
    center=np.arange(len(m['points']),len(m['points'])+len(q));xy=np.vstack((m['points'],q8Basis(0,0)@m['points'][q]))
    T=np.r_[T,np.einsum("a,ea->e",q8Basis(0,0),T[q])];ring=q[:,[0,4,1,5,2,6,3,7]]
    tri=np.vstack((tri,np.c_[ring.ravel(),np.roll(ring,-1,axis=1).ravel(),np.repeat(center,8)]))
    return mtri.Triangulation(xy[:,0]*1000,xy[:,1]*1000,tri),T
def main():
    rows=json.loads((O/'thermalConvergence.json').read_text());bias=json.loads((O/'thermalBias.json').read_text());allrows={r['name']:r for r in rows+bias}
    names=['ang64','ang128','bias192_6','rad384_9'];labels=['64 sectors / 4 layers','128 sectors / 4 layers','192 sectors / 6 layers, bias 6','384 sectors / 9 layers']
    fig,axs=plt.subplots(2,4,figsize=(16,8),layout='constrained')
    for j,(n,label) in enumerate(zip(names,labels)):
        m=read(n);r=allrows[n];im=mesh(axs[0,j],m);axs[0,j].set_title(f'{label}\n{r["nodes"]:,} nodes · min SJ {r["minimumSJ"]:.3f}');mesh(axs[1,j],m,True);axs[1,j].set_title(f'Wire median edge {r["wireEdgeMedianUm"]:.0f} µm\nFirst local offset {r["nearWireFirstUm"]:.1f} µm')
    fig.colorbar(im,ax=axs,shrink=.75,label='Minimum sampled transverse scaled Jacobian');fig.suptitle('Radial-first mesh iteration · whole cross-section and wire-junction zoom');save(fig,'refinement_mesh_quality.png')
    fig,axs=plt.subplots(2,3,figsize=(13,7),layout='constrained')
    groups=[([allrows[n] for n in ('ang64','ang96','ang128','ang192','ang256','ang384')],'Angular sweep: 4 radial layers','wireEdgeMedianUm','Median wire edge (µm)'),([allrows[n] for n in ('ang128','rad6','rad9','rad14')],'Radial sweep: 128 sectors','nearWireFirstUm','First local offset (µm)'),([allrows[n] for n in ('bias128_8','bias160_8','bias192_8','rad384_9')],'Biased candidates and fine check','nodes','Section nodes')]
    for j,(rs,title,key,xlab) in enumerate(groups):
        x=[r[key] for r in rs];axs[0,j].plot(x,[r['maxPinK']-293.15 for r in rs],'o-',label='Peak pin rise');axs[0,j].plot(x,[r['junctionMaxK']-293.15 for r in rs],'s-',label='Junction peak rise');axs[0,j].set(title=title,ylabel='Wall rise (K)',xlabel=xlab)
        axs[1,j].plot(x,[r['gradientRMSPct'] for r in rs],'o-',label='Whole pin RMS');axs[1,j].plot(x,[r['junctionGradientRMSPct'] for r in rs],'s-',label='Junction RMS');axs[1,j].axhline(5,c='gray',ls='--',lw=.8,label='5% screening target');axs[1,j].set(xlabel=xlab,ylabel='Wall-normal flux error (%)')
        if j<2:
            axs[0,j].invert_xaxis();axs[1,j].invert_xaxis()
        for a in axs[:,j]:a.grid(alpha=.2);a.legend(fontsize=8)
    fig.suptitle('5 kW/m² · independent thermal mesh sensitivity, fixed developed velocity');save(fig,'wall_convergence.png')
    fig,axs=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
    for j,n in enumerate(['ang64','bias192_6','rad384_9']):
        m=read(n);d=np.load(O/(n+'_thermal.npz'));tri,T=trigrid(m,d['T']-293.15);im=axs[j].tripcolor(tri,T,shading='gouraud',cmap='inferno',vmin=0,vmax=6);axs[j].set(title=n,aspect='equal',xlabel='x (mm)',ylabel='y (mm)')
    fig.colorbar(im,ax=axs,label='Temperature rise above inlet (K)');fig.suptitle('Fixed-flow developed temperature · not the 3D developing solution');save(fig,'developed_temperature_fields.png')
    fig,axs=plt.subplots(2,1,figsize=(11,7),layout='constrained')
    for n in ['ang64','bias160_8','bias192_6','rad384_9']:
        d=np.load(O/(n+'_thermal.npz'));o=np.argsort(d['angle']);x=np.degrees(d['angle'][o]);axs[0].plot(x,d['wallT'][o]-293.15,label=n,lw=1.2);axs[1].plot(x,-d['gradient'][o]*.6/5000,label=n,lw=1.1)
    for a in axs:a.set(xlim=(5,180),xlabel='Pin azimuth from wire center (degrees)');a.grid(alpha=.2);a.legend()
    axs[0].set_ylabel('Wall temperature rise (K)');axs[1].set(ylabel='Recovered normal heat flux / imposed',ylim=(.7,1.3));axs[1].axhline(1,c='k',ls='--');fig.suptitle('Direct element-gradient recovery · one side of wire junction');save(fig,'wall_profiles.png')
    # Geometry and actual inlet profile from the historical 004 archive.
    old=np.load(H/'oldLaminar.npz');d=json.loads((H/'referenceSection.json').read_text());p=old['points'][:159,:2]*1000;t=np.asarray(d['cells']);e=np.asarray(d['edges']);tags=np.asarray(d['tags'])
    fig,axs=plt.subplots(1,2,figsize=(10,5),layout='constrained')
    axs[0].add_collection(PolyCollection(p[t],facecolors='#dbeaf2',edgecolors='none'));axs[0].autoscale()
    for tag,color in [('pin','#a43121'),('wire','#596675'),('duct','#1c6587')]:
        for j,f in enumerate(e[tags==tag]):axs[0].plot(*p[f].T,color=color,lw=2,label=tag if j==0 else None)
    axs[0].legend();axs[0].set_title('OD 7.62 mm · wire OD 1.50 mm\nDuct ID 11.22 mm · tip gap 0.40 mm')
    im=axs[1].tripcolor(mtri.Triangulation(*p.T,t),old['velocity'][:159,2],shading='gouraud',cmap='viridis');fig.colorbar(im,ax=axs[1],label='Prescribed axial speed (m/s)');axs[1].set_title('Skewed inlet profile · mean 0.8 m/s\nWall taper 0.20 mm · inlet 293.15 K')
    for a in axs:a.set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)')
    fig.suptitle('004 · 50.8 mm developing helix · pressure outlet 0 Pa · no slip · pin heat flux 5 kW/m²');save(fig,'developing_geometry_bc.png')
    # Actual geometry meshes and volume-quality slices: legacy prism quality uses equilateral ref;
    # quadratic tensor map uses raw reference columns; compare visually, not a common rank.
    key='quadratic_schur-bicgstab_ilu';m=read(key);sj=np.load(O/(key+'_quality.npz'))['scaled'];nq=len(m['quads']);nt=len(m['tri']);sl=(len(m['fieldZ'])-1)//2
    qj=np.r_[sj[:sl*nq].reshape(sl,nq).min(axis=0),sj[sl*nq:].reshape(sl,nt).min(axis=0)]
    oldq=prismQuality(old['points'],old['cells'])['scaledJacobian'];oldq=oldq.reshape(len(t),64).min(axis=1)
    fig=plt.figure(figsize=(12,8),layout='constrained')
    for j,(pp,qual,ttl) in enumerate([(list(p[t]),oldq,'Archived 64 slabs · 10,335 nodes'),(polys(m),qj,'Trial 4 quadratic slabs · 5,472 nodes')]):
        ax=fig.add_subplot(1,2,j+1,projection='3d')
        for z in [0,12.7,25.4,38.1,50.8]:
            a=2*np.pi*z/50.8;rot=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);pc=Poly3DCollection([np.c_[v@rot.T,np.full(len(v),z)] for v in pp],array=qual,cmap='viridis',edgecolors='#31404b',linewidths=.2,alpha=.95);pc.set_clim(0,1);ax.add_collection3d(pc)
        edge=e[tags=='wire'] if j==0 else m['edges'][m['tags']=='wire'];x=p if j==0 else m['points']*1000
        z=np.linspace(0,50.8,150);a=2*np.pi*z/50.8
        for i in np.unique(edge[:,:2]):
            u,v=x[i];ax.plot(u*np.cos(a)-v*np.sin(a),u*np.sin(a)+v*np.cos(a),z,c='#bc4e2b',lw=.5)
        ax.set(xlim=(-6,6),ylim=(-6,6),zlim=(0,50.8),xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title=ttl);ax.set_box_aspect((12,12,35));ax.view_init(22,-60);fig.colorbar(pc,ax=ax,shrink=.65,label='Sampled volume SJ')
    fig.suptitle('Developing mesh comparison · spatial sections colored by minimum along each element column\nDifferent triangle reference metrics; not directly comparable quality scores');save(fig,'developing_spatial_mesh.png')
    # Matched graph replays with independent same-mesh thermal solves.
    a=np.load(O/'replay_5000_lu_graph.npz')['temperature'];b=np.load(O/'replay_50000_lu_graph.npz')['temperature'];fig,axs=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for j,i in enumerate((0,32,64)):
        ids=slice(159*i,159*(i+1));P=old['points'][ids,:2]*1000;tr=mtri.Triangulation(*P.T,t)
        for k_,(T,top,flux) in enumerate(((a,.65,5000),(b,6.5,50000))):
            im=axs[k_,j].tripcolor(tr,T[ids]-293.15,shading='gouraud',cmap='inferno',vmin=0,vmax=top);axs[k_,j].set(aspect='equal',title=f'{flux/1000:g} kW/m² · z={old["points"][159*i,2]*1000:.1f} mm',xlabel='x (mm)',ylabel='y (mm)')
        if j==2:
            pass
    for k_,top in enumerate((.65,6.5)):
        fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0,top),cmap='inferno'),ax=axs[k_],label='Temperature rise (K)')
    fig.suptitle('Archived developing mesh · actual thermal re-solves at both heat fluxes');save(fig,'legacy_flux_replay.png')
    results=json.loads((O/'replay.json').read_text());rr=[x for x in results if 'thermalSeconds' in x and x['scheme']=='graph'];fig,axs=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
    for j,flux in enumerate((5000,50000)):
        r=[x for x in rr if x['flux']==flux];axs[0].bar(np.arange(2)+j*2.5,[x['thermalSeconds'] for x in r],color=['#48627a','#198a75']);axs[1].bar(np.arange(2)+j*2.5,[x['maxPinK']-293.15 for x in r],color=['#48627a','#198a75'])
    for a in axs:a.set_xticks([0,1,2.5,3.5],['LU\n5 kW','BiCGSTAB\n5 kW','LU\n50 kW','BiCGSTAB\n50 kW']);a.grid(axis='y',alpha=.2)
    axs[0].set_ylabel('Thermal replay + diagnostics (seconds)');axs[1].set_ylabel('Peak pin temperature rise (K)');fig.suptitle('Same archived 3D velocity · conservative graph thermal solver only');save(fig,'legacy_solver_times.png')

def fullComparison():
    import csv
    keys=['legacy_schur-bicgstab_ilu_graph','quadratic_schur-bicgstab_ilu_graph','quadratic_schur-bicgstab_ilu']
    rows=[json.loads((O/(k+'.json')).read_text()) for k in keys]
    labels=['Legacy T6 prism\n64 slabs','Q8/T6 volume\n2 slabs','Q8/T6 volume\n4 slabs']
    fig,axs=plt.subplots(1,3,figsize=(13,4.8),layout='constrained');x=np.arange(3);colors=['#198a75','#c57820','#ad432b']
    axs[0].bar(x,[r['nodes'] for r in rows],color=colors);axs[0].set_ylabel('Field nodes')
    axs[1].bar(x,[r['seconds'] for r in rows],color=colors);axs[1].set_ylabel('Measured run time (s)')
    axs[2].bar(x,[r['update'] for r in rows],color=colors);axs[2].axhline(.002,c='k',ls='--',label='Nonlinear tolerance');axs[2].set(yscale='log',ylabel='Final relative field update');axs[2].legend()
    for a in axs:a.set_xticks(x,labels,fontsize=9);a.grid(axis='y',alpha=.2)
    for j,r in enumerate(rows):axs[1].text(j,r['seconds']+2,('PASS' if r['converged'] else 'REJECT'),ha='center',fontsize=9,weight='bold')
    fig.suptitle('Developing 004 · archive warm start, Schur–BiCGSTAB/ILU\nRejected runs are not speedup measurements; stages and iteration counts differ');save(fig,'developing_solver_comparison.png')
    fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
    for key,label in zip(keys[:2],labels[:2]):
        with (O/(key+'_progress.csv')).open() as f:ev=list(csv.DictReader(f))
        e=[r for r in ev if r['metric']=='relative field update'];ax.semilogy([int(r['iteration']) for r in e],[float(r['value']) for r in e],'o-',ms=3,label=label.replace('\n',' '))
    ax.axhline(.002,c='k',ls='--',label='Acceptance tolerance');ax.set(xlabel='Picard iteration',ylabel='Relative field update');ax.legend();ax.grid(alpha=.25);save(fig,'developing_residuals.png')
    # Axial velocity and temperature at outlet; trial fields are diagnostics, not validated.
    old=np.load(O/(keys[0]+'_fields.npz'));new=np.load(O/(keys[2]+'_fields.npz'));m=read(keys[2]);d=json.loads((H/'referenceSection.json').read_text());tri=mtri.Triangulation(*old['points'][-159:,:2].T*1000,np.asarray(d['cells']));n=len(m['points'])
    fig,axs=plt.subplots(2,2,figsize=(10,8),layout='constrained')
    for j,(a,N2) in enumerate([(old,159),(new,n)]):
        for i,(field,unit) in enumerate([('velocity','Axial speed (m/s)'),('temperature','Temperature rise (K)')]):
            T=a[field][-N2:];T=T[:,2] if i==0 else T-293.15
            if j==0:tr=tri;w=T
            else:tr,w=trigrid(m,T)
            im=axs[i,j].tripcolor(tr,w,shading='gouraud',cmap='viridis' if i==0 else 'coolwarm',vmin=0 if i==0 else None,vmax=2 if i==0 else None);fig.colorbar(im,ax=axs[i,j],label=unit);axs[i,j].set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)',title=('Legacy accepted' if j==0 else 'Quadratic rejected')+f' · outlet')
    fig.suptitle('Actual 3D outlet fields at 5 kW/m² · quadratic result not converged');save(fig,'developing_outlet_fields.png')
    # Selected transverse mesh swept through one exact pitch, no volume solve claimed.
    m=read('bias192_6');p=polys(m);quality=np.r_[m['qScaled'],m['tScaled']]
    fig=plt.figure(figsize=(8,8),layout='constrained');ax=fig.add_subplot(111,projection='3d')
    for z in [0,12.7,25.4,38.1,50.8]:
        a=2*np.pi*z/50.8;rot=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);pc=Poly3DCollection([np.c_[v@rot.T,np.full(len(v),z)] for v in p],array=quality,cmap='viridis',edgecolors='#31404b',linewidths=.08);pc.set_clim(0,1);ax.add_collection3d(pc)
    z=np.linspace(0,50.8,151);a=2*np.pi*z/50.8
    for i in np.unique(m['edges'][m['tags']=='wire'][:,:2])[::3]:
        x,y=m['points'][i]*1000;ax.plot(x*np.cos(a)-y*np.sin(a),x*np.sin(a)+y*np.cos(a),z,c='#b35029',lw=.6)
    ax.set(xlim=(-6,6),ylim=(-6,6),zlim=(0,50.8),xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='192 sectors · 6 radial layers · bias 6');ax.set_box_aspect((12,12,34));ax.view_init(22,-60);fig.colorbar(pc,ax=ax,shrink=.65,label='Transverse curved scaled Jacobian');fig.suptitle('Recommended thermal section · exact screw mapping (not a converged 3D volume solve)');save(fig,'refined_spatial_mesh.png')
def coreComparison():
    fig,axs=plt.subplots(2,2,figsize=(10,9),layout='constrained')
    for j,(n,ttl) in enumerate([('bias192_6','Full angular core'),('coarse192','Merged core intervals (experimental)')]):
        m=read(n);im=mesh(axs[0,j],m);axs[0,j].set_title(f'{ttl} · {len(m["points"]):,} nodes')
        mesh(axs[1,j],m,True);axs[1,j].set_title(f'Min SJ {min(m["qScaled"].min(),m["tScaled"].min()):.3f}')
    fig.colorbar(im,ax=axs,label='Minimum sampled transverse scaled Jacobian');fig.suptitle('Same quadratic wall layers, independently coarsened core');save(fig,'core_coarsening_iteration.png')
if __name__=='__main__':main();fullComparison();coreComparison()
