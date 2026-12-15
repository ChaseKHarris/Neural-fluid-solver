"""Render measured archived wrapped-pin fields. No CFD solve or empirical reconstruction.
Download the nine source archives as named ZIPs under .benchmark-artifacts.
Edit ARCHIVES and OUTPUT for local execution, or call run(root, output).
"""
from pathlib import Path
import io
import zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

ARCHIVES = Path('.benchmark-artifacts')
OUTPUT = Path('benchmarks')
CLOSURES = ('laminar', 'prescribed_sst', 'k_omega_sst')
LABELS = ('Laminar', 'Prescribed SST', 'Transported SST')
PITCH = .0508
T0 = 293.15
GROUPS = {
    '004_heated_wrapped_pin': tuple('wrapped-pin-'+c for c in CLOSURES),
    '006_coupled_plane_wrapped_pin': tuple('helical-'+c+'-257' for c in CLOSURES),
    '007_pod_wrapped_pin': ('pod-laminar-0.5', 'mixed-pod-prescribed_sst-0.125', 'pod-k_omega_sst-0.25'),
}
RUNS = {
    'wrapped-pin-laminar': (49319171793,16770000739),
    'wrapped-pin-prescribed_sst': (49319171793,16767389028),
    'wrapped-pin-k_omega_sst': (49319171793,16768544100),
    'helical-laminar-257': (49331909299,16778516272),
    'helical-prescribed_sst-257': (49331909299,16780135270),
    'helical-k_omega_sst-257': (49331909299,16778221702),
    'pod-laminar-0.5': (49337895386,16782595695),
    'mixed-pod-prescribed_sst-0.125': (49338656039,16782449762),
    'pod-k_omega_sst-0.25': (49337895386,16779689811),
}

def load(name, root):
    with zipfile.ZipFile(root/(name+'.zip')) as archive:
        paths = [p for p in archive.namelist() if p.endswith('/fields.npz')]
        if len(paths)!=1:
            raise ValueError(f'{name}: expected one field archive')
        with np.load(io.BytesIO(archive.read(paths[0])), allow_pickle=False) as a:
            p,u,T,c,pin=(a[k] for k in ('points','velocity','temperature','cells','pinNodes'))
    z=np.unique(p[:,2]); n=len(p)//len(z)
    if len(p)!=len(z)*n or not np.array_equal(p[:,2].reshape(-1,n),np.broadcast_to(z[:,None],(len(z),n))):
        raise ValueError('Expected matching ordered planes')
    tri=c[np.all(c[:,:3]<n,axis=1),:3]
    if not len(tri) or not np.all(np.isfinite(u)) or not np.all(np.isfinite(T)):
        raise ValueError('Invalid retained fields')
    return dict(p=p,u=u,T=T,z=z,n=n,tri=tri,pin=pin)

def sections(a):
    for i in [int(round((len(a['z'])-1)*f)) for f in (.125,.5,.875)]:
        n=a['n']; sl=slice(i*n,(i+1)*n); xy=a['p'][sl,:2]; u=a['u'][sl]; tri=a['tri']
        q=xy[tri]; v=u[tri,:2]
        grad=np.linalg.solve(q[:,1:]-q[:,:1],v[:,1:]-v[:,:1])
        yield a['z'][i],xy,tri,u,a['T'][sl]-T0,grad[:,0,1]-grad[:,1,0]

def scales(group):
    ss=[p for a in group for p in sections(a)]
    return [max(np.max(np.abs(p[3][:,2])) for p in ss),
            max(np.max(np.linalg.norm(p[3][:,:2],axis=1)) for p in ss),
            max(np.max(np.abs(p[5])) for p in ss),
            max(np.max(np.abs(p[4])) for p in ss)]

def save(fig,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=120,bbox_inches='tight',facecolor='white');plt.close(fig)

def fieldPlot(a,lim,path,label):
    fig,axes=plt.subplots(3,4,figsize=(14,10),layout='constrained')
    norms=[Normalize(-lim[0],lim[0]),Normalize(0,lim[1]),Normalize(-lim[2],lim[2]),Normalize(0,lim[3])]
    cmaps=['coolwarm','viridis','RdBu_r','inferno']
    titles=['Axial U (m/s)','Transverse speed (m/s)','Axial curl (1/s)','Temperature rise (K)']
    for i,(z,xy,t,u,T,curl) in enumerate(sections(a)):
        xy=xy*1000; tri=mtri.Triangulation(*xy.T,t)
        for j,val in enumerate((u[:,2],np.linalg.norm(u[:,:2],axis=1),curl,T)):
            ax=axes[i,j]
            if j==2: ax.tripcolor(tri,facecolors=val,shading='flat',norm=norms[j],cmap=cmaps[j])
            else: ax.tripcolor(tri,val,shading='gouraud',norm=norms[j],cmap=cmaps[j])
            if j==1:
                span=np.ptp(xy,axis=0).max()
                _,ids=np.unique(np.floor((xy-xy.min(axis=0))/(span/15)).astype(int),axis=0,return_index=True)
                ax.quiver(*xy[ids].T,*u[ids,:2].T,angles='xy',scale_units='xy',scale=lim[1]/(span*.1),width=.004,color='black')
            ax.set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)',title=f'{titles[j]}\nz={z*1000:.2f} mm')
    for j in range(4):fig.colorbar(ScalarMappable(norm=norms[j],cmap=cmaps[j]),ax=axes[:,j],orientation='horizontal',shrink=.9)
    fig.suptitle(label+' | measured nodal fields, common scales within comparison')
    save(fig,path)

def wallPlot(group,path,label,peak):
    fig,axes=plt.subplots(1,3,figsize=(13,4),layout='constrained',sharey=True)
    norm=Normalize(0,peak)
    for ax,a,title in zip(axes,group,LABELS):
        p=a['p'][a['pin']]; theta=np.mod(np.arctan2(p[:,1],p[:,0])-2*np.pi*p[:,2]/PITCH,2*np.pi)
        ax.scatter(p[:,2]*1000,np.rad2deg(theta),c=a['T'][a['pin']]-T0,s=5,cmap='inferno',norm=norm,linewidths=0)
        ax.set(xlabel='z (mm)',title=title,ylim=(0,360),yticks=np.arange(0,361,60))
    axes[0].set_ylabel('Angle from wire at local z (deg)')
    fig.colorbar(ScalarMappable(norm=norm,cmap='inferno'),ax=axes,label='Wall rise above inlet (K)')
    fig.suptitle(label+' | actual exposed pin nodes; no interpolation over wire contact')
    save(fig,path)

def errorPlot(a,b,path,label):
    if a['p'].shape!=b['p'].shape or not np.allclose(a['p'],b['p'],rtol=0,atol=1e-12) or not np.array_equal(a['tri'],b['tri']):
        raise ValueError('POD comparison requires identical ordered full-order mesh')
    du=np.linalg.norm(b['u']-a['u'],axis=1); dT=b['T']-a['T']
    limits=(max(du.max(),1e-12),max(np.abs(dT).max(),1e-12))
    fig,axes=plt.subplots(2,3,figsize=(11,7),layout='constrained')
    for j,f in enumerate((.125,.5,.875)):
        i=round((len(a['z'])-1)*f);sl=slice(i*a['n'],(i+1)*a['n']);xy=a['p'][sl,:2]*1000
        tri=mtri.Triangulation(*xy.T,a['tri'])
        for k,(v,cm,lo,hi,title) in enumerate(((du,'viridis',0,limits[0],'Velocity vector error (m/s)'),(dT,'RdBu_r',-limits[1],limits[1],'POD − FOM temperature (K)'))):
            ax=axes[k,j];ax.tripcolor(tri,v[sl],shading='gouraud',cmap=cm,vmin=lo,vmax=hi)
            ax.set(aspect='equal',xlabel='x (mm)',ylabel='y (mm)',title=f'{title}\nz={a["z"][i]*1000:.2f} mm')
    for k,(lo,hi,cm) in enumerate(((0,limits[0],'viridis'),(-limits[1],limits[1],'RdBu_r'))):fig.colorbar(ScalarMappable(norm=Normalize(lo,hi),cmap=cm),ax=axes[k,:],orientation='horizontal',shrink=.85)
    fig.suptitle(label+' | retained matched-mesh numerical fields')
    save(fig,path)

def run(root=ARCHIVES,output=OUTPUT):
    groups={d:[load(n,root) for n in names] for d,names in GROUPS.items()}
    full=groups['004_heated_wrapped_pin']
    common=full+groups['007_pod_wrapped_pin']
    for d,group in groups.items():
        folder=output/d/'fieldGallery';label={'004':'Cartesian steady','006':'257-plane mapped steady','007':'Selected steady POD'}[d[:3]]
        comparison=group if d.startswith('006') else common
        lim=scales(comparison)
        peak=max(np.max(a['T'][a['pin']]-T0) for a in comparison)
        for a,c,name in zip(group,CLOSURES,LABELS):fieldPlot(a,lim,folder/(c+'.png'),label+' / '+name)
        wallPlot(group,folder/'wallMaps.png',label,peak)
        if d.startswith('007'):
            for a,b,c,name in zip(full,group,CLOSURES,LABELS):errorPlot(a,b,folder/(c+'Error.png'),name)
        lines=['# Measured spatial field gallery','',f'{label}. Rendered directly from retained NPZ archives, without a CFD rerun.','',
            'The velocity arrows and scalar limits share a scale across matched closures; 004 and 007 share limits. Signed axial curl is calculated from the physical triangular velocity gradient. Wall maps show actual exposed nodes in wire-relative coordinates.','',
            '## Wall maps','','![Wire-relative wall temperature](wallMaps.png)','']
        for c,name in zip(CLOSURES,LABELS):
            lines.extend([f'## {name}','',f'![Velocity, vorticity and temperature]({c}.png)',''])
            if d.startswith('007'):lines.extend([f'![Matched POD error]({c}Error.png)',''])
        lines+=['## Provenance','','| Closure | Artifact | Source workflow |','|---|---|---|']+[
            f'| {c} | `{n}` (ID {RUNS[n][1]}) | [Run {RUNS[n][0]}](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/{RUNS[n][0]}) |'
            for c,n in zip(CLOSURES,GROUPS[d])]
        (folder/'README.md').write_text('\n'.join(lines)+'\n')
        main=output/d/'README.md'
        if main.is_file():
            start='<!-- archived-field-gallery:start -->'
            stop='<!-- archived-field-gallery:end -->'
            content=main.read_text()
            if start in content and stop in content:
                gallery=['[All three closure field plots and provenance](fieldGallery/README.md).','','![Wire-relative wall temperature](fieldGallery/wallMaps.png)','',
                         '![Transported SST velocity, axial curl and temperature](fieldGallery/k_omega_sst.png)','']
                if d.startswith('007'):gallery+=['![Transported SST matched-mesh POD error](fieldGallery/k_omega_sstError.png)','']
                main.write_text(content.split(start,1)[0]+start+'\n'+'\n'.join(gallery)+stop+content.split(stop,1)[1])

if __name__=='__main__':run()
