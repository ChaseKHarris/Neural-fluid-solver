"""Independent steady 2D stepped-annulus assessment on measured NPZ fields."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import matplotlib.tri as mtri

KEYS=('pressureDrop_Pa','peakWallRise_K','wallMeanRise_K','bulkRise_K','rmsVelocity_m_s')
def weights(t):return np.column_stack((.5*t*(t-1),1-t*t,.5*t*(t+1)))
def evaluate(d,points):
    r,z=d['r'],d['z']; p=d['points']; c=d['cells']
    lookup=np.full((len(r)-1,len(z)-1),-1,dtype=int)
    lookup[np.searchsorted(r,p[c[:,0],0]),np.searchsorted(z,p[c[:,0],1])]=np.arange(len(c))
    i=np.clip(np.searchsorted(r,points[:,0],side='right')-1,0,len(r)-2)
    j=np.clip(np.searchsorted(z,points[:,1],side='right')-1,0,len(z)-2)
    e=lookup[i,j]
    if np.any(e<0):raise ValueError('Quadrature outside shared fluid domain')
    x=2*(points[:,0]-r[i])/np.diff(r)[i]-1;y=2*(points[:,1]-z[j])/np.diff(z)[j]-1
    N=np.einsum('ei,ej->eij',weights(x),weights(y)).reshape(-1,9)
    return {k:np.einsum('ea,ea...->e...',N,d[k][c[e]]) for k in ('velocity','temperature')}
def compare(a,b):
    # Integrate over the finer mesh with exact cylindrical volume weights.
    p=b['points'];c=b['cells'];lo=p[c[:,0]];hi=p[c[:,8]];h=(hi-lo)/2;mid=(hi+lo)/2
    rule,w=np.polynomial.legendre.leggauss(4)
    sums={k:np.zeros(2) for k in ('velocity','temperature')}
    for s,ws in zip(rule,w):
        for t,wt in zip(rule,w):
            x=mid+h*[s,t];W=2*np.pi*x[:,0]*h.prod(axis=1)*ws*wt
            q=evaluate(a,x);v=evaluate(b,x)
            for k in sums:
                e=(q[k]-v[k])**2;m=v[k]**2
                if e.ndim==2:e=e.sum(axis=1);m=m.sum(axis=1)
                sums[k]+=[W@e,W@m]
    return {k+'L2':float(np.sqrt(v[0]/v[1])) for k,v in sums.items()}
def load(root,name):
    p=list(root.rglob('*_'+name+'.json'))
    if len(p)!=1:raise ValueError(f'Expected exactly one {name}, found {p}')
    row=json.loads(p[0].read_text()); d=dict(np.load(p[0].with_suffix('.npz')))
    if row['length_m']!=.0254+.0508 or row['heatFlux']!=20000 or row['dimension']!=2:raise ValueError('Incorrect physical case')
    return row,d
def algebra(r):return r['nonlinearUpdate']<=2e-5 and r['linearResidual']<=1e-9 and r['thermalResidual']<=1e-9
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path);p.add_argument('--radial',default='2d-radial-corner6');p.add_argument('--axial',default='2d-corner6');p.add_argument('--corner',default='2d-corner5');p.add_argument('--corner-fine',default='2d-corner6');p.add_argument('--selected',default='2d-axial-corner6');args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    cases={k:load(args.root,n) for k,n in [('radial',args.radial),('axial',args.axial),('corner',args.corner),('cornerFine',args.corner_fine),('selected',args.selected)]}
    f,d=cases['selected']; checks={}
    for k,j in [('radial','selected'),('axial','selected'),('corner','cornerFine')]:
        a,u=cases[k];b,v=cases[j];changes={x:100*abs(a[x]-b[x])/max(abs(b[x]),1e-30) for x in KEYS}
        fields=compare(u,v);checks[k]={'scalarPercent':changes,'fields':fields,'pass':bool(max(changes.values())<1 and max(fields.values())<.01 and algebra(a) and algebra(b))}
    qualification=bool(all(x['pass'] for x in checks.values()) and f['physicalPassed'] and algebra(f))
    report={'selected':f,'independentChecks':checks,'axisymmetricQualified':qualification,'rows':{k:r for k,(r,_) in cases.items()},'note':'Predecessors are convergence diagnostics; only the selected final mesh must independently pass every physical gate.'}
    (args.out/'axisymmetric_assessment.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
    # Actual Q2 mesh, including close-up of all nested corner layers.
    pp=d['points']*1000;c=d['cells'];seg=pp[c[:,[0,2,8,6,0]]][:,:,::-1]
    fig,ax=plt.subplots(2,1,figsize=(11,6),layout='constrained',height_ratios=[1,1.2])
    for a in ax:
        a.add_collection(LineCollection(seg,colors='#426f8c',linewidths=.16));a.autoscale();a.set(xlabel='Axial position (mm)',ylabel='Radius (mm)')
    ax[0].set_title(f'Actual candidate 2D Q2 mesh — {f["nodes"]:,} nodes, {f["cells"]:,} cells');ax[1].set(xlim=(9.95,10.37),ylim=(9.95,10.37),title='Upstream step corner: local grading (linear scale)');ax[1].set_aspect('equal')
    fig.savefig(args.out/'axisymmetric_mesh.png',dpi=150);plt.close(fig)
    tri=np.vstack([c[:,[a,b,e]] for i in (0,1) for k in (0,1) for a,b,e in ((3*i+k,3*i+k+1,3*i+k+4),(3*i+k,3*i+k+4,3*i+k+3))]);t=mtri.Triangulation(pp[:,1],pp[:,0],tri)
    fig,ax=plt.subplots(3,1,figsize=(11,7),layout='constrained')
    for a,key,val,unit in zip(ax,['Axial velocity','Radial velocity','Temperature rise'],[d['velocity'][:,1],d['velocity'][:,0],d['temperature']],['m/s','m/s','K']):
        im=a.tripcolor(t,val,shading='gouraud',cmap='viridis' if key!='Radial velocity' else 'coolwarm');fig.colorbar(im,ax=a,label=unit);a.set(xlabel='Axial position (mm)',ylabel='Radius (mm)',title=key)
    fig.suptitle('Independent 2D steady fields — candidate mesh');fig.savefig(args.out/'axisymmetric_fields.png',dpi=150);plt.close(fig)
    labels=list(checks);fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    for a,which,keys,scale in [(ax[0],'scalarPercent',KEYS,1),(ax[1],'fields',['velocityL2','temperatureL2'],100)]:
        width=.8/len(keys);x=np.arange(len(labels))
        for i,k in enumerate(keys):a.bar(x-.4+width*(i+.5),[checks[l][which][k]*scale for l in labels],width,label=k)
        a.set(xticks=x,xticklabels=labels,ylabel='Change (%)',yscale='log');a.axhline(1,color='k',ls='--',label='1% gate');a.legend(fontsize=7);a.grid(axis='y',alpha=.2)
    ax[0].set_title('Scalar figures of merit');ax[1].set_title('Volume-weighted field differences');fig.savefig(args.out/'axisymmetric_convergence.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,2.8),layout='constrained')
    z=np.array([0,10.16,10.16,15.24,15.24,76.2]);r=np.array([7.62,7.62,10.16,10.16,7.62,7.62])
    ax.fill_between(z,r,12.7,color='#d3e7f2');ax.plot(z,r,color='#c84233',lw=2,label='Heated wall: 20 kW/m²');ax.plot([0,76.2],[12.7,12.7],color='#333333',label='Adiabatic duct')
    ax.annotate('Developed inlet',xy=(0,11.2),xytext=(5,13.4),arrowprops={'arrowstyle':'->'});ax.annotate('Pressure outlet',xy=(76.2,11.2),xytext=(63,13.4),arrowprops={'arrowstyle':'->'});ax.set(xlim=(-1,77.2),ylim=(6.9,14.2),xlabel='Axial position (mm)',ylabel='Radius (mm)',title='Steady stepped-annulus geometry (meridional section; radial scale enlarged)');ax.legend(loc='lower right',fontsize=8);fig.savefig(args.out/'steady_geometry.png',dpi=150);plt.close(fig)
    if not qualification:raise SystemExit(1)
if __name__=='__main__':main()
