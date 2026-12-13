"""Execute and archive the axisymmetric stepped-annulus benchmark."""
import json,time
from pathlib import Path
import numpy as np
from numericalResearch.solvers.axisymmetric import SteppedAnnulus,AxisymmetricSolver

def runSteppedCase(cfg,mode,n,dt,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);end=cfg['study']['endTime']
    m=SteppedAnnulus(**cfg['geometry'],nr=n,nz=cfg['study']['axialCellsPerRadialCell']*n)
    s=AxisymmetricSolver(m,mode,**cfg['liquid']);hist=[];snap=[];begin=time.time()
    if abs(round(end/dt)*dt-end)>1e-10 or dt<=0:raise ValueError('Time step must divide duration')
    for j in range(round(end/dt)):
        s.step(dt)
        if not np.isfinite(s.u).all() or np.max(abs(s.u))>10:raise RuntimeError('Unstable')
        if abs(s.t*4-round(s.t*4))<1e-8 or j==round(end/dt)-1:
            hist.append(s.metrics());snap.append((s.u.copy(),s.T.copy(),s.p.copy(),s.k.copy(),s.w.copy(),s.nut.copy()))
    name=f'{mode}_{n}_{dt:g}'
    data=dict(mode=mode,nr=n,nz=m.nz,dt=dt,cells=m.n,history=hist,seconds=time.time()-begin,heatedArea=m.A[m.hot].sum(),inletFlow=s.Q)
    (out/(name+'.json')).write_text(json.dumps(data,indent=2))
    np.savez_compressed(out/(name+'.npz'),r=m.r,z=m.z,mask=m.mask,rf=m.rf,zf=m.zf,V=m.V,times=[h['t'] for h in hist],u=[x[0] for x in snap],T=[x[1] for x in snap],p=[x[2] for x in snap],k=[x[3] for x in snap],omega=[x[4] for x in snap],nut=[x[5] for x in snap])
    return data

def plotSteppedDifferences(out,n=64,dt=.01):
    """All computed cell values, common signed scale across four times."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    out=Path(out)
    with np.load(out/f'laminar_{n}_{dt:g}.npz') as a,np.load(out/f'sst_{n}_{dt:g}.npz') as b:
        for key in ('rf','zf','mask','times'):
            if not np.array_equal(a[key],b[key]):raise ValueError('Incompatible meshes or times')
        for key,v,unit in [('velocity',(b['u']-a['u'])[:,:,0]*1000,'Axial velocity difference (mm/s)'),('temperature',b['T']-a['T'],'Temperature difference (K)')]:
            lim=max(float(np.abs(v).max()),1e-15)
            for i,t in enumerate(a['times']):
                field=np.full(a['mask'].shape,np.nan);field[a['mask']]=v[i]
                fig,ax=plt.subplots(figsize=(8,3.4))
                im=ax.pcolormesh(a['zf']*1000,a['rf']*1000,field,cmap='RdBu_r',norm=TwoSlopeNorm(0,-lim,lim),shading='flat')
                ax.set(xlabel='Axial z (mm)',ylabel='Radius r (mm)',title=f'SST minus laminar, t={t:.2f} s');ax.set_aspect('equal')
                fig.colorbar(im,ax=ax,label=unit);fig.tight_layout();fig.savefig(out/f'{key}-difference-{i}.png',dpi=150);plt.close(fig)
