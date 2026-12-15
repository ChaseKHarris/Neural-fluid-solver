"""Replay wall-protected inflation-strip relocation on the exact three-pin L0 archive."""
import argparse,json,io,zipfile
from pathlib import Path
from time import perf_counter
import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.protectedStripRelaxation import relaxProtectedStrips
from numericalResearch.meshing.sweptGeometryAudit import metricAudit
from numericalResearch.meshing.frozenMetricRelaxation import relaxSweep

def loadSource(path):
    if path.suffix=='.zip':
        with zipfile.ZipFile(path) as z:
            with np.load(io.BytesIO(z.read('L0/mesh.npz'))) as a:return {k:a[k] for k in a.files}
    if path.is_dir():
        matches=list(path.rglob('L0/mesh.npz'))
        if len(matches)!=1:raise ValueError('Expected one L0 archive')
        path=matches[0]
    with np.load(path) as a:return {k:a[k] for k in a.files}

def plots(variants, audits, rings, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    base=variants[0][1];q0=audits[0]['metric']
    it,k=np.unravel_index(np.argmin(q0),q0.shape)
    pts,_=base.evaluate(k,.5);center=pts[base.tri[it],:2].mean(0)*1e3
    centers=np.stack([pts[r[-1],:2].mean(0) for r in rings])*1e3
    ring=rings[np.argmin(np.linalg.norm(centers-center,axis=1))]
    pc=pts[ring[-1],:2].mean(0)*1e3;wall=pts[ring[0],:2]*1e3
    wire=wall[np.argmax(np.linalg.norm(wall-pc,axis=1))]
    lo=np.minimum(center,wire)-1.1;hi=np.maximum(center,wire)+1.1
    limits=((lo[0],hi[0]),(lo[1],hi[1]))
    def draw(ax,mm,q,slab,vmax,zoom=False,failed=False):
        p,_=mm.evaluate(slab,.5);p=p[:,:2]*1e3
        collection=PolyCollection(p[mm.tri],array=q[:,slab],cmap='viridis',
                                  norm=Normalize(0,vmax),edgecolors=(0,0,0,.47),linewidths=.19)
        ax.add_collection(collection);ax.autoscale();ax.set_aspect('equal');ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)')
        if zoom:ax.set_xlim(*limits[0]);ax.set_ylim(*limits[1])
        if failed:ax.add_collection(PolyCollection(p[mm.tri[q[:,slab]<.08]],facecolors='none',edgecolors='red',linewidths=.85))
        return collection
    for metric,vmax,label,name in [('metric',.25,'Frozen metric quality (slab minimum)','wire_metric'),
                                  ('scaledJacobian',1.,'Physical scaled Jacobian (slab minimum)','wire_scaled_jacobian')]:
        fig,axs=plt.subplots(1,len(variants),figsize=(4.6*len(variants),5),layout='constrained',squeeze=False);axs=axs[0]
        for ax,(title,mm),audit in zip(axs,variants,audits):
            col=draw(ax,mm,audit[metric],k,vmax,True,metric=='metric');ax.set_title(title)
        fig.colorbar(col,ax=axs,label=label,extend='max' if vmax<1 else 'neither',shrink=.8)
        fig.suptitle(f'Pin–wire inflation region, z={pts[0,2]*1e3:.2f} mm'+(' (red: q < 0.08)' if metric=='metric' else ''))
        fig.savefig(output/(name+'.png'),dpi=170);plt.close(fig)
    # Select the best candidate subject to the original user-independent quality protections.
    chosen=min(range(2,len(variants)),key=lambda i:((audits[i]['metric']<.08).sum(),-audits[i]['scaledJacobian'].min()))
    fig,axs=plt.subplots(2,3,figsize=(14,9),layout='constrained')
    for row,idx in enumerate((0,chosen)):
        title,mm=variants[idx]
        for j,slab in enumerate((0,k,len(base.z)-2)):
            ax=axs[row,j];col=draw(ax,mm,audits[idx]['metric'],slab,.25)
            ax.set_title(f'{title}, z={mm.evaluate(slab,.5)[0][0,2]*1e3:.2f} mm')
    fig.colorbar(col,ax=axs.ravel(),label='Frozen metric quality (slab minimum)',extend='max',shrink=.8)
    fig.savefig(output/'matched_sections.png',dpi=170);plt.close(fig)
    return variants[chosen][0]

def run(archive,output,prior=None):
    output.mkdir(parents=True,exist_ok=True);data=loadSource(archive)
    p=data['points'];c=data['cells'];a=data['targetAxes'];s=data['targetSpacing']
    rings=tuple(data['ringNodes_'+str(i)] for i in range(3));m=CubicSweep(p,c,0)
    labels=np.full(len(m.tri),4,int)
    for ids in rings:
        for j in range(len(ids)-1):labels[np.all(np.isin(m.tri,ids[j:j+2]),axis=1)]=j
    movable=np.zeros(m.n,bool)
    for ids in rings:movable[ids[1:-1].ravel()]=True
    movable[m.tri[labels==4].ravel()]=False
    variants=[('Original',m)];reports=[]
    if prior:
        with np.load(prior) as r:prev=CubicSweep(r['points'],c,0)
    else:prev=relaxSweep(m,a,s,movable).mapping
    variants.append(('First relaxation',prev))
    for name,nf,weight,target,it,upper,az,rr in [('Protected A',.22,1,.40,90,1.35,0,0),
        ('Protected B',.34,2,.40,100,1.35,0,0),('Protected C',.50,2,.45,110,1.50,.025,.015)]:
        clock=perf_counter()
        trial=relaxProtectedStrips(m,a,s,movable,rings=rings,normalFraction=nf,scaledWeight=weight,
             scaledTarget=target,scaledFloor=.30,maxIterations=it,optimizationMargin=.15,heightBounds=(.70,upper),
             axialSmoothness=az,ringSmoothness=rr)
        row=dict(name=name,seconds=perf_counter()-clock,**trial.report)
        reports.append(row);print(json.dumps(row),flush=True);variants.append((name,trial.mapping))
        np.savez_compressed(output/(name.replace(' ','')+'.npz'),points=trial.mapping.points,cells=c)
        (output/'study.json').write_text(json.dumps(reports,indent=2))
    audits=[metricAudit(mm,a,s) for _,mm in variants]
    for (name,mm),q in zip(variants,audits):
        print(name,'failed',int((q['metric']<.08).sum()),'minimum',q['metric'].min(),'scaled J',q['scaledJacobian'].min(),flush=True)
    selected=plots(variants,audits,rings,output)
    print('Best protected candidate for inspection:',selected,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--prior',type=Path)
    args=parser.parse_args();run(args.archive,args.output,args.prior)
