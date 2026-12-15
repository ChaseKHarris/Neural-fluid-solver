"""Mesh-only replay of the archived L0 geometry with frozen-metric refinement."""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.selectiveSweepRefinement import refineSweep
from numericalResearch.meshing.frozenMetricRelaxation import relaxSweep
from numericalResearch.meshing.sweptGeometryAudit import metricAudit

HERE = Path(__file__).resolve().parent

def archivePath(path):
    if path.is_file():
        return path
    matches = sorted(path.rglob('L0/mesh.npz'))
    if len(matches) != 1:
        raise ValueError(f'Expected one L0/mesh.npz, found {matches}')
    return matches[0]

def describe(mapping, axes, spacing, labels, threshold):
    q = metricAudit(mapping, axes, spacing)
    names = ('Inflation 1','Inflation 2','Transition 1','Transition 2','Core')
    rows = []
    for i, name in enumerate(names):
        mask = labels == i
        if not mask.any():
            continue
        rows.append(dict(region=name,cells=int(q['metric'][mask].size),
                         failures=int((q['metric'][mask]<threshold).sum()),
                         minMetric=float(q['metric'][mask].min()),
                         minPhysical=float(q['physical'][mask].min()),
                         minScaledJacobian=float(q['scaledJacobian'][mask].min()),
                         maxSkewness=float(q['skewness'][mask].max())))
    return q, rows

def plots(base, before, final, after, threshold, directory):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    nz = len(base.z)-1
    slabs = [0,nz//2,nz-1]
    fig,ax = plt.subplots(2,3,figsize=(13,8),constrained_layout=True)
    for row,(mapping,q) in enumerate(((base,before),(final,after))):
        for j,k in enumerate(slabs):
            points,_ = mapping.evaluate(k,.5)
            tri = mapping.tri
            a=ax[row,j]
            c=a.tripcolor(points[:,0]*1e3,points[:,1]*1e3,tri,facecolors=q[:,k],
                          vmin=0,vmax=max(.15,threshold),cmap='viridis',edgecolors='none')
            bad=points[tri[q[:,k]<threshold],:2]*1e3
            a.add_collection(PolyCollection(bad,facecolors='none',edgecolors='red',linewidths=.65))
            a.set_aspect('equal');a.set_title(f"{'Before' if row==0 else 'After'}, z={points[0,2]*1e3:.2f} mm")
            a.set_xlabel('x (mm)');a.set_ylabel('y (mm)')
    fig.colorbar(c,ax=ax.ravel().tolist(),label='Frozen metric quality (red outlines: below gate)')
    fig.savefig(directory/'qualityPlanes.png',dpi=150);plt.close(fig)
    fig=plt.figure(figsize=(11,5),constrained_layout=True)
    for j,(mapping,q) in enumerate(((base,before),(final,after))):
        a=fig.add_subplot(1,2,j+1,projection='3d')
        bad=np.argwhere(q<threshold)
        # Display at most 400 worst cells, never remove cells from the audit.
        order=np.argsort(q[bad[:,0],bad[:,1]])[:400] if len(bad) else []
        faces=[]
        for i,k in bad[order]:
            lo=mapping.points.reshape(len(mapping.z),mapping.n,3)[k,mapping.tri[i]]*1e3
            hi=mapping.points.reshape(len(mapping.z),mapping.n,3)[k+1,mapping.tri[i]]*1e3
            faces.extend([lo,hi]+[np.array([lo[e],lo[(e+1)%3],hi[(e+1)%3],hi[e]]) for e in range(3)])
        if faces:
            a.add_collection3d(Poly3DCollection(faces,facecolors='tomato',edgecolors='darkred',alpha=.28,linewidths=.15))
        bounds=mapping.points*1e3
        for setter,coord in zip((a.set_xlim,a.set_ylim,a.set_zlim),bounds.T):
            setter(coord.min(),coord.max())
        a.set_box_aspect(np.ptp(bounds,axis=0));a.set_title(f"{'Before' if j==0 else 'After'}: {len(bad)} failures; showing {len(order)}")
        a.set_xlabel('x (mm)');a.set_ylabel('y (mm)');a.set_zlabel('z (mm)')
    fig.savefig(directory/'qualityHotspots3D.png',dpi=150);plt.close(fig)

def run(archive, output, passes=3, maxEdges=40, threshold=.08, blend=0., relax=False, iterations=60, displacement=.4):
    output.mkdir(parents=True,exist_ok=True)
    with np.load(archivePath(archive)) as data:
        m=CubicSweep(data['points'],data['cells'],blend)
        axes=data['targetAxes'];spacing=data['targetSpacing']
        rings=tuple(data['ringNodes_'+str(i)] for i in range(3))
    labels=np.full(len(m.tri),4,int)
    for ids in rings:
        for j in range(len(ids)-1):
            labels[np.all(np.isin(m.tri,ids[j:j+2]),axis=1)]=j
    if not (labels==4).any() or not (labels<4).any():
        raise ValueError('Expected both local strips and protected core')
    axes=axes.reshape(len(m.tri),len(m.z)-1,3,3)
    spacing=spacing.reshape(len(m.tri),len(m.z)-1,3)
    before,regions=describe(m,axes,spacing,labels,threshold)
    base=m; cert=m.determinantBounds()
    if cert['uncertifiedCells']:
        raise ValueError('Uncertified source geometry')
    report=dict(threshold=threshold,blend=blend,source=cert,regionsBefore=regions,passes=[])
    parent=np.arange(len(m.tri))
    if relax:
        movable=np.zeros(m.n,dtype=bool)
        for ids in rings:
            movable[ids[1:-1].ravel()]=True
        movable[m.tri[labels==4].ravel()]=False
        clock=perf_counter()
        trial=relaxSweep(m,axes,spacing,movable,threshold,maxIterations=iterations,displacementFraction=displacement)
        m=trial.mapping
        report['relaxation']=dict(seconds=perf_counter()-clock,**trial.report)
        print(json.dumps(report['relaxation']),flush=True)
    for i in range(passes):
        clock=perf_counter()
        r=refineSweep(m,axes,spacing,labels<4,threshold,maxEdges=maxEdges)
        m,axes,spacing=r.mapping,r.axes,r.spacing
        labels=labels[r.parent];parent=parent[r.parent]
        entry=dict(passNumber=i+1,seconds=perf_counter()-clock,**r.report)
        report['passes'].append(entry);print(json.dumps(entry),flush=True)
        if not entry['splitEdges']:
            break
    after,regions=describe(m,axes,spacing,labels,threshold)
    report['regionsAfter']=regions
    report['final']=m.determinantBounds()
    report['gatePassed']=bool((after['metric']>=threshold).all())
    report['volumeRelativeError']=abs(report['final']['volume']-cert['volume'])/cert['volume']
    if report['volumeRelativeError']>1e-12:
        raise RuntimeError('Refinement changed volume')
    (output/'study.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    np.savez_compressed(output/'refinedSweep.npz',points=m.points,cells=m.cells,controls=m.controls,
                        targetAxes=axes,targetSpacing=spacing,parent=parent,regions=labels)
    plots(base,before['metric'],m,after['metric'],threshold,output)
    print(json.dumps(report),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=HERE/'selectiveMeshResults')
    parser.add_argument('--passes',type=int,default=3)
    parser.add_argument('--max-edges',type=int,default=40)
    parser.add_argument('--threshold',type=float,default=.08)
    parser.add_argument('--blend',type=float,default=0.)
    parser.add_argument('--relax',action='store_true')
    parser.add_argument('--iterations',type=int,default=60)
    parser.add_argument('--displacement',type=float,default=.4)
    args=parser.parse_args()
    run(args.archive,args.output,args.passes,args.max_edges,args.threshold,args.blend,args.relax,args.iterations,args.displacement)
