"""Compare independent P1/P2/P3 scalar fields on identical archived geometry.

Optional relaxed geometry is compared separately. No CFD execution.
"""
import argparse,json
from pathlib import Path
import numpy as np
from numericalResearch.geometry.domainProfiles import bundleProfile
from numericalResearch.verification.coolingCase import CoolingCase
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.verification.axialOrderStudy import AxialOrderStudy,HelicalManufacturedField
from runSelectiveRefinement import archivePath

def run(archive,output,relaxed=None):
    output.mkdir(parents=True,exist_ok=True)
    with np.load(archivePath(archive)) as a:
        p=a['points'];c=a['cells']
        rings=tuple(a['ringNodes_'+str(i)] for i in range(3))
    centers=np.stack([p[ids[-1],:2].mean(axis=0) for ids in rings])
    case=CoolingCase(((1,1),(2,1),(2,2)));g=bundleProfile(case.geometry()[0]);pin=g.pins[0];w=pin.wire
    field=HelicalManufacturedField(centers,case.length,case.pitch,pin.radius+w.diameter/2-w.overlap)
    trials=[('original',p,c,1,1),('original',p,c,2,4),('original',p,c,3,6),('original',p,c,3,8)]
    if relaxed is not None:
        with np.load(relaxed) as b:
            rp,rc=b['points'],b['cells']
        trials.extend([('relaxed',rp,rc,1,1),('relaxed',rp,rc,3,6)])
    rows=[]
    for name,pts,cells,order,span in trials:
        mapping=CubicSweep(pts,cells,0.)
        r,u=AxialOrderStudy(pts,cells,field,mapping).run(order,span,quadratureOrder=5,errorQuadratureOrder=8)
        r.update(geometry=name)
        rows.append(r)
        (output/'study.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
        print('ORDER_RESULT',json.dumps(r),flush=True)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4.5),constrained_layout=True)
    for name in ('original','relaxed'):
        group=[r for r in rows if r['geometry']==name]
        if not group:continue
        for a,metric in zip(ax,('nearWireL2Error','nearWireGradientError')):
            a.scatter([r['nodes'] for r in group],[100*r[metric] for r in group],label=name)
            for r in group:a.annotate(f"P{r['order']}/{r['fieldPlanes']}",(r['nodes'],100*r[metric]),xytext=(4,5),textcoords='offset points',fontsize=8)
            a.set_xlabel('Scalar DOFs');a.set_ylabel(metric+' (%)');a.grid(alpha=.3);a.legend()
    fig.savefig(output/'accuracyCost.png',dpi=160);plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--relaxed',type=Path)
    a=parser.parse_args();run(a.archive,a.output,a.relaxed)
