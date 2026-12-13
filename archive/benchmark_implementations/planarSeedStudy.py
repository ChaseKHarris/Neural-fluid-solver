"""One-factor seed sensitivities for the common Benchmark 010/011 geometry."""
from dataclasses import replace
from pathlib import Path
import json
import csv
import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.inflation import InflationZone
from numericalResearch.meshing.seededMesh import meshSeededSection,meshSeededVolume
from numericalResearch.meshing.quality import elementQuality
from numericalResearch.meshing.quality import prismQuality
from numericalResearch.meshing.meshIO import exportMesh,importMesh


def summarize(mesh,threshold):
    e=mesh.triangles if hasattr(mesh,'triangles') else mesh.prisms
    q=(prismQuality(mesh.points,e) if hasattr(mesh,'prisms') else elementQuality(mesh.points,e))['quality']
    core=q[:mesh.metrics['coreElements']] if 'coreElements' in mesh.metrics else q
    return dict(elements=len(e),nodes=mesh.nodeCount,minimumQuality=float(q.min()),qualityP01=float(np.quantile(q,.01)),medianQuality=float(np.median(q)),percentBelow=float(100*np.mean(q<threshold)),coreMinimum=float(core.min()),corePercentBelow=float(100*np.mean(core<threshold)),metrics=mesh.metrics)


def runPlanarSeedStudy(caseDirectory,outputDirectory,volume=True):
    import matplotlib.pyplot as plt
    from numericalResearch.meshing.qualityHotspots import plotQualityHotspots
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text())
    c=cfg['planarStudy']
    g=HelicalBundle(**cfg['geometry'])
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=False)
    exportGeometry(g,out/'geometry.json')
    base=dict(c['baseline'])
    threshold=c['qualityThreshold']
    rows=[]
    def run(factor,value,volumeCase=False):
        params=base|{factor:value}
        seeds=BundleSeeds(**{k:params[k] for k in ('pinCircumferentialPoints','wireCircumferentialPoints','wireBias','minimumGapCells','maximumGapCells','axialPlanes','fluidGapDivisor')})
        zone=InflationZone.fromThickness(g.pinAt(1,1).wire.name,params['totalThickness'],params['layers'],params['growth'],params['tangentialSpacing'])
        opts=dict(seeds=seeds,zones=[zone],chordTolerance=c['chordTolerance'],coreRefinementIterations=params['coreIterations'],coreRefinementOptions=dict(maxSplitFraction=params['maxSplitFraction'],maxSplits=300,maxSmooth=1000,targetQuality=.2))
        try:
            m=meshSeededVolume(g,c['zRange'],**opts,maxElements=2_000_000) if volumeCase else meshSeededSection(g,c['zRange'][0],**opts)
            r=dict(factor=factor,value=value,dimension=3 if volumeCase else 2,fluidSpacing=seeds.fluidSpacing(g),parameters=params,status='ok',**summarize(m,threshold))
            print(factor,value,r['elements'],r['minimumQuality'],r['percentBelow'],flush=True)
            if r['percentBelow']>0 or volumeCase and value==c['selectedAxialPlanes']:
                fig=plotQualityHotspots(m,g,threshold)
                fig.savefig(out/(factor+'-'+str(value)+'-hotspots.png'),dpi=110,bbox_inches='tight')
                plt.close(fig)
        except (ValueError,RuntimeError,MemoryError) as exc:
            r=dict(factor=factor,value=value,dimension=3 if volumeCase else 2,status='failed',error=str(exc),parameters=params)
            m=None
            print('FAILED',factor,value,str(exc),flush=True)
        rows.append(r)
        (out/'planarQuality.json').write_text(json.dumps(dict(minimumGap=g.minimumGap,qualityThreshold=threshold,rows=rows),indent=2)+'\n')
        return m,r
    for key,values in c['sweeps'].items():
        for value in values:
            run(key,value)
    # Axial sweep uses a coarser core to keep the study within a bounded memory budget.
    if volume:
        base['fluidGapDivisor']=c['volumeGapDivisor']
        base['coreIterations']=c['volumeCoreIterations']
        for value in c['axialPlaneTrials']:
            m,r=run('axialPlanes',value,True)
            if m is not None and value==c['selectedAxialPlanes']:
                assert np.array_equal(np.unique(m.points[:,2]),np.linspace(*c['zRange'],value))
                path=exportMesh(m,g,out/'selectedVolume')
                restored=importMesh(path,importGeometry(out/'geometry.json'))
                assert np.array_equal(m.points,restored.points) and np.array_equal(m.prisms,restored.prisms)
    # Exercise real bisection, rather than relying on the inactive nominal loop.
    seed=BundleSeeds(fluidGapDivisor=6)
    zone=InflationZone.fromThickness(g.pinAt(1,1).wire.name,36.4e-6,3,1.2,.00015)
    active=meshSeededSection(g,0,seed,[zone],coreRefinementIterations=6,coreRefinementOptions=dict(maxSplitFraction=.15,maxSplits=300,maxSmooth=1000,targetQuality=.65))
    (out/'activeRefinement.json').write_text(json.dumps(active.metrics['coreRefinementHistory'],indent=2)+'\n')
    for key in dict.fromkeys(r['factor'] for r in rows):
        rr=[r for r in rows if r['factor']==key and r['status']=='ok']
        failed=[r for r in rows if r['factor']==key and r['status']!='ok']
        if not rr:
            continue
        scale=1e6 if key=='totalThickness' else 1
        xx=[r['value']*scale for r in rr]
        fig,ax=plt.subplots(2,1,figsize=(6.8,6),sharex=True)
        ax[0].plot(xx,[r['minimumQuality'] for r in rr],'o-',label='Minimum')
        ax[0].plot(xx,[r['qualityP01'] for r in rr],'s--',label='1st percentile')
        ax[0].axhline(threshold,ls=':',color='gray')
        ax[0].legend()
        ax[0].set_ylabel('Mean-ratio quality')
        ax[1].plot(xx,[r['percentBelow'] for r in rr],'o-',label='All elements')
        ax[1].plot(xx,[r['corePercentBelow'] for r in rr],'s--',label='Core')
        ax[1].set_ylabel(f'Elements below {threshold:g} (%)')
        ax[1].set_xlabel('totalThickness (µm)' if key=='totalThickness' else key)
        ax[1].legend()
        for row in failed:
            for a in ax:
                a.axvline(row['value']*scale,color='firebrick',ls='--')
            ax[0].annotate('Rejected',(row['value']*scale,.02),rotation=90,color='firebrick',fontsize=8)
        fig.suptitle(f'{key}: {rr[0]["dimension"]}D one-factor sensitivity')
        fig.tight_layout()
        fig.savefig(out/(key+'.svg'))
        plt.close(fig)
    fields=['factor','value','dimension','status','fluidSpacing','elements','nodes','minimumQuality','qualityP01','medianQuality','percentBelow','coreMinimum','corePercentBelow','error']
    with (out/'planarQuality.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    return rows
