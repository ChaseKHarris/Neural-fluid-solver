"""Research mesh-quality sweep using the public geometry and meshing APIs."""
import argparse
from pathlib import Path
import json
import csv
import numpy as np
from scipy.integrate import trapezoid
from numericalResearch.geometry import HelicalBundle, exportGeometry, importGeometry
from numericalResearch.meshing import (RadialPrismMesher, BundleSeeds, RefinementSettings, InflationZone, PeriodicPair, elementQuality, prismQuality, plotPrismLayer, plotTriangleQuality, exportMesh, importMesh)


# Geometry, meshing controls and sweep values are visible in this implementation.
CASE = {
    "geometry": {
        "pinDiameter": 0.00762,
        "pinPitch": 0.010944,
        "rings": 1,
        "length": 0.1016,
        "outerSize": 0.0185,
        "outerShape": "circle",
        "wireDiameter": 0.0015,
        "wireOverlap": 0.00015,
        "wrapPitch": 0.1016,
        "junctionFill": 0.5,
    },
    "qualityThreshold": 0.05,
    "baseline": {
        "pinCircumferentialPoints": 96,
        "wireCircumferentialPoints": 8,
        "fluidGapDivisor": 3,
        "axialPlanes": 65,
        "radialCells": 3,
        "supportFraction": 0.5,
        "totalThickness": 0,
        "layers": 3,
        "growth": 1.2,
        "iterations": 2,
        "targetQuality": 0.7,
        "maxFlips": 300,
        "optimizeDiagonals": True,
        "interiorPattern": "triangular",
    },
    "sectionSweeps": {
        "pinCircumferentialPoints": [48, 96, 192],
        "wireCircumferentialPoints": [8, 16, 24],
        "fluidGapDivisor": [2, 3, 6, 10, 15],
        "radialCells": [2, 3, 5],
        "supportFraction": [0.25, 0.5, 0.8],
        "totalThickness": [0, 18.2, 36.4, 72.8],
        "layers": [1, 3, 6],
        "growth": [1, 1.2, 1.4],
        "iterations": [0, 1, 2, 4, 6],
        "maxFlips": [0, 300],
        "interiorPattern": ["cartesian", "triangular"],
    },
    "volumeSweeps": {
        "axialPlanes": [17, 33, 65, 129],
        "pinCircumferentialPoints": [48, 96, 192],
        "totalThickness": [0, 36.4],
        "optimizeDiagonals": [False, True],
        "radialCells": [2, 3, 5],
    },
    "volumeAngularPlanes": 129,
    "selected": {
        "pinCircumferentialPoints": 96,
        "axialPlanes": 65,
        "radialCells": 2,
    },
    "combined": {
        "pinCircumferentialPoints": 192,
        "axialPlanes": 129,
        "radialCells": 2,
    },
}


def makeMesher(g, p: dict) -> RadialPrismMesher:
    """Translate the explicitly chosen study settings into a reusable mesher."""
    seeds=BundleSeeds(pinCircumferentialPoints=p['pinCircumferentialPoints'],wireCircumferentialPoints=p['wireCircumferentialPoints'],wireBias=1,minimumGapCells=4,maximumGapCells=6,axialPlanes=p['axialPlanes'],fluidGapDivisor=p['fluidGapDivisor'])
    zones=() if p['totalThickness']==0 else (InflationZone.fromThickness(g.pinAt(1,1).wire.name,p['totalThickness']*1e-6,p['layers'],p['growth'],.0006),)
    refine=RefinementSettings(iterations=p['iterations'],targetQuality=p['targetQuality'],maxFlips=p['maxFlips'],maxSmooth=500,maxSplits=100)
    return RadialPrismMesher(seeds,zones,refine,angularPoints=48,radialCells=p['radialCells'],supportFraction=p['supportFraction'],optimizeDiagonals=p['optimizeDiagonals'],interiorPattern=p['interiorPattern'])


def summarize(m, threshold: float) -> dict:
    """Record all-cell and region-wise mesh-quality statistics."""
    d=prismQuality(m.points,m.cells) if m.cellType=='prism' else elementQuality(m.points,m.cells)
    q=d['quality']
    inflation=np.zeros(len(q),bool)
    for zone in m.metrics['inflationZones']:
        for r in zone['ranges']:
            inflation[r['start']:r['stop']]=True
    def stat(x):
        return dict(minimum=float(x.min()),p01=float(np.quantile(x,.01)),median=float(np.median(x)),percentBelow=float(100*np.mean(x<threshold))) if len(x) else None
    return dict(elements=len(q),nodes=m.nodeCount,quality=stat(q),nonInflation=stat(q[~inflation]),inflation=stat(q[inflation]),exteriorCore=stat(q[:m.metrics['coreElements']]),aspectP95=float(np.quantile(d['aspect'],.95)),metrics=m.metrics)


def runPeriodicPrismStudy(cfg: dict, outputDirectory: Path, dimension: str = 'both', factors: list[str] | None = None, saveMesh: bool = False) -> list[dict]:
    """Resume individual factor groups by supplying factors; write actual results/plots."""
    import matplotlib.pyplot as plt
    g=HelicalBundle(**cfg['geometry'])
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=True)
    exportGeometry(g,out/'geometry.json')
    threshold=cfg['qualityThreshold']
    base=cfg['baseline']
    path=out/'results.json'
    rows=json.loads(path.read_text())['rows'] if path.exists() else []
    for dim,key in [(2,'sectionSweeps'),(3,'volumeSweeps')]:
        if dimension!='both' and dimension!=str(dim):
            continue
        for factor,values in cfg[key].items():
            if factors and factor not in factors:
                continue
            for v in values:
                if any(r['dimension']==dim and r['factor']==factor and r['value']==v for r in rows):
                    continue
                p=base|{factor:v}
                if factor in ('layers','growth'):
                    p['totalThickness']=36.4
                if dim==3 and factor=='pinCircumferentialPoints':
                    p['axialPlanes']=cfg['volumeAngularPlanes']
                try:
                    strategy=makeMesher(g,p)
                    m=strategy.section(g) if dim==2 else strategy.volume(g)
                    r=dict(dimension=dim,factor=factor,value=v,status='ok',parameters=p,**summarize(m,threshold))
                    if dim==3:
                        pair=PeriodicPair.fromMesh(m,'inlet','outlet',(0,0,g.length))
                        r['seamMismatch']=pair.maximumMismatch
                        fig=plotPrismLayer(m,metric='prism',threshold=threshold)
                        fig.savefig(out/f'{dim}D-{factor}-{v}-layer.png',dpi=130,bbox_inches='tight')
                        plt.close(fig)
                    elif r['quality']['percentBelow']>0:
                        fig=plotTriangleQuality(m,threshold)
                        fig.savefig(out/f'{dim}D-{factor}-{v}-layer.png',dpi=130,bbox_inches='tight')
                        plt.close(fig)
                    print(dim,factor,v,r['elements'],r['quality'],flush=True)
                except (ValueError,RuntimeError,MemoryError) as exc:
                    r=dict(dimension=dim,factor=factor,value=v,status='rejected',parameters=p,error=str(exc))
                    print(r,flush=True)
                rows.append(r)
                previous=json.loads(path.read_text()) if path.exists() else {}
                previous.update(status='mesh_verification_not_CFD',geometry=cfg['geometry'],minimumGap=g.minimumGap,threshold=threshold,rows=rows)
                path.write_text(json.dumps(previous,indent=2)+'\n')
    if dimension in ('3','both') and (not factors or 'combined' in factors or saveMesh):
        data=json.loads(path.read_text()) if path.exists() else dict(status='mesh_verification_not_CFD',geometry=cfg['geometry'],minimumGap=g.minimumGap,threshold=threshold,rows=rows)
        if 'combined' not in data:
            p=base|cfg['combined']
            m=makeMesher(g,p).volume(g)
            record=summarize(m,threshold)
            record['parameters']=p
            record['seamMismatch']=PeriodicPair.fromMesh(m,'inlet','outlet',(0,0,g.length)).maximumMismatch
            data['combined']=record
            for metric in ('prism','triangle'):
                fig=plotPrismLayer(m,metric=metric,threshold=threshold)
                fig.savefig(out/f'combined-{metric}-layer.png',dpi=150,bbox_inches='tight')
                plt.close(fig)
        if saveMesh:
            p=base|cfg['selected']
            m=makeMesher(g,p).volume(g)
            restored=importMesh(exportMesh(m,g,out/'selectedMesh'),importGeometry(out/'geometry.json'))
            assert np.array_equal(restored.points,m.points) and np.array_equal(restored.cells,m.cells)
            assert all(np.array_equal(m.surface(n).facets,restored.surface(n).facets) for n in m.surfaceNames)
            data['restart']=dict(parameters=p,elements=m.cellCount,nodes=m.nodeCount,exactRoundTrip=True)
        z=np.linspace(0,g.length,9)
        ref=float(trapezoid([g.section(float(zz),1e-8).area for zz in z],z))
        data['referenceVolume']=ref
        if 'combined' in data:
            data['combined']['relativeVolumeError']=abs(data['combined']['metrics']['volume']/ref-1)
        path.write_text(json.dumps(data,indent=2)+'\n')
    for dim,factor in dict.fromkeys((r['dimension'],r['factor']) for r in rows):
        cases=[r for r in rows if r['dimension']==dim and r['factor']==factor]
        values=[str(r['value']) for r in cases]
        idx=np.arange(len(cases))
        fig,axes=plt.subplots(2,1,figsize=(7,6),sharex=True)
        for metric,style in [('minimum','o-'),('p01','s--')]:
            axes[0].plot(idx,[r['quality'][metric] if r['status']=='ok' else np.nan for r in cases],style,label=metric)
        axes[0].axhline(threshold,ls=':',color='gray')
        axes[0].legend()
        axes[0].set_ylabel('Mean-ratio quality')
        for field,style in [('quality','o-'),('nonInflation','s--')]:
            axes[1].plot(idx,[r[field]['percentBelow'] if r['status']=='ok' and r[field] else np.nan for r in cases],style,label='All' if field=='quality' else 'Non-inflation')
        axes[1].legend()
        axes[1].set_ylabel(f'Below {threshold:g} (%)')
        axes[1].set_xticks(idx,values)
        axes[1].set_xlabel(factor)
        for i,r in enumerate(cases):
            if r['status']!='ok':
                for a in axes:
                    a.axvline(i,ls='--',color='firebrick')
        fig.suptitle(f'{dim}D {factor} sensitivity')
        fig.tight_layout()
        fig.savefig(out/f'{dim}D-{factor}.svg')
        plt.close(fig)
    with (out/'summary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['dimension','factor','value','status','elements','minimum','p01','percentBelow','wallMax_m','wallRMS_m'])
        for r in rows:
            q=r.get('quality',{})
            m=r.get('metrics',{})
            w.writerow([r['dimension'],r['factor'],r['value'],r['status'],r.get('elements'),q.get('minimum'),q.get('p01'),q.get('percentBelow'),m.get('wallCentroidResidualMax'),m.get('wallCentroidResidualRMS')])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("periodic-prism-results"))
    parser.add_argument("--dimension", choices=["2", "3", "both"], default="both")
    parser.add_argument("--factor", action="append")
    parser.add_argument("--save-mesh", action="store_true")
    args = parser.parse_args()
    runPeriodicPrismStudy(CASE, args.output, args.dimension, args.factor, args.save_mesh)
