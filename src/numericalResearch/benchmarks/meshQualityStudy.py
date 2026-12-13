"""Controlled cut-mesh quality study on a small seven-pin helical bundle."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry, importGeometry
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.meshing.refinement import qualityDiagnostics
from numericalResearch.meshing.meshIO import exportMesh, importMesh


def qualityRecord(mesh,g,referenceVolume,controls):
    d=qualityDiagnostics(mesh); q=d['quality']; s=controls['screening']; error=abs(mesh.metrics['volume']/referenceVolume-1)
    result=dict(mesh.metrics,referenceVolume=float(referenceVolume),relativeVolumeError=float(error),qualityP05=float(np.quantile(q,.05)),medianQuality=float(np.median(q)),fractionBelowThreshold=float(np.mean(q<controls['qualityThreshold'])),aspectP95=float(np.quantile(d['aspect'],.95)),maximumAspect=float(d['aspect'].max()),neighborRatioP95=float(np.quantile(d['sizeRatio'],.95)),maximumNeighborRatio=float(d['sizeRatio'].max()),longestEdgeP05=float(np.quantile(d['size'],.05)),longestEdgeP95=float(np.quantile(d['size'],.95)))
    result['screeningChecks']=dict(connected=mesh.metrics['faceConnectedComponents']==1,positiveMeasure=bool(np.min(d['measure'])>0),minimumQuality=bool(q.min()>=s['minimumQuality']),qualityP01=bool(np.quantile(q,.01)>=s['qualityP01']),volume=bool(error<=s['maximumRelativeVolumeError']),maximumWallResidual=mesh.metrics['wallCentroidResidualMax']<=s['maximumWallResidual'],rmsWallResidual=mesh.metrics['wallCentroidResidualRMS']<=s['rmsWallResidual'])
    result['screeningPass']=all(result['screeningChecks'].values()); return result,q


def referenceVolume(g,zRange,tolerance):
    """Independent polygon-section quadrature; circular duct and noncontacting wires."""
    z=np.linspace(*zRange,9); a=np.array([g.section(float(x),tolerance).area for x in z]); return float(trapezoid(a,z))


def runMeshQualityStudy(caseDirectory,outputDirectory,includeFull=False):
    import matplotlib.pyplot as plt
    from numericalResearch.meshing.plotting import plotTetMesh,plotMeshQuality
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text()); c=cfg['study']; g=HelicalBundle(**cfg['geometry']); out=Path(outputDirectory); out.mkdir(parents=True,exist_ok=False)
    exportGeometry(g,out/'geometry.json'); ref=referenceVolume(g,c['shortRange'],c['chordTolerance']); fullRef=referenceVolume(g,(0,g.length),c['chordTolerance']); h=c['baseSpacing']
    optimized=dict(cutMethod='pulling',snapFraction=c['snapFraction'],outerPadding=c['outerPadding'])
    adaptive=dict(wallSpacing=c['wallSpacing'],wallBand=c['wallBand'])
    trials=[('baseline',{}),('pulling',dict(cutMethod='pulling')),('snap',dict(cutMethod='pulling',snapFraction=c['snapFraction'])),('padded',optimized)]
    trials += [(f'adapt-{i}',dict(optimized,**adaptive,geometryRefinementIterations=i)) for i in c['backgroundIterations']]
    trials += [('adapt-2-polished',dict(optimized,**adaptive,geometryRefinementIterations=2,refinementIterations=2,refinementOptions=dict(targetQuality=.15,maxSmooth=2000,maxSplits=200)))]
    records=[]; fig,ax=plt.subplots(figsize=(8,5))
    for name,options in trials:
        m=meshCutVolume(g,h,h,zRange=c['shortRange'],**options); r,q=qualityRecord(m,g,ref,c); records.append(dict(name=name,controls=options,**r)); ax.plot(np.sort(q),np.arange(1,len(q)+1)/len(q),label=name)
        print(name,len(q),r['minimumTetQuality'],r['qualityP01'],r['relativeVolumeError'],r['screeningPass'],flush=True)
        if name=='adapt-2-polished':
            path=exportMesh(m,g,out/'selectedShortMesh'); restored=importMesh(path,importGeometry(out/'geometry.json')); assert np.array_equal(m.points,restored.points) and np.array_equal(m.tetrahedra,restored.tetrahedra)
            for tag in m.surfaceNames: assert np.array_equal(m.surface(tag).facets,restored.surface(tag).facets)
            rfig=plotTetMesh(restored); rfig.savefig(out/'selectedShortMesh.png',dpi=140,bbox_inches='tight'); plt.close(rfig)
            qfig=plotMeshQuality(restored,threshold=.15); qfig.savefig(out/'selectedQuality.png',dpi=140,bbox_inches='tight'); plt.close(qfig)
    ax.set(xlabel='Normalized mean-ratio quality',ylabel='Cumulative element fraction',xlim=(0,1),ylim=(0,1)); ax.axvline(c['qualityThreshold'],ls='--'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out/'qualityCDF.png',dpi=150); plt.close(fig)
    result=dict(status='mesh_quality_screening_not_CFD_validation',shortReferenceVolume=ref,fullReferenceVolume=fullRef,minimumGap=g.minimumGap,trials=records,full=None)
    (out/'qualityVerification.json').write_text(json.dumps(result,indent=2)+'\n')
    if includeFull:
        m=meshCutVolume(g,c['fullSpacing'],c['fullSpacing'],**optimized,maxGridCells=200000); r,_=qualityRecord(m,g,fullRef,c); result['full']=r; (out/'qualityVerification.json').write_text(json.dumps(result,indent=2)+'\n'); exportMesh(m,g,out/'fullMesh')
    return result


def runInflationStudy(caseDirectory,outputDirectory):
    """Explicit wall layers on selected component, core and short helical sweep."""
    import matplotlib.pyplot as plt
    from numericalResearch.meshing.inflation import InflationZone,meshInflatedSection,meshInflatedVolume
    from numericalResearch.meshing.plotting import plotInflationLayers
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text()); g=HelicalBundle(**cfg['geometry']); c=cfg['inflation']; out=Path(outputDirectory); out.mkdir(parents=True,exist_ok=False)
    zone=InflationZone(g.pinAt(c['ring'],c['position']).wire.name,**c['zone']); zones=[zone]; section=meshInflatedSection(g,c['zRange'][0],c['transverseSpacing'],zones,c['chordTolerance']); volume=meshInflatedVolume(g,c['transverseSpacing'],c['axialSpacing'],c['zRange'],zones,c['chordTolerance'],minQuality=.05)
    geom=importGeometry(exportGeometry(g,out/'geometry.json'))
    for name,mesh in [('section',section),('volume',volume)]:
        restored=importMesh(exportMesh(mesh,g,out/name),geom); assert restored.metrics['inflationZones']==mesh.metrics['inflationZones'] and np.array_equal(restored.points,mesh.points)
        fig=plotInflationLayers(restored,limits=(3.5,5.3,-1.1,1.1)); fig.savefig(out/(name+'Layers.png'),dpi=180,bbox_inches='tight'); plt.close(fig)
    summary=dict(status='layered_mesh_short_span_verified_not_CFD',section={k:v for k,v in section.metrics.items() if k!='contourNodes'},volume=volume.metrics,volumeError=abs(volume.metrics['volume']/referenceVolume(g,c['zRange'],cfg['study']['chordTolerance'])-1))
    (out/'inflationVerification.json').write_text(json.dumps(summary,indent=2)+'\n'); return summary
