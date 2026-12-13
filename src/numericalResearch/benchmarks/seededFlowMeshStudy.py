"""Independent section and short-span prism screening for the flow benchmark."""
from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.inflation import InflationZone
from numericalResearch.meshing.seededMesh import meshSeededSection,meshSeededVolume
from numericalResearch.meshing.meshIO import exportMesh,importMesh


def runSeededFlowMeshStudy(caseDirectory,outputDirectory):
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text()); c=cfg['meshStudy']; b=c['seeds']; g=HelicalBundle(**cfg['geometry']); out=Path(outputDirectory); out.mkdir(parents=True,exist_ok=False)
    restored=importGeometry(exportGeometry(g,out/'geometry.json')); s=BundleSeeds(**{k:b[k] for k in ('pinCircumferentialPoints','wireCircumferentialPoints','wireBias','minimumGapCells','maximumGapCells','axialPlanes','fluidGapDivisor')}); s=replace(s,fluidGapDivisor=c['volumeGapDivisor'],axialPlanes=c['axialPlanes'])
    zone=InflationZone.fromThickness(g.pinAt(1,1).wire.name,b['totalThickness'],b['layers'],b['growth'],b['tangentialSpacing']); options=dict(chordTolerance=c['chordTolerance'],coreRefinementIterations=b['coreIterations'],coreRefinementOptions=dict(maxSplitFraction=b['maxSplitFraction'],maxSplits=300,maxSmooth=1000,targetQuality=.2))
    def persist(m,name):
        r=importMesh(exportMesh(m,g,out/name),restored); assert np.array_equal(m.points,r.points)
        elements='prisms' if hasattr(m,'prisms') else 'triangles'; assert np.array_equal(getattr(m,elements),getattr(r,elements)); return m.metrics
    sections=[dict(axis='z',coordinate=c['sectionCoordinate'],metrics=persist(meshSeededSection(g,c['sectionCoordinate'],s,[zone],**options),'section-z'))]
    for q in c['independentPlanes']:
        m=meshSeededSection(g,seeds=s,chordTolerance=c['chordTolerance'],**q); sections.append(dict(axis=q['axis'],coordinate=q['coordinate'],metrics=persist(m,'section-'+q['axis'])))
    volume=meshSeededVolume(g,c['shortRange'],s,[zone],**options); assert np.array_equal(np.unique(volume.points[:,2]),np.linspace(*c['shortRange'],s.axialPlanes))
    result=dict(status='short_span_mesh_screening_not_CFD',sections=sections,volume=persist(volume,'short-prism-volume'))
    (out/'meshVerification.json').write_text(json.dumps(result,indent=2)+'\n'); return result
