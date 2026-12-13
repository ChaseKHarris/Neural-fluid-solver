"""Independent section and short-span prism screening for the flow benchmark."""
from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.inflation import InflationZone
from numericalResearch.meshing.settings import SeededMesher, RefinementSettings
from numericalResearch.geometry.planes import AxisPlane
from numericalResearch.meshing.meshIO import exportMesh,importMesh


def runSeededFlowMeshStudy(caseDirectory,outputDirectory):
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text())
    c=cfg['meshStudy']
    b=c['seeds']
    g=HelicalBundle(**cfg['geometry'])
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=False)
    restored=importGeometry(exportGeometry(g,out/'geometry.json'))
    s=BundleSeeds(**{k:b[k] for k in ('pinCircumferentialPoints','wireCircumferentialPoints','wireBias','minimumGapCells','maximumGapCells','axialPlanes','fluidGapDivisor')})
    s=replace(s,fluidGapDivisor=c['volumeGapDivisor'],axialPlanes=c['axialPlanes'])
    zone=InflationZone.fromThickness(g.pinAt(1,1).wire.name,b['totalThickness'],b['layers'],b['growth'],b['tangentialSpacing'])
    strategy=SeededMesher(s,(zone,),RefinementSettings(iterations=b['coreIterations'],maxSplitFraction=b['maxSplitFraction']),c['chordTolerance'])
    independent=SeededMesher(s,refinement=RefinementSettings(iterations=0),chordTolerance=c['chordTolerance'])
    def persist(m,name):
        r=importMesh(exportMesh(m,g,out/name),restored)
        assert np.array_equal(m.points,r.points)
        elements='prisms' if hasattr(m,'prisms') else 'triangles'
        assert np.array_equal(getattr(m,elements),getattr(r,elements))
        return m.metrics
    sections=[dict(axis='z',coordinate=c['sectionCoordinate'],metrics=persist(strategy.section(g,AxisPlane('z',c['sectionCoordinate'])),'section-z'))]
    for q in c['independentPlanes']:
        m=independent.section(g,AxisPlane(q['axis'],q['coordinate']),sampleSpacing=q['sampleSpacing'])
        sections.append(dict(axis=q['axis'],coordinate=q['coordinate'],metrics=persist(m,'section-'+q['axis'])))
    volume=strategy.volume(g,c['shortRange'])
    assert np.array_equal(np.unique(volume.points[:,2]),np.linspace(*c['shortRange'],s.axialPlanes))
    result=dict(status='short_span_mesh_screening_not_CFD',sections=sections,volume=persist(volume,'short-prism-volume'))
    (out/'meshVerification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("flow-mesh-results"))
    args = parser.parse_args()
    print(runSeededFlowMeshStudy(Path(__file__).resolve().parent, args.output)["status"])
