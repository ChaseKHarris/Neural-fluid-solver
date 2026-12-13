"""Reusable geometry/mesh evidence workflow for sectioned bundle cases."""
import json
from pathlib import Path
import numpy as np
import shapely
import scipy
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.sectionMesh import meshSection,meshVolume
from numericalResearch.meshing.plotting import plotSection,plotSectionMesh,plotVolumeMesh,plotGeometry


def runHelicalMeshStudy(caseDirectory,outputDirectory):
    import matplotlib.pyplot as plt
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text()); out=Path(outputDirectory); out.mkdir(parents=True,exist_ok=True)
    g=HelicalBundle(**cfg['geometry']); spec=cfg['meshVerification']; rows=[]; volumes=[]
    def save(fig,name):
        fig.savefig(out/name,bbox_inches='tight',dpi=130); plt.close(fig)
    save(plotGeometry(g,stations=13,selectedZ=spec['sections'][1]),'geometryPreview.png')
    for z in spec['sections']:
        save(plotSection(g,z,spec['chordTolerance']),f'plane-{z:g}.png')
        for h in spec['sectionSpacings']:
            m=meshSection(g,z,h,spec['chordTolerance']); rows.append(dict(z=z,spacing=h,**m.metrics))
            if h==spec['sectionSpacings'][-1]: save(plotSectionMesh(m,limits=(23,29,-3,3)),f'mesh-{z:g}.png')
    for i,level in enumerate(spec['volumes']):
        m=meshVolume(g,**level); assert m.layerHexes(0).shape[1]==8
        volumes.append(dict(request=level,**m.metrics)); save(plotVolumeMesh(m,layer=0),f'volume-layer-{i}.png')
    result=dict(status='geometry_and_prototype_mesh_verified_not_CFD',minimumGap=g.minimumGap,sections=rows,volumes=volumes,versions=dict(numpy=np.__version__,scipy=scipy.__version__,shapely=shapely.__version__))
    (out/'meshVerification.json').write_text(json.dumps(result,indent=2)+'\n'); return result
