"""Generate and persist geometry, section meshes and cut-volume prototypes."""
import json
from pathlib import Path
import numpy as np
import scipy
import shapely
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry
from numericalResearch.meshing.fittedSection import meshFittedSection
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.plotting import plotSection,plotSectionMesh,plotTetMesh,plotGeometry


def runHelicalMeshStudy(caseDirectory,outputDirectory):
    import matplotlib.pyplot as plt
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text())
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=False)
    g=HelicalBundle(**cfg['geometry'])
    spec=cfg['meshVerification']
    rows=[]
    volumes=[]
    restored=importGeometry(exportGeometry(g,out/'geometry.json'))
    def save(fig,name):
        fig.savefig(out/name,bbox_inches='tight',dpi=130)
        plt.close(fig)
    def persist(mesh,name):
        r=importMesh(exportMesh(mesh,g,out/name),restored)
        assert r.nodeCount==mesh.nodeCount
        for tag in mesh.surfaceNames:
            assert np.array_equal(r.surface(tag).facets,mesh.surface(tag).facets)
        return r
    save(plotGeometry(g,stations=13,selectedZ=spec['sections'][1]),'geometryPreview.png')
    for z in spec['sections']:
        save(plotSection(g,z,spec['chordTolerance']),f'plane-{z:g}.png')
        for h in spec['sectionSpacings']:
            m=meshFittedSection(g,z,h,spec['chordTolerance'])
            r=persist(m,f'section-{z:g}-{h:g}')
            assert np.array_equal(r.triangles,m.triangles) and np.array_equal(r.points,m.points)
            rows.append(dict(z=z,spacing=h,roundTrip=True,**m.metrics))
            if h==spec['sectionSpacings'][-1]:
                save(plotSectionMesh(r,limits=(23,29,-3,3)),f'mesh-{z:g}.png')
    for i,level in enumerate(spec['volumes']):
        m=meshCutVolume(g,**level)
        r=persist(m,f'volume-{i}')
        assert np.array_equal(r.tetrahedra,m.tetrahedra) and np.array_equal(r.points,m.points)
        volumes.append(dict(request=level,roundTrip=True,**m.metrics))
        if i==len(spec['volumes'])-1:
            save(plotTetMesh(r),'volume-detail.png')
    result=dict(status='mesh_prototypes_and_restart_verified_not_CFD',junctionFill=g.junctionFill,minimumGap=g.minimumGap,sections=rows,volumes=volumes,versions=dict(numpy=np.__version__,scipy=scipy.__version__,shapely=shapely.__version__))
    (out/'meshVerification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result
