"""Reusable benchmark workflow for secondary junctions, plane coupling and mesh refinement."""
from dataclasses import replace
from pathlib import Path
import json
import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry
from numericalResearch.geometry.secondary import secondaryBridges
from numericalResearch.meshing.fittedSection import meshFittedSection
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.meshing.periodicVolume import meshPeriodicVolume
from numericalResearch.meshing.planes import couplePlanes
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.plotting import plotMeshArchive,plotPlane,plotMeshQuality


def runAdaptiveMeshStudy(caseDirectory,outputDirectory,includeFullVolume=False):
    import matplotlib.pyplot as plt
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text())
    spec=cfg['adaptiveVerification']
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=False)
    g=HelicalBundle(**cfg['geometry'])
    restored=importGeometry(exportGeometry(g,out/'geometry.json'))
    def save(fig,name):
        fig.savefig(out/name,bbox_inches='tight',dpi=130)
        plt.close(fig)
    def restart(m,name):
        path=exportMesh(m,g,out/name)
        r=importMesh(path,restored)
        assert np.array_equal(m.points,r.points)
        e='triangles' if hasattr(m,'triangles') else 'tetrahedra'
        assert np.array_equal(getattr(m,e),getattr(r,e))
        for tag in m.surfaceNames:
            assert np.array_equal(m.surface(tag).facets,r.surface(tag).facets)
        return r
    secondary=replace(g,**spec['secondary'])
    junctions=[]
    for z in spec['junctionStations']:
        poly=secondary.section(z)
        junctions.append(dict(z=z,bridges=len(list(secondaryBridges(secondary,z))),fluidArea=poly.area,sectionComponents=len(poly.geoms) if poly.geom_type=='MultiPolygon' else 1,baseArea=g.section(z).area))
    rows=[]
    meshes={}
    for i,params in enumerate(spec['planes']):
        m=meshFittedSection(g,**params)
        name=f'plane-{m.axis}'
        meshes[m.axis]=restart(m,name)
        save(plotMeshArchive(out/name,restored),name+'.png')
        rows.append(dict(request=params,roundTrip=True,**m.metrics))
    coupling=couplePlanes(meshes['x'],meshes['z'],spec['couplingSpacing'])
    np.savez_compressed(out/'coupling-x-z.npz',**coupling)
    crop=[]
    for n in spec['backgroundIterations']:
        m=meshCutVolume(g,geometryRefinementIterations=n,**spec['crop'])
        name=f'crop-{n}'
        r=restart(m,name)
        save(plotMeshArchive(out/name,restored),name+'.png')
        save(plotMeshQuality(r),name+'-quality.png')
        crop.append(dict(backgroundIterations=n,roundTrip=True,**m.metrics))
    full=None
    if includeFullVolume:
        m=meshPeriodicVolume(g,**spec['periodic'])
        full=dict(request=spec['periodic'],**m.metrics)
        # Do not freeze an unqualified full-length mesh as a reference artifact.
    result=dict(status='adaptive_prototypes_not_CFD_qualified',junctions=junctions,planes=rows,couplingSamples=len(coupling['points']),crop=crop,fullVolume=full)
    (out/'adaptiveVerification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result
