import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.inflation import InflationZone,meshInflatedSection,meshInflatedVolume
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.quality import elementQuality
from numericalResearch.meshing.refinement import refineMesh
G=HelicalBundle(.00762,.010944,1,.1016,.0185,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)
Z=InflationZone(G.pinAt(1,1).wire.name,1e-5,3,1.2,.00015)

def testInflatedSection():
    m=meshInflatedSection(G,0,.00065,[Z]); zone=m.metrics['inflationZones'][0]
    assert np.isclose(zone['totalThickness'],36.4e-6)
    assert zone['contour']==G.pinAt(1,1).name and zone['requestedSurface']==Z.surface
    assert m.metrics['relativeAreaError']<1e-8
    assert len(G.pinAt(1,1).wire.surface(m).facets)>0
    assert zone['acceptedColumns']>0
    assert len(zone['seedNodeIds'])==zone['acceptedColumns']
    assert set(np.ravel(zone['seedNodeIds']))==set(m.metrics['protectedNodeIds'])
    assert np.all(elementQuality(m.points,m.triangles)['measure']>0)
    dual=meshInflatedSection(G,0,.00065,[Z,InflationZone(G.pinAt(1,1).name,1e-5,3)])
    assert {z['requestedSurface'] for z in dual.metrics['inflationZones']}=={Z.surface,G.pinAt(1,1).name}
    assert all(z['acceptedColumns']>0 for z in dual.metrics['inflationZones'])
    assert len(set(dual.metrics['protectedNodeIds']))==sum(z['acceptedColumns']*z['layers'] for z in dual.metrics['inflationZones'])
    # Thick columns may be rejected locally; valid accepted columns remain protected.
    try:
        thick=meshInflatedSection(G,0,.00065,[InflationZone(Z.surface,.001,3)])
    except ValueError as exc:
        assert 'No valid inflation columns' in str(exc)
    else:
        assert thick.metrics['inflationZones'][0]['rejectedColumns']>0

def testInflatedVolumeRestart(tmp_path):
    m=meshInflatedVolume(G,.00065,.00025,(0,.001),[Z],minQuality=.05)
    assert m.metrics['faceConnectedComponents']==1 and m.metrics['wallCentroidResidualMax']<1e-5
    assert sum(len(m.surface(n).facets) for n in m.surfaceNames)==len(m.boundaryFaces)
    assert len(G.pinAt(1,1).wire.surface(m).facets)>0
    r=importMesh(exportMesh(m,G,tmp_path/'volume'),G)
    assert np.array_equal(m.tetrahedra,r.tetrahedra) and m.metrics['inflationZones']==r.metrics['inflationZones']
    with pytest.raises(ValueError): refineMesh(m,G)
