from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.geometryIO import exportGeometry,importGeometry,geometryFingerprint
from numericalResearch.meshing.sectionMesh import meshSection,meshVolume
from numericalResearch.meshing.fittedSection import meshFittedSection
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.geometry.fields import clearance
from numericalResearch.meshing.meshIO import exportMesh,importMesh

G=HelicalBundle(.0508,.0518,1,2.,.0782,wireDiameter=.001,wireOverlap=.0001,wrapPitch=.2,junctionFill=.5)

def testGeometryRoundTrip(tmp_path):
    g=G.withPinWire(0,None); out=exportGeometry(g,tmp_path/'g.json'); restored=importGeometry(out)
    assert restored==g and geometryFingerprint(restored)==geometryFingerprint(g)
    assert restored.pinAt(1,1).wire is None
    assert np.isclose(restored.section(.05).area,g.section(.05).area)
    assert geometryFingerprint(G)==geometryFingerprint(importGeometry(exportGeometry(G,tmp_path/'full.json')))

def testMeshRoundTrip(tmp_path):
    meshes=[meshFittedSection(G,0,.0008),meshVolume(G,.001,.005,zRange=(0,.01)),meshCutVolume(G,.00015,.00025,zRange=(0,.001),xyBounds=(.024,-.002,.028,.002))]
    g=importGeometry(exportGeometry(G,tmp_path/'g.json'))
    for i,m in enumerate(meshes):
        path=exportMesh(m,G,tmp_path/str(i)); r=importMesh(path,g)
        assert r.nodeCount==m.nodeCount and r.surfaceNames==m.surfaceNames
        for name in r.surfaceNames:
            a,b=m.surface(name),r.surface(name); assert np.array_equal(a.facets,b.facets) and np.array_equal(a.coordinates,b.coordinates)
        if hasattr(m,'triangles'): assert np.array_equal(m.triangles,r.triangles) and np.array_equal(m.points,r.points)
        elif hasattr(m,'tetrahedra'): assert np.array_equal(m.tetrahedra,r.tetrahedra) and np.array_equal(m.points,r.points)
        else: assert np.array_equal(m.occupied,r.occupied)
        with pytest.raises(ValueError): importMesh(path,replace(G,junctionFill=.25))
        with (path/'surfaces.csv').open('a') as f: f.write('tamper\n')
        with pytest.raises(ValueError): importMesh(path,g)

def testQualityGate():
    with pytest.raises(RuntimeError): meshFittedSection(G,0,.0008,minQuality=.1)
    with pytest.raises(RuntimeError): meshCutVolume(G,.00015,.00025,zRange=(0,.001),xyBounds=(.024,-.002,.028,.002),minQuality=.1)
    xy=np.array([[.0258,0.],[.02635,0.],[0,0],[.1,0]])
    f,_=clearance(G,np.column_stack((xy,np.zeros(len(xy)))))
    assert np.array_equal(f>0,G.contains(xy,0))
