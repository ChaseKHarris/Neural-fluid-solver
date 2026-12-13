from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.secondary import secondaryBridges
from numericalResearch.geometry.fields import clearance
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.meshing.fittedSection import meshFittedSection
from numericalResearch.meshing.planes import couplePlanes
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.periodicVolume import meshPeriodicVolume
from numericalResearch.meshing.refinement import refineMesh
from numericalResearch.meshing.quality import qualityDiagnostics
from numericalResearch.meshing.plotting import plotMeshArchive

G=HelicalBundle(.0508,.0518,1,.02,.0782,wireDiameter=.001,wireOverlap=.0001,wrapPitch=.2,junctionFill=.5)

def testSecondary():
    g=replace(G,secondaryGapTolerance=.00015,secondaryJunctionFill=.5)
    bridges=list(secondaryBridges(g,0)); assert len(bridges)==4 and not list(secondaryBridges(g,.01))
    for p,q,b in bridges:
        P,W=b[:2]; c=p.wire.center(p,0); assert np.isclose(np.linalg.norm(P-q.center),q.radius,atol=1e-12); assert abs(np.dot(P-W,W-c))<1e-14
    assert g.section(0).area<G.section(0).area
    xy=np.random.default_rng(1).uniform(-.078,.078,(20000,2)); xyz=np.column_stack((xy,np.zeros(len(xy)))); f,_=clearance(g,xyz); assert np.array_equal(f>0,g.contains(xy,0))
    # actual shallow overlap permitted only when secondary treatment explicitly enabled
    g=replace(g,pinPitch=.05165); assert g.minimumGap<0 and g.section(0).is_valid
    with pytest.raises(ValueError): replace(G,pinPitch=.05165)

def testPlanes(tmp_path):
    a=meshFittedSection(G,.026,.002,axis='x',sampleSpacing=.0005); b=meshFittedSection(G,.01,.002,axis='z'); c=meshFittedSection(G,.001,.002,axis='y',sampleSpacing=.0005)
    for i,m in enumerate((a,b,c)):
        assert np.all(m.nodeCoordinates(np.arange(m.nodeCount))[:, 'xyz'.index(m.axis)]==m.coordinate)
        r=importMesh(exportMesh(m,G,tmp_path/str(i)),G); assert r.axis==m.axis and np.array_equal(r.points,m.points)
    d=couplePlanes(a,b,.0005); assert len(d['points'])>0
    for m,s in [(a,'A'),(b,'B')]:
        xyz=m.nodeCoordinates(np.arange(m.nodeCount)); assert np.allclose(np.einsum('ij,ijk->ik',d['weights'+s],xyz[d['nodes'+s]]),d['points'])
    assert plotMeshArchive(tmp_path/'0',G,quality=True) is not None

def testRefinement():
    base=meshFittedSection(G,.01,.002); refined=refineMesh(base,G,iterations=2); assert refined.metrics['minimumTriangleQuality']>=base.metrics['minimumTriangleQuality']-1e-12
    assert len(refined.metrics['refinementHistory'])==2
    options=dict(zRange=(0,.001),xyBounds=(.024,-.002,.028,.002),refinementIterations=2)
    a=meshCutVolume(G,.00025,.0005,**options); b=meshCutVolume(G,.00025,.0005,geometryRefinementIterations=2,wallSpacing=.0001,wallBand=.8,**options)
    assert b.metrics['faceConnectedComponents']==1 and len(b.metrics['backgroundRefinementHistory'])==2
    assert np.all(qualityDiagnostics(b)['measure']>0)
    assert sum(len(b.surface(n).facets) for n in b.surfaceNames)==len(b.boundaryFaces)

def testPeriodic():
    # Small single-pin geometry: verify full-domain topology and periodic seam joins.
    g=HelicalBundle(.004,.006,0,.04,.005,wireDiameter=.0003,wireOverlap=.00005,wrapPitch=.02,junctionFill=.5)
    m=meshPeriodicVolume(g,.02,.001,.002,maxElements=100000)
    assert m.metrics['periods']==2 and m.metrics['maximumSeamMismatch']<1e-10
    assert np.isclose(m.points[:,2].max(),g.length)
    assert len(m.surface('inlet').facets)>0 and len(m.surface('outlet').facets)>0
