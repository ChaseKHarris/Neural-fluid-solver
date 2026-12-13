import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.inflation import InflationZone,meshInflatedSection,meshInflatedVolume
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.refinement import refineMesh
G=HelicalBundle(.00762,.010944,1,.1016,.0185,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)
Z=InflationZone(G.pinAt(1,1).wire.name,1e-5,3,1.2,.00015)
S=BundleSeeds(96,48,2,6,10,5)

def testSeededSection():
    m=meshInflatedSection(G,0,.00065,[Z],seeds=S,coreRefinementIterations=1)
    assert m.metrics['acceptedGapSeeds']>0 and len(m.metrics['coreRefinementHistory'])==1
    assert m.metrics['relativeAreaError']<1e-8
    assert all(d['resolvedIntervals']>0 for d in m.metrics['gapSeeds'])
    assert all(m.metrics['physicalSurfaceNodeCounts'][p.wire.name]>0 for p in G.pins)
    with pytest.raises(ValueError): BundleSeeds(minimumGapCells=10,maximumGapCells=6)

def testSeededSweep(tmp_path):
    m=meshInflatedVolume(G,.00065,.00025,(0,.001),[Z],seeds=S,coreRefinementIterations=1)
    assert np.array_equal(np.unique(m.points[:,2]),np.linspace(0,.001,5))
    assert m.metrics['faceConnectedComponents']==1 and m.metrics['minimumTetQuality']>.05
    checks=m.metrics['gapStationChecks']; assert [d['station'] for d in checks]==[0,2,4]
    assert all(d['probeCount']>0 and 0<=d['targetsMet']<=d['probeCount'] for d in checks)
    r=importMesh(exportMesh(m,G,tmp_path/'v'),G); assert r.metrics['seeds']==m.metrics['seeds'] and np.array_equal(r.points,m.points)
    assert r.metrics['gapStationChecks']==checks
    with pytest.raises(ValueError): refineMesh(r,G)
