from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.inflation import InflationZone
from numericalResearch.meshing.seededMesh import meshSeededSection,meshSeededVolume
from numericalResearch.meshing.backgroundRefinement import refineBackground

G=HelicalBundle(.00762,.010944,1,.1016,.0185,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)
S=BundleSeeds(fluidGapDivisor=6,axialPlanes=3)

def testGapSizeAndSeparateBoundarySeeds():
    assert np.isclose(S.fluidSpacing(G),G.minimumGap/6)
    assert np.isclose(BundleSeeds().fluidSpacing(G),G.minimumGap/15)
    with pytest.raises(ValueError): BundleSeeds(fluidGapDivisor=0)
    zone=InflationZone.fromThickness(G.pinAt(1,1).wire.name,36.4e-6,3,1.2,.00015)
    assert np.isclose(zone.distances[-1],36.4e-6)
    a=meshSeededSection(G,0,S,[zone]); b=meshSeededSection(G,0,replace(S,pinCircumferentialPoints=192),[zone])
    assert b.metrics['surfaceSeedCounts'][G.pinAt(2,1).name]>a.metrics['surfaceSeedCounts'][G.pinAt(2,1).name]
    assert a.metrics['transverseSpacing']==S.fluidSpacing(G)


def testRefinementGrowthAndPlaneMesh():
    m=meshSeededSection(G,0,S,coreRefinementIterations=3,coreRefinementOptions=dict(maxSplitFraction=.1,targetQuality=.3))
    assert len(m.metrics['coreRefinementHistory'])>0
    for r in m.metrics['coreRefinementHistory']:
        assert r['maxChildrenPerParent']<=2 and r['elements']==r['parentsBefore']+r['bisectedParents'] and r['growthFactor']<=1.1+1e-12
    p=np.array([[0.,0,0],[1.,0,0],[0,1.,0],[0,0,1.]])
    t=np.array([[0,1,2,3]])
    _,_,_,h=refineBackground(p,t,lambda x:x[:,0]-.2,3,.1,1,10)
    assert len(h)==3 and all(r['growthFactor']<=2 for r in h)
    x=meshSeededSection(G,.004,S,axis='x',sampleSpacing=.0005)
    assert np.all(x.nodeCoordinates(np.arange(x.nodeCount))[:,0]==.004)
    v=meshSeededVolume(G,(0,.0005),S)
    assert np.array_equal(np.unique(v.points[:,2]),np.linspace(0,.0005,3))
