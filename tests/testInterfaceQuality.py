import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.cutVolume import meshCutVolume
from numericalResearch.meshing.refinement import elementQuality
from numericalResearch.meshing.interfaceQuality import snapInterface
from numericalResearch.meshing.meshIO import exportMesh,importMesh

G=HelicalBundle(.00762,.010944,1,.1016,.0185,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)

def testSnapPreservesBackgroundStar():
    p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    t=np.array([[0,1,2,3]]); f=np.array([.01,-1.,1.,1.])
    q,v,stats=snapInterface(p,t,f,(-1.,-1.,-1.,2.,2.,2.),.2,.3)
    assert stats['snappedNodes']==1 and v[0]==0
    assert elementQuality(q,t)['measure'][0]>=.3*elementQuality(p,t)['measure'][0]
    q,v,stats=snapInterface(p,t,f,(0.,0.,0.,1.,1.,1.),.2,.3)
    assert stats['snappedNodes']==0 and np.array_equal(q,p)

def testOptimizedCutMesh(tmp_path):
    opts=dict(zRange=(0,.004)); base=meshCutVolume(G,.001,.001,**opts)
    m=meshCutVolume(G,.001,.001,**opts,cutMethod='pulling',snapFraction=.2,outerPadding=.5,geometryRefinementIterations=2,wallSpacing=.0004,wallBand=.7,minQuality=.05,requireConnected=True)
    assert m.metrics['minimumTetQuality']>.1 and m.metrics['qualityP01']>.2
    assert m.metrics['minimumTetQuality']>10*base.metrics['minimumTetQuality']
    assert m.metrics['wallCentroidResidualRMS']<base.metrics['wallCentroidResidualRMS']
    assert m.metrics['snappedNodes']>0
    assert all(p.wire.surface(m).nodeIds.size>0 for p in G.pins)
    assert sum(len(m.surface(n).facets) for n in m.surfaceNames)==len(m.boundaryFaces)
    r=importMesh(exportMesh(m,G,tmp_path/'optimized'),G)
    assert np.array_equal(m.points,r.points) and np.array_equal(m.tetrahedra,r.tetrahedra)
