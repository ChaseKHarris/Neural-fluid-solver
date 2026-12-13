from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry import HelicalBundle
from numericalResearch.meshing import (RadialPrismMesher, BundleSeeds, RefinementSettings, PeriodicPair, InflationZone, exportMesh, importMesh, prismLayerQuality)
from numericalResearch.meshing.triangleOptimization import improveTriangleEdges
from numericalResearch.meshing.quality import elementQuality


def testEdgeFlip():
    p=np.array([[0.,0.],[2.,0.],[2.,1.],[0.,.2]])
    e=np.array([[0,1,2],[0,2,3]])
    out,n=improveTriangleEdges(p,e,targetQuality=1.)
    assert n==1 and elementQuality(p,out)['quality'].min()>elementQuality(p,e)['quality'].min()
    assert np.isclose(elementQuality(p,out)['measure'].sum(),elementQuality(p,e)['measure'].sum())
    same,n=improveTriangleEdges(p,e,protected=np.array([True,False])); assert n==0 and np.array_equal(same,e)


def testRadialRepeat(tmp_path):
    g=HelicalBundle(.00762,.010944,0,.2032,.008,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)
    strategy=RadialPrismMesher(BundleSeeds(32,8,1,3,5,9,3),refinement=RefinementSettings(iterations=0),angularPoints=32,radialCells=2)
    m=strategy.volume(g,period=.1016,gapCheckStations=0); assert m.metrics['periodRepeats']==2
    assert len(np.unique(m.points[:,2]))==17 and m.metrics['minimumJacobian']>0
    assert m.faceTopology().componentCount==1 and PeriodicPair.fromMesh(m,'inlet','outlet',(0,0,g.length)).maximumMismatch==0
    d=prismLayerQuality(m); assert len(d['triangles'])==m.cellCount//16 and np.all(d['prismIds']>=0)
    r=importMesh(exportMesh(m,g,tmp_path/'mesh'),g); assert np.array_equal(r.cells,m.cells) and np.array_equal(r.points,m.points)
    with pytest.raises(ValueError): strategy.volume(g,period=.05)
