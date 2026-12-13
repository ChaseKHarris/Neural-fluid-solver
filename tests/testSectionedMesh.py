from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.sectionMesh import meshSection,meshVolume

G=HelicalBundle(.0508,.0518,1,2.,.0782,wireDiameter=.001,wireOverlap=.0001,wrapPitch=.2)

def testGeometry():
    assert len(G.pinCenters)==7 and np.isclose(G.minimumGap,.0001)
    d=G.wireCenters(.05)-G.pinCenters
    assert np.allclose(d[:,0],0) and np.allclose(d[:,1],.0258)
    assert np.allclose(G.wireCenters(.2),G.wireCenters(0))
    for shape in ('circle','triangle','hexagon'):
        g=replace(G,outerShape=shape)
        p=g.section(.05)
        assert p.is_valid and len(p.interiors)==7 and not g.contains(g.pinCenters,.05).any()
    with pytest.raises(ValueError): replace(G,wireOverlap=0)

def testSectionMesh():
    for shape in ('circle','triangle','hexagon'):
        g=replace(G,outerShape=shape)
        m=meshSection(g,.05,.002)
        assert m.metrics['relativeAreaError']<1e-7 and m.metrics['relativePerimeterError']<1e-7
        assert m.metrics['connectedComponents']==1 and m.metrics['minimumTriangleArea']>0

def testVolumeMesh():
    m=meshVolume(G,.001,.01,zRange=(0,.02))
    assert m.metrics['activeHexes']==m.occupied.sum()
    assert m.layerHexes(0).shape==(int(m.occupied[0].sum()),8)
    assert m.layerHexes(1).max()<len(m.x)*len(m.y)*len(m.z)
    with pytest.raises(MemoryError): meshVolume(G,.00001,.00001,maxGridCells=100)
