from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.sectionMesh import meshSection,meshVolume
from numericalResearch.meshing.plotting import plotSurface,plotSurfaceHistory

G=HelicalBundle(.0508,.0518,1,2.,.0782,wireDiameter=.001,wireOverlap=.0001,wrapPitch=.2)

def testComponentsAndFill():
    a=[replace(G,junctionFill=f).section(0,1e-7).area for f in (0,.25,.5,1)]
    assert all(x>y for x,y in zip(a,a[1:]))
    assert len(G.components)==15
    mixed=G.withPinWire(0,None); assert mixed.pins[0].wire is None and len(mixed.components)==14
    assert mixed.section(0).area>G.section(0).area
    p=G.pins[0]; w=p.wire
    assert np.allclose(w.center(p,.05)-p.center,[0,.0258])
    with pytest.raises(ValueError): G.withPinWire(0,replace(w,clockingDeg=180))

def testTaggedSections():
    g=replace(G,junctionFill=1)
    m=meshSection(g,.05,.002); p=g.pins[0]; w=p.wire
    pin=p.surface(m); wire=w.surface(m); both=p.surface(m,includeWire=True)
    assert len(pin.nodeIds)>0 and len(wire.nodeIds)>0 and len(g.duct.surface(m).nodeIds)>0
    assert np.array_equal(both.nodeIds,np.union1d(pin.nodeIds,wire.nodeIds))
    assert sum(len(m.surface(n).facets) for n in m.surfaceNames)==len(m.boundaryEdges)
    values=np.arange(m.nodeCount); assert np.array_equal(wire.values(values),wire.nodeIds)
    m2=meshSection(g,0,.003); assert pin.nodeCount==m.nodeCount and m2.nodeCount!=m.nodeCount
    with pytest.raises(ValueError): G.pins[0].surface(m)
    assert plotSurface(m,[p,w],values) is not None
    assert plotSurfaceHistory(m,[p],np.array([0,1]),np.stack([values,values+1]),True) is not None

def testVoxelSurfaces():
    m=meshVolume(G,.001,.01,zRange=(0,.02)); p=G.pins[0]
    assert p.surface(m).approximate and len(p.surface(m).nodeIds)>0 and len(G.duct.surface(m).nodeIds)>0
    assert len(m.surface('inlet').facets)>0 and len(m.surface('outlet').facets)==0 and len(m.surface('crop').facets)>0
    n=0; mask=m.occupied
    for ax in range(3):
        n+=int(np.count_nonzero(np.diff(mask.astype(int),axis=ax)))+int(np.take(mask,0,axis=ax).sum())+int(np.take(mask,-1,axis=ax).sum())
    assert sum(len(m.surface(k).facets) for k in m.surfaceNames)==n
