from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.geometry.components import Pin, Wire
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.lattice import ringCoordinates, ringPosition
from numericalResearch.meshing.sectionMesh import meshSection

G=HelicalBundle(.0508,.0518,1,2.,.0782,wireDiameter=.001,wireOverlap=.0001,wrapPitch=.2)

def testWireTangency():
    p=G.pinAt(1,1)
    assert p.wire.bridge(p,0) is None
    for f in (.001,.05,.25,.4,.5,.75,.99,1.):
        w=replace(p.wire,junctionFill=f)
        for z in (0,.037,.05,.11,.2):
            b=w.bridge(p,z); c=w.center(p,z)
            for P,W in ((b[0],b[1]),(b[3],b[2])):
                v=(P-W)/np.linalg.norm(P-W)
                assert np.isclose(np.linalg.norm(W-c),w.diameter/2,atol=1e-12,rtol=0)
                assert np.isclose(np.linalg.norm(P-p.center),p.radius,atol=1e-12,rtol=0)
                assert abs(np.dot(v,W-c))<1e-12
                assert np.dot(v,P-p.center)<=1e-10  # first hit, not far intersection
                if f==1: assert abs(np.dot(v,P-p.center))<1e-10
                else: assert np.dot(v,P-p.center)<0
    a=[replace(G,junctionFill=f).section(0,1e-8).area for f in np.linspace(0,1,11)]
    assert np.all(np.diff(a)<0)


def testRingAddresses():
    for ring in range(1,6):
        addresses=ringCoordinates(ring)
        assert len(set(addresses))==(1 if ring==1 else 6*(ring-1))
        for i,index in enumerate(addresses,1): assert ringPosition(index)==(ring,i)
    assert G.pinAt(1,1).center==(0.,0.)
    for p,angle in zip(G.pinsInRing(2),np.deg2rad([60,120,180,240,300,360])):
        assert np.allclose(p.center,G.pinPitch*np.array([np.cos(angle),np.sin(angle)]))
    for pitch in (.052,.06):
        for rotation in (0,17,90):
            g=replace(G,rings=3,pinPitch=pitch,outerSize=.23,latticeClockingDeg=rotation)
            for ring in (2,3,4):
                ps=g.pinsInRing(ring); c=np.array([p.center for p in ps]); d=np.linalg.norm(np.roll(c,-1,axis=0)-c,axis=1)
                assert np.allclose(d,pitch)
                assert np.allclose(c[0],(ring-1)*pitch*np.array([np.cos(np.deg2rad(60+rotation)),np.sin(np.deg2rad(60+rotation))]))
                assert all(g.pinAt(ring,i) is p for i,p in enumerate(ps,1))
    assert G.pinAt(2,1).name=='pin-004'  # preserve original physical name mapping
    assert G.withPinWire(0,None).pinAt(1,1).wire is None
    assert Pin('free',(0,0),.01).ring is None
    with pytest.raises(KeyError): G.pinAt(2,7)


def testPartialBridgeSurfaceTags():
    g=replace(G,junctionFill=.4); m=meshSection(g,.05,.002)
    p=g.pinAt(2,1)
    assert len(p.surface(m).nodeIds)>0 and len(p.wire.surface(m).nodeIds)>0
    assert sum(len(m.surface(n).facets) for n in m.surfaceNames)==len(m.boundaryEdges)
