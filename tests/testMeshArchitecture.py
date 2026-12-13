import numpy as np
import pytest
from numericalResearch.geometry.components import BundleGeometry, Pin, Duct, Wire
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.geometry.fields import clearance
from numericalResearch.meshing.mesh import SectionMesh
from numericalResearch.meshing.mesh import PrismMesh
from numericalResearch.meshing.topology import CellTopology
from numericalResearch.meshing.identity import MeshField
from numericalResearch.meshing.periodic import PeriodicPair


def testAtomicGeometry():
    g=BundleGeometry((Pin('pin',(0.,0.),.004),),Duct(.005),.01)
    pts=np.array([[.003,0,0],[0,0,.005],[.006,0,.01]])
    v,tag=g.clearance(pts); assert list(v>0)==[True,False,False]
    assert np.array_equal(g.clearance(pts)[0],clearance(g,pts)[0])
    h=HelicalBundle(.004,.006,0,.01,.005,wireDiameter=.0003,wireOverlap=.00005,wrapPitch=.01,junctionFill=.5)
    xy=np.random.default_rng(2).uniform(-.005,.005,(1000,2)); xyz=np.column_stack((xy,np.full(len(xy),.003)))
    assert np.array_equal(h.clearance(xyz)[0]>0,h.contains(xy,.003))


def testFaceTopologyAndFields():
    p=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.]])
    e=np.array([[0,1,2],[0,2,3]]); t=CellTopology.fromCells(e,'triangle',4)
    assert len(t.boundaryIds)==4 and len(t.internalIds)==1 and t.componentCount==1
    i=t.internalIds[0]; assert {t.owner[i],t.neighbor[i]}=={0,1}
    assert t.cellFaces.shape==(2,3) and np.count_nonzero(t.cellFaces==i)==2
    m=SectionMesh(0.,p,e,t.keys[t.boundaryIds],{}); m.bindSurfaces((),{'wall':t.keys[t.boundaryIds]})
    assert m.cellCount==2 and np.array_equal(m.surfaceFaceIds('wall'),t.boundaryIds)
    field=MeshField.fromMesh(m,np.arange(12).reshape(3,4)); assert field.onSurface(m,'wall').shape==(3,4)
    assert np.allclose(m.cellCenters(),[[2/3,1/3,0],[1/3,2/3,0]])
    shifted=SectionMesh(1.,p,e,t.keys[t.boundaryIds],{}); shifted.bindSurfaces((),{'wall':t.keys[t.boundaryIds]})
    with pytest.raises(ValueError): field.onSurface(shifted,'wall')
    with pytest.raises(ValueError): CellTopology.fromCells(np.array([[0,0,1]]),'triangle',4)


def testPeriodicWedgeFaces():
    p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[1.,0.,1.],[0.,1.,1.]])
    e=np.arange(6)[None,:]; t=CellTopology.fromCells(e,'prism',6)
    m=PrismMesh(p,e,t.faces,{}); m.bindSurfaces((),{'inlet':np.array([[0,1,2,2]]),'outlet':np.array([[3,4,5,5]])})
    pair=PeriodicPair.fromMesh(m,'inlet','outlet',(0,0,1)); assert np.array_equal(pair.targetNodes,[3,4,5]) and pair.maximumMismatch==0
    assert np.array_equal(pair.targetFaces,[0]); assert len(t.boundaryIds)==5
    with pytest.raises(ValueError): PeriodicPair.fromMesh(m,'inlet','outlet',(0,0,2))



def testIndependentConstructionAndStrategy():
    from dataclasses import replace
    from numericalResearch.geometry.planes import AxisPlane
    from numericalResearch.meshing.settings import SeededMesher,RefinementSettings
    from numericalResearch.meshing.seeds import BundleSeeds
    plane=AxisPlane('x',.25)
    m=SectionMesh.fromArrays([[0,0],[1,0],[0,1]],[[0,1,2]],plane)
    assert m.cellCount==1 and np.all(m.nodeCoordinates(np.arange(m.nodeCount))[:,0]==.25)
    with pytest.raises(ValueError): SectionMesh.fromArrays([[0,0],[1,0],[0,1]],[[0,2,1]])
    g=BundleGeometry((Pin('pin',(0.,0.),.004),),Duct(.005),.01)
    modified=g.withPin(replace(g.component('pin'),diameter=.0038)); assert g.pins[0].diameter==.004 and modified.pins[0].diameter==.0038
    strategy=SeededMesher(BundleSeeds(fluidGapDivisor=3,axialPlanes=3),refinement=RefinementSettings(iterations=0))
    a=strategy.section(g); b=strategy.section(modified)
    assert a.geometryFingerprint!=b.geometryFingerprint and a.cellCount>0 and b.cellCount>0
