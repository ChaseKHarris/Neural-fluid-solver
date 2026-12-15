import numpy as np
from numericalResearch.meshing.sweptHex import hexShape,sweptHexQuality,CORNERS
from numericalResearch.meshing.hybridSweep import QuadRecombination,sweepCells
from numericalResearch.verification.hybridAssembly import benchmarkAssembly

def testHexPartitionAndPatch():
    n,g=hexShape(.23,.43,.81)
    np.testing.assert_allclose(n.sum(),1.)
    np.testing.assert_allclose(g.sum(axis=0),0.,atol=1e-14)
    np.testing.assert_allclose(n@CORNERS,[.23,.43,.81])
    np.testing.assert_allclose(CORNERS.T@g,np.eye(3),atol=1e-14)
    q=sweptHexQuality(CORNERS,np.arange(8).reshape(1,8))
    for key in ("minimumDeterminant","measure","quality","scaledJacobian"):np.testing.assert_allclose(q[key],1.)
    twisted=CORNERS.copy();twisted[4:,:2]=1-twisted[4:,:2]
    assert sweptHexQuality(twisted,np.arange(8).reshape(1,8))["minimumDeterminant"][0]<=0

def testConformingRingAndAssembly():
    # Two concentric squares, four quads = eight source triangles.
    outer=np.array([[-2.,-2.],[2.,-2.],[2.,2.],[-2.,2.]])
    inner=outer*.5
    xy=np.vstack((inner,outer));p=np.vstack((np.column_stack((xy,np.zeros(8))),np.column_stack((xy,np.ones(8)))))
    a=np.arange(4);b=a+4;aa=np.roll(a,-1);bb=np.roll(b,-1)
    tri=np.vstack((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))))
    cells=sweepCells(tri,8,1)
    m=QuadRecombination().generate(p,cells,(np.arange(8).reshape(2,4),),np.broadcast_to(np.eye(3),(8,3,3)),np.ones((8,3)))
    assert len(m.hexes)==4 and len(m.wedges)==0
    assert m.report["reduction"]==.5
    result=benchmarkAssembly(cells,m,repeats=2)
    np.testing.assert_allclose(result["prism"]["linearDiffusionEnergy"],result["hybrid"]["linearDiffusionEnergy"])


def testQuadraticFaceLinearPrecision():
    from numericalResearch.meshing.curvedWall import quad8Shape
    p=np.array([[-1.,-1.],[1.,-1.],[1.,1.],[-1.,1.],[0.,-1.],[1.,0.],[0.,1.],[-1.,0.]])
    for i,(r,s) in enumerate(p):
        np.testing.assert_allclose(quad8Shape(r,s),np.eye(8)[i])
    q=quad8Shape(.31,-.43)
    np.testing.assert_allclose(q.sum(),1.)
    np.testing.assert_allclose(q@p,[.31,-.43])
