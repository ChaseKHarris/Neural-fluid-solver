import numpy as np
from numericalResearch.meshing.curvedVolume import wedgeGeometryRule
from numericalResearch.meshing.structuredSweep import StructuredSweep
from numericalResearch.meshing.sweptHex import sweptHexQuality
from numericalResearch.meshing.hybridSweep import sweepCells

def testWedgeCorrectionDerivativesAndTrace():
    r,s,t=.23,.31,.43
    n,d,b,db=wedgeGeometryRule(r,s,t)
    np.testing.assert_allclose(n.sum(),1.)
    np.testing.assert_allclose(d.sum(axis=0),0.,atol=1e-14)
    for k in range(3):
        a=np.array([r,s,t]);a[k]+=1e-6
        c=np.array([r,s,t]);c[k]-=1e-6
        np.testing.assert_allclose((wedgeGeometryRule(*a)[2]-wedgeGeometryRule(*c)[2])/2e-6,db[:,k],atol=1e-9)
    # Edge-midpoint correction has unit weight on its own edge.
    for i,x in enumerate(((.5,0,0),(.5,.5,0),(0,.5,0),(.5,0,1),(.5,.5,1),(0,.5,1),(0,0,.5),(1,0,.5),(0,1,.5))):
        np.testing.assert_allclose(wedgeGeometryRule(*x)[2],np.eye(9)[i])

def testDirectQuadStrip():
    a=np.arange(24)*2*np.pi/24
    p=np.stack((np.cos(a),np.sin(a)),axis=-1)[None]
    inner=np.repeat(p,2,axis=0);outer=1.4*inner
    q=StructuredSweep.directStrip(inner,outer)
    xy=np.concatenate((inner,outer),axis=1)
    xyz=np.concatenate((xy,np.broadcast_to(np.arange(2)[:,None,None],(2,48,1))),axis=2).reshape(-1,3)
    assert sweptHexQuality(xyz,sweepCells(q,48,1))["minimumDeterminant"].min()>0
    assert StructuredSweep.resample(inner,18).shape==(2,18,2)


def testCoarseningUsesCommonAddresses():
    a=np.arange(48)*2*np.pi/48
    p=np.stack((np.cos(a),np.sin(a)),axis=-1)
    row=np.stack((p,p+np.array([.1,0.])))
    ids=StructuredSweep.selectAddresses(row,32)
    assert len(ids)==32 and np.all(np.diff(ids)>0)
    np.testing.assert_allclose(row[1,ids]-row[0,ids],np.broadcast_to([.1,0.],(32,2)))
