import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.protectedStripRelaxation import relaxProtectedStrips

def testProtectedAnnulus():
    n=8; theta=np.arange(n)*2*np.pi/n; dirs=np.column_stack((np.cos(theta),np.sin(theta)))
    r=np.array([1.,1.25,1.65]); xy=np.vstack([x*dirs for x in r]);xy[n]*=.92
    z=np.array([0.,.5,1.]);p=np.vstack([np.column_stack((xy+[.02*t,0],np.full(3*n,t))) for t in z]);rings=np.arange(3*n).reshape(3,n)
    tri=[]
    for i,j in zip(rings[:-1],rings[1:]):
        for k in range(n):
            l=(k+1)%n;tri.extend([[i[k],j[k],j[l]],[i[k],j[l],i[l]]])
    tri=np.array(tri);cells=(np.column_stack((tri,tri+3*n))[:,None]+np.arange(2)[None,:,None]*3*n).reshape(-1,6)
    m=CubicSweep(p,cells,0);a=np.broadcast_to(np.eye(3),(len(tri),2,3,3));s=np.ones((len(tri),2,3));movable=np.zeros(3*n,bool);movable[rings[1]]=True
    result=relaxProtectedStrips(m,a,s,movable,threshold=.6,rings=(rings,),normalFraction=.35,heightBounds=(.65,1.5),scaledFloor=.25,scaledTarget=.4,maxIterations=80,axialSmoothness=.025,ringSmoothness=.015)
    assert result.report['accepted'] and result.report['failuresAfter']<=result.report['failuresBefore']
    assert result.report['minimumAfter']>result.report['minimumBefore']
    assert result.report['minScaledJacobian']>=.25
    lo,hi=result.report['wallDistanceRatio'];assert lo>=.65 and hi<=1.5
    np.testing.assert_array_equal(result.mapping.cells,cells)
    np.testing.assert_array_equal(result.mapping.points.reshape(3,3*n,3)[:,~movable],p.reshape(3,3*n,3)[:,~movable])
    assert result.report['volumeRelativeError']<1e-11
    assert result.mapping.determinantBounds()['uncertifiedCells']==0
