import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.frozenMetricRelaxation import relaxSweep

def testRelaxationPreservesBoundaryAndVolume():
    xy=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.],[.05,.5]])
    z=np.array([0.,.5,1.]);p=np.vstack([np.column_stack((xy+[.05*t,0],np.full(5,t))) for t in z])
    tri=np.array([[0,1,4],[1,2,4],[2,3,4],[3,0,4]])
    c=(np.column_stack((tri,tri+5))[:,None]+np.arange(2)[None,:,None]*5).reshape(-1,6)
    m=CubicSweep(p,c,0);a=np.broadcast_to(np.eye(3),(4,2,3,3));s=np.ones((4,2,3))
    r=relaxSweep(m,a,s,np.ones(5,bool),threshold=.6)
    assert r.report['accepted'] and r.report['failuresBefore']==2 and r.report['failuresAfter']==0
    assert r.report['minimumAfter']>.6
    np.testing.assert_array_equal(r.mapping.points.reshape(3,5,3)[:,:4],p.reshape(3,5,3)[:,:4])
    np.testing.assert_array_equal(r.mapping.cells,m.cells)
    assert r.report['volumeRelativeError']<1e-12
    assert r.mapping.determinantBounds()['uncertifiedCells']==0
    fixed=relaxSweep(m,a,s,np.zeros(5,bool),threshold=.6)
    assert fixed.mapping is m and not fixed.report['accepted']
