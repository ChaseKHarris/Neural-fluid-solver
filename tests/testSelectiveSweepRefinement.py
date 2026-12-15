import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.selectiveSweepRefinement import refineSweep


def example():
    z=np.array([0.,1.,2.]);xy=np.array([[-2.,0.],[2.,0.],[0.,1.],[0.,-1.]])
    p=np.vstack([np.column_stack((xy+[.05*t**3,0],np.full(4,t))) for t in z])
    tri=np.array([[0,1,2],[1,0,3]])
    c=(np.column_stack((tri,tri+4))[:,None]+np.arange(2)[None,:,None]*4).reshape(-1,6)
    return CubicSweep(p,c),np.broadcast_to(np.eye(3),(2,2,3,3)),np.ones((2,2,3))


def testRefinementPreservesGeometryAndImprovesMetric():
    m,a,s=example();r=refineSweep(m,a,s,np.ones(2,bool),threshold=.6)
    assert r.report['splitEdges']==1 and r.report['failuresBefore']==4 and r.report['failuresAfter']==0
    assert r.report['minimumAfter']>r.report['minimumBefore']
    np.testing.assert_array_equal(r.parent,[0,0,1,1])
    np.testing.assert_allclose(r.report['volume'],m.determinantBounds()['volume'])
    np.testing.assert_array_equal(r.axes,a[r.parent]);np.testing.assert_array_equal(r.spacing,s[r.parent])
    for k in range(2):
        for t in (0,.13,.8,1):
            p,d=m.evaluate(k,t);q,e=r.mapping.evaluate(k,t)
            np.testing.assert_array_equal(q[:4],p);np.testing.assert_array_equal(e[:4],d)
            np.testing.assert_allclose(q[4],p[:2].mean(axis=0));np.testing.assert_allclose(e[4],d[:2].mean(axis=0))
    # The four original exterior edges are unchanged and all new interior edges conform.
    counts={}
    for tri in r.mapping.tri:
        for u,v in zip(tri,np.roll(tri,-1)):
            key=tuple(sorted((u,v)));counts[key]=counts.get(key,0)+1
    assert {e for e,n in counts.items() if n==1}=={(0,2),(1,2),(0,3),(1,3)}
    assert max(counts.values())==2


def testProtectedCoreAndBudget():
    m,a,s=example()
    for eligible,limit in (([True,False],None),([True,True],0)):
        r=refineSweep(m,a,s,eligible,threshold=.6,maxEdges=limit)
        assert r.report['splitEdges']==0 and r.mapping is m
        np.testing.assert_array_equal(r.eligible,eligible)


def testRejectedWhenAlreadyPasses():
    m,a,s=example();r=refineSweep(m,a,s,np.ones(2,bool),threshold=.08)
    assert r.report['candidateEdges']==0 and r.report['splitEdges']==0
