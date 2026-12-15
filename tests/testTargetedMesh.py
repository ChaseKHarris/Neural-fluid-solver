"""Mesh-only regression tests; no flow solver instantiated."""
from dataclasses import replace
import numpy as np
import pytest
from numericalResearch.meshing.targetedSizing import AngularDistribution,GapGrading
from numericalResearch.meshing.metricQuality import metricPrismQuality
from numericalResearch.verification.coolingCase import CoolingCase,meshCandidates


def testMonotoneAngularDensity():
    policy=AngularDistribution()
    a=np.linspace(-np.pi,np.pi,5001)
    b=policy.map(a,0.)
    assert np.all(np.diff(b)>0)
    np.testing.assert_allclose(b[-1]-b[0],2*np.pi)
    assert policy.derivative(np.array([0.]),0.)[0]<policy.derivative(np.array([np.pi]),0.)[0]
    np.testing.assert_allclose(policy.map(a+1.2,1.2)-1.2,b)


def testGapGrading():
    policy=GapGrading(1.35)
    f=policy.fractions(10)
    assert len(f)==11 and np.isclose(f[-1],1.)
    np.testing.assert_allclose(np.diff(f),np.diff(f)[::-1])
    for gap in (.0004,.00508):
        d=policy.distances(np.array(gap),np.array(1e-5),3,10)
        assert np.all(np.diff(d)>0) and np.isclose(d[-1],gap)
        np.testing.assert_allclose(d[1],1e-5)


def testMetricQualityDoesNotConfuseAspectWithDistortion():
    # Equilateral triangle stretched by 100x in one direction.
    p=np.array([[0.,0.,0.],[1.,0.,0.],[.5,np.sqrt(3)/2,0.],[0.,0.,1.],[1.,0.,1.],[.5,np.sqrt(3)/2,1.]])
    p[:,0]*=100
    q=metricPrismQuality(p,np.arange(6).reshape(1,6),np.eye(3)[None],np.array([[100.,1.,1.]]))
    assert q["quality"][0]<.1 and q["metricQuality"][0]>.999
    assert q["minimumDeterminant"][0]>0
    # The physical distortion is unchanged by the target metric.
    assert q["scaledJacobian"][0]>.999


@pytest.mark.parametrize("addresses",[((1,1),),((1,1),(2,1),(2,2))])
def testTargetedGeometry(addresses):
    case=CoolingCase(addresses);geometry,*_=case.geometry()
    settings=meshCandidates(case)[0][1]
    mesh=settings.generate(geometry)
    assert mesh.metrics["targetedMesh"]
    assert mesh.metrics["minimumJacobian"]>0
    assert mesh.faceTopology().componentCount==1
    assert np.isclose(mesh.points[:,2].max(),case.length)
    assert len(mesh.metrics["ringDesign"])==len(addresses)
    assert all(p["normalBlend"]>0 for p in mesh.metrics["ringDesign"])
    assert all(len(mesh.surface(p.name).facets)>0 for p in (*case.geometry()[1],*case.geometry()[2]))
    assert np.all(mesh.targetQualityValues["minimumDeterminant"]>0)
    print("TARGETED_GEOMETRY_TEST",len(addresses),mesh.cellCount,mesh.metrics["qualityTargetMet"],flush=True)


def testSweptMetricBasis():
    from numericalResearch.meshing.metricQuality import sweptMetricBasis
    normal=np.array([[1.,0.],[0.,1.]])
    sweep=np.array([[.6,.4],[-.3,.5]])
    axes,nscale,zscale=sweptMetricBasis(normal,sweep)
    np.testing.assert_allclose(np.einsum("nji,njk->nik",axes,axes),np.broadcast_to(np.eye(3),axes.shape),atol=1e-14)
    np.testing.assert_allclose(np.linalg.det(axes),1.)
    np.testing.assert_allclose(axes[:,2,0],-np.sum(normal*sweep,axis=1)/nscale)
    np.testing.assert_allclose(axes[:,:,2],np.column_stack((sweep,np.ones(2)))/zscale[:,None])


def testHalfCellStaggerEquilateral():
    from numericalResearch.meshing.triangleAngles import triangleAngles
    from numericalResearch.meshing.quality import elementQuality
    h=np.sqrt(3)/2
    aligned=np.array([[0.,0.],[1.,0.],[0.,h]])
    staggered=np.array([[0.,0.],[1.,0.],[.5,h]])
    np.testing.assert_allclose(triangleAngles(staggered),60.,atol=1e-12)
    assert elementQuality(staggered,np.array([[0,1,2]]))["quality"][0]>.999
    assert triangleAngles(aligned).min()<45.

def testStaggerPreservesOffsetContours():
    from numericalResearch.geometry.domainProfiles import bundleProfile
    from numericalResearch.meshing.targetedRing import TargetedRing
    from numericalResearch.meshing.radialPrisms import _radialProfile
    from numericalResearch.meshing.targetedSweep import TargetedSweepMesher
    case=CoolingCase(((1,1),));g=bundleProfile(case.geometry()[0]);pin=g.pins[0]
    settings=meshCandidates(case)[0][1]
    a=TargetedRing(pin,_radialProfile(pin,0.,settings.chordTolerance),g.duct.size,128,6,
        TargetedSweepMesher(settings)._zones(pin),settings.angular,settings.grading,settings.chordTolerance,
        rigid=True,stagger=0.,inflationStagger=0.)
    b=replace(a,stagger=.5,inflationStagger=.5)
    np.testing.assert_allclose(a.angles[0],b.angles[0])
    np.testing.assert_allclose(a.angles[-1],b.angles[-1])
    np.testing.assert_allclose(b.angles[1]-a.angles[1],np.pi/128)
    np.testing.assert_allclose(a.coords([0.])[:,0],b.coords([0.])[:,0])
    np.testing.assert_allclose(a.coords([0.])[:,-1],b.coords([0.])[:,-1])


def testStaggeredReferenceOrientation():
    from numericalResearch.meshing.metricQuality import metricPrismQuality
    # Same physical triangle, two cyclic orderings: mean ratio must be
    # invariant, sampled scaled Jacobian depends on reference orientation.
    p=np.array([[0.,0.,0.],[1.,0.,0.],[.5,.01,0.],[0.,0.,1.],[1.,0.,1.],[.5,.01,1.]])
    axes=np.eye(3)[None];size=np.array([[1.,.01/(np.sqrt(3)/2),1.]])
    q=metricPrismQuality(p,np.array([[0,1,2,3,4,5]]),axes,size)
    r=metricPrismQuality(p,np.array([[2,0,1,5,3,4]]),axes,size)
    np.testing.assert_allclose(q["metricQuality"],r["metricQuality"])
    np.testing.assert_allclose(q["quality"],r["quality"])
    assert q["scaledJacobian"][0]>.99
    assert r["scaledJacobian"][0]<.1


def testTransitionOptimizerKeepsInflationAndCoreFixed():
    from numericalResearch.meshing.ringTransition import RingTransition
    from numericalResearch.meshing.quality import elementQuality
    N=32
    angles=np.arange(N)*2*np.pi/N
    rings=[]
    for j,r in enumerate((1.,1.04,1.08,1.45,1.8)):
        a=angles+(j%2)*np.pi/N
        if j==3:a=a+.10*np.sin(3*a)
        rings.append(r*np.column_stack((np.cos(a),np.sin(a))))
    rows=np.asarray(rings)[None]
    tri=[]
    for j in range(4):
        a=np.arange(j*N,(j+1)*N);b=a+N;aa=np.roll(a,-1);bb=np.roll(b,-1)
        if j%2:tri.extend((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))))
        else:tri.extend((np.column_stack((a,b,aa)),np.column_stack((b,bb,aa))))
    tri=np.vstack(tri)
    policy=RingTransition(iterations=24)
    result=policy.improve(rows,tri,2,np.array([0.,.5,0.,.5,0.]),np.array([0.,.5,1.]))
    np.testing.assert_array_equal(result[:,:3],rows[:,:3])
    np.testing.assert_array_equal(result[:,-1],rows[:,-1])
    before=elementQuality(rows.reshape(-1,2),tri)["quality"][4*N:]
    after=elementQuality(result.reshape(-1,2),tri)["quality"][4*N:]
    assert after.min()>before.min()
    assert np.all(after>0)
    batched=policy.improve(np.repeat(rows,2,axis=0),tri,2,np.array([0.,.5,0.,.5,0.]),np.array([0.,.5,1.]))
    np.testing.assert_allclose(batched[0],result[0])


def testPhaseStripSupportsUnequalCountsAndFullSweep():
    from numericalResearch.meshing.phaseStrip import PhaseStripTopology
    a=np.arange(24)*2*np.pi/24;b=np.arange(18)*2*np.pi/18
    phi=np.linspace(0,np.pi,21)
    inner=np.stack([np.column_stack((np.cos(a+.06*np.sin(p-a)),np.sin(a+.06*np.sin(p-a)))) for p in phi])
    outer=np.repeat((1.4*np.column_stack((np.cos(b),np.sin(b))))[None],len(phi),axis=0)
    policy=PhaseStripTopology()
    tri=policy.strip(inner,outer)
    assert tri.shape==(42,3)
    q,area=policy.quality(np.concatenate((inner,outer),axis=1)[:,tri])
    assert np.all(area>0) and q.min()>.1
    edges,counts=np.unique(np.sort(np.concatenate((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1),axis=0,return_counts=True)
    assert counts.max()==2 and np.count_nonzero(counts==1)==42


def testPhaseStripRejectsInteriorAxialInversion():
    from numericalResearch.meshing.phaseStrip import PhaseStripTopology
    # Positive endpoint triangles, but an interior inversion due to a
    # 180 degree relative sweep of the two planar basis directions.
    p=np.array([[[[0.,0.],[1.,0.],[0.,1.]]],
                [[[0.,0.],[-2.,0.],[0.,-.5]]]])
    q,a=PhaseStripTopology.quality(p)
    assert a[0]<0


def testArcMapUnwrappedPhaseAndExactCircle():
    from numericalResearch.meshing.phaseStrip import ContourArcMap
    a=np.linspace(0.,2*np.pi,513);r=np.ones_like(a)
    arc=ContourArcMap.fromPolar(a,r)
    u=np.linspace(-4*np.pi,4*np.pi,257)
    np.testing.assert_allclose(arc.angle(u),u,atol=1e-12)
    r=1+.2*np.cos(a);arc=ContourArcMap.fromPolar(a,r)
    assert np.all(np.diff(arc.angle(u))>0)
    np.testing.assert_allclose(arc.angle(u+2*np.pi),arc.angle(u)+2*np.pi,atol=1e-12)
