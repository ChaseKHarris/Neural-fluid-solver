import numpy as np
from numericalResearch.verification.coolingCase import CoolingCase,meshCandidates,gapMeshCandidates
from numericalResearch.verification.coolingStudy import chooseMesh,qualifies
from numericalResearch.diagnostics.cooling import compareCooling

def testTriangularAddresses():
    case=CoolingCase(((1,1),(2,1),(2,2)))
    geometry,pins,wires,desc=case.geometry()
    c=np.asarray([p["center"] for p in desc])
    np.testing.assert_allclose(c.mean(axis=0),0.,atol=1e-15)
    np.testing.assert_allclose([np.linalg.norm(c[i]-c[j]) for i,j in ((0,1),(0,2),(1,2))],case.pinPitch)
    assert np.isclose(geometry.length,case.pitch/2)
    assert len(meshCandidates(case))==4

def testSelectionRequiresTwoSuccessiveRefinements():
    def row(i):
        return dict(level=f"L{i}",accepted=True,mesh=dict(cells=(i+1)*100),
            pressureDropPa=1.,massFlowKgS=1.,bulkRiseK=1.,peakWallRiseK=1.,
            crossflowRMS=1.,axialVorticityRMS=1.,
            wallMaps={"pin":dict(area=[[1.]],wallRise=[[1.]],wallToBulk=[[1.]])},
            nearWire={"pin":dict(crossflowRMS=1.,axialVorticityRMS=1.,vorticityRMS=1.)})
    rows=[row(i) for i in range(3)]
    assert qualifies(compareCooling(rows[0],rows[1]))
    assert chooseMesh(rows[:2]) is None
    assert chooseMesh(rows)=="L2"
    rows[1]["accepted"]=False
    assert chooseMesh(rows) is None

def testWireRelativeAzimuthAndSheddingTime():
    from numericalResearch.diagnostics.cooling import wireRelativeAngle
    from numericalResearch.verification.coolingStudy import ReferenceSettings,sheddingEstimate
    case=CoolingCase(((1,1),))
    assert case.heatFlux==250_000.
    xyz=np.array([[1.,0.,0.],[0.,1.,case.pitch/4],[-1.,0.,case.pitch/2],
                  [0.,1.,0.]])
    angles=np.rad2deg(wireRelativeAngle(xyz,(0.,0.),0.,case.pitch))
    np.testing.assert_allclose(angles,[0.,0.,0.,90.],atol=1e-10)
    settings=ReferenceSettings()
    result=sheddingEstimate(case,settings)
    assert np.isclose(result["nominalFrequencyHz"],106.66666666666667)
    assert np.isclose(result["maximumDt"],.0015/(.2*.88*50))
    assert result["dt"]<=result["maximumDt"]
    assert result["samplesPerCycle"]>=50-1e-10
    assert np.isclose(result["steps"]*result["dt"],result["durationSeconds"])
    faster=sheddingEstimate(case,settings,{"nearWire":{"pin":{"maxWireNormalSpeed":1.6}}})
    assert faster["dt"]<result["dt"]
    assert sheddingEstimate(case,ReferenceSettings(dt=1e-5))["dt"]<=1e-5


def testVortexProfilesAndSurfacePlot(tmp_path):
    from types import SimpleNamespace
    from numericalResearch.diagnostics.coolingPlots import sectionProfiles,plotVelocityProfiles,plotWallMaps
    p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[1.,0.,1.],[0.,1.,1.]])
    mesh=SimpleNamespace(points=p,cells=np.array([[0,1,2,3,4,5]]),
        metrics=dict(axialPlaneCoordinates=[0.,1.],sectionNodeCount=3))
    u=np.column_stack((-p[:,1],p[:,0],np.ones(len(p))))
    state=SimpleNamespace(velocity=u,temperature=np.full(len(p),300.),time=0.)
    profiles=sectionProfiles(mesh,state)
    for profile in profiles:
        np.testing.assert_allclose(profile["axialVorticity"],2.)
    plotVelocityProfiles(mesh,state,tmp_path/"velocity.png")
    row={"wallMaps":{"pin":{"azimuthEdgesDeg":[0.,180.,360.],"axialEdgesM":[0.,1.],
        "wallRise":[[1.,2.]],"wallToBulk":[[.5,1.]],"heatTransferCoefficient":[[2.,None]]}}}
    plotWallMaps(row,tmp_path/"wall.png")
    assert (tmp_path/"velocity.png").stat().st_size>1000
    assert (tmp_path/"wall.png").stat().st_size>1000


def testNestedSinglePinMeshQuality():
    from numericalResearch.meshing import qualityDiagnostics
    case=CoolingCase(((1,1),))
    geometry,*_=case.geometry()
    from numericalResearch.meshing.refinedHelix import RefinedSingleHelixSettings
    from numericalResearch.meshing import SingleHelixMeshSettings
    base=SingleHelixMeshSettings(sizeCandidates=(.0012,.00108),offsetCandidates=(.00020,.00022,.00024),gapRatios=(.8,1.),axialIntervalCandidates=(24,30,36,42,48,60,72))
    coarse=RefinedSingleHelixSettings(base=base,transverseLevels=0,axialFactor=1,projectBoundary=True,optimizeAxial=True).generate(geometry)
    fine=RefinedSingleHelixSettings(base=base,transverseLevels=1,axialFactor=2,projectBoundary=True,optimizeAxial=True).generate(geometry)
    assert fine.cellCount>coarse.cellCount
    assert fine.metrics["sectionNodeCount"]>coarse.metrics["sectionNodeCount"]
    assert fine.metrics["axialStations"]>coarse.metrics["axialStations"]
    assert qualityDiagnostics(fine)["quality"].min()>=.30
    assert fine.metrics["minimumJacobian"]>0.
    assert np.isclose(fine.points[:,2].max(),case.length)
    print("COOLING_MESH_REGRESSION",coarse.cellCount,fine.cellCount,
          fine.metrics["minimumPrismQuality"],fine.metrics["arcProjectionBlends"])


def testGapCountedSinglePinAndPlots(tmp_path):
    from numericalResearch.meshing.gapResolution import gapAudit
    from numericalResearch.meshing.gapPlots import plotGapPlanes,plotPoorCells,plotGapCounts
    case=CoolingCase(((1,1),)); geometry,*_=case.geometry()
    mesh=gapMeshCandidates(case)[0][1].generate(geometry)
    assert mesh.metrics["minimumPrismQuality"]>=.30
    assert mesh.metrics["radialRows"]>=4
    result=gapAudit(mesh,geometry,4,stations=3)
    assert result["probeCount"]>0
    assert result["minimumIntervals"]>=1
    assert len(result["inflationZones"])==2
    assert all(z["layers"]==2 for z in result["inflationZones"])
    plotGapPlanes(mesh,result,tmp_path/"planes.png")
    plotPoorCells(mesh,tmp_path/"quality.png")
    plotGapCounts(result,tmp_path/"gaps.png")
    assert all((tmp_path/name).stat().st_size>1000 for name in ("planes.png","quality.png","gaps.png"))
    print("GAP_MESH_REGRESSION",mesh.cellCount,mesh.metrics["minimumPrismQuality"],result["minimumIntervals"],result["targetsMet"],result["probeCount"])
