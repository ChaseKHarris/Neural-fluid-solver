import numpy as np
from numericalResearch.verification.coolingCase import CoolingCase,meshCandidates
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
    levels=meshCandidates(case)
    coarse=levels[0][1].generate(geometry)
    fine=levels[1][1].generate(geometry)
    assert fine.cellCount>coarse.cellCount
    assert fine.metrics["sectionNodeCount"]>coarse.metrics["sectionNodeCount"]
    assert fine.metrics["axialStations"]>coarse.metrics["axialStations"]
    assert qualityDiagnostics(fine)["quality"].min()>=.30
    assert fine.metrics["minimumJacobian"]>0.
    assert np.isclose(fine.points[:,2].max(),case.length)
    print("COOLING_MESH_REGRESSION",coarse.cellCount,fine.cellCount,
          fine.metrics["minimumPrismQuality"],fine.metrics["arcProjectionBlends"])
