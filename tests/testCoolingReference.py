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
