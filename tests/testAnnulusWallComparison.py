import numpy as np
from testAnnulusFieldComparison import _field
from numericalResearch.diagnostics.annulusWallComparison import compareHeatedWalls,wallTrace,wallQuadrature


def testFullHeatedWallTraceAndOrientation():
    a=_field(8)
    # _field uses T=2*x+3*y+z. Exact outward shoulder gradients +/-1.
    for tag,r,theta,z,w in wallQuadrature(a,3):
        if 'Shoulder' in tag:
            trace,_=wallTrace(a,r,theta,z,tag)
            np.testing.assert_allclose(trace[:,1],1. if tag=='upstreamShoulder' else -1.,rtol=0,atol=1e-9)
    res=compareHeatedWalls(a,a)
    assert res['gradientL2']==0 and res['temperatureL2']==0
    assert res['area_m2']>0 and len(res['patches'])==4
