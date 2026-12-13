import numpy as np
import pytest
from numericalResearch.solvers.axisymmetric import SteppedAnnulus, AxisymmetricSolver

def test_exact_geometry():
    m=SteppedAnnulus();a,b,c,L,l=m.a,m.b,m.step,m.length,m.z1-m.z0
    assert np.isclose(m.V.sum(),np.pi*((b*b-a*a)*(L-l)+(b*b-c*c)*l),rtol=1e-13,atol=0)
    assert np.isclose(m.A[m.hot].sum(),2*np.pi*(a*(L-l)+c*l+c*c-a*a),rtol=1e-13,atol=0)
    assert np.all(m.V>0) and np.all(m.distance>0)
    with pytest.raises(ValueError):SteppedAnnulus(nr=7)

@pytest.mark.parametrize('mode',['laminar','sst'])
def test_transport(mode):
    m=SteppedAnnulus();s=AxisymmetricSolver(m,mode)
    for _ in range(10):s.step(.01)
    r=s.metrics();assert r['massResidual']<1e-12 and abs(r['energyError'])<1e-10
    assert abs(r['outletU']-.05)<1e-12 and np.all(s.T>=0) and np.all(np.isfinite(s.u))
    assert np.all(s.k>=0) and np.all(s.w>0)
