from types import SimpleNamespace
import numpy as np
import unittest
from numericalResearch.meshing.circularOffset import CircularOffsetPolicy,buildCircularSection,sweepSection
from numericalResearch.meshing.quadraticBasis import certifyQ8,certifyT6,auditQ8,auditT6
from numericalResearch.solvers.quadraticHelical import solveQuadraticHelical

def fixture(wrapped=False):
    R=.00381;r=.00075;d=R+r-.0001
    xi=(d*d+R*R-r*r)/(2*d);yi=np.sqrt(R*R-xi*xi)
    beta=.3*np.arctan2(yi,xi-d)+.7*np.arccos((R-r)/d)
    n=np.array([np.cos(beta),np.sin(beta)]);t=np.array([-n[1],n[0]])
    W=np.array([d,0.])+r*n;h=d*n[0]+r;P=h*n-np.sqrt((R-h)*(R+h))*t
    b=np.array([P,W,W*[1,-1],P*[1,-1]])
    w=SimpleNamespace(diameter=2*r,pitchLength=.0508,handedness=1,center=lambda p,z:np.array([d,0.]),bridge=lambda p,z:b)
    return SimpleNamespace(radius=R,center=(0.,0.),wire=w if wrapped else None)

def checkConformingAndSweep(wrapped):
    s=buildCircularSection(fixture(wrapped),.00561 if wrapped else .008,CircularOffsetPolicy(sectors=48))
    p,q,t=s["points"],s["quads"],s["tri"]
    assert min(certifyQ8(p,q))>0 and min(certifyT6(p,t))>0
    seen={}
    for c in [q,t]:
        n=c.shape[1]//2
        for a,b,m in np.stack((c[:,:n],np.roll(c[:,:n],-1,axis=1),c[:,n:]),axis=-1).reshape(-1,3):
            seen.setdefault(tuple(sorted((a,b))),[]).append(m)
    assert all(len(v) in (1,2) and len(set(v))==1 for v in seen.values())
    assert {k for k,v in seen.items() if len(v)==1}=={tuple(sorted(e[:2])) for e in s["edges"]}
    z=np.array([0.,.0127,.0508]);x=sweepSection(s,z)
    assert np.allclose(x[0,:,:2],x[-1,:,:2])
    assert np.allclose(x[1,:,:2],p@np.array([[0,1],[-1,0]]) if wrapped else p)
    assert np.allclose(x[:,:,2],z[:,None])

def testBiasAndClearance():
    pin=fixture(True)
    a=buildCircularSection(pin,.00561,CircularOffsetPolicy(sectors=40,wireBias=0))
    b=buildCircularSection(pin,.00561,CircularOffsetPolicy(sectors=40,wireBias=2))
    assert len(a["points"])==len(b["points"])
    assert min(np.r_[auditQ8(b["points"],b["quads"])["scaled"],auditT6(b["points"],b["tri"])["scaled"]])>min(np.r_[auditQ8(a["points"],a["quads"])["scaled"],auditT6(a["points"],a["tri"])["scaled"]])
    with unittest.TestCase().assertRaisesRegex(ValueError,"clearance"):buildCircularSection(pin,.0053,CircularOffsetPolicy())

def testBareAnalyticalPressure():
    s=buildCircularSection(fixture(),.008,CircularOffsetPolicy(sectors=16,coreRows=3))
    result,_=solveQuadraticHelical(s,np.inf,.0254,.05,5000,quiet=True)
    assert result["converged"] and abs(result["pressureDropPa"]/.860336112188762-1)<.003
    assert result["fluxRelativeError"]<1e-10 and result["thermalAlgebraicResidual"]<1e-8

class TestCircularOffset(unittest.TestCase):
    def testBareConformity(self):checkConformingAndSweep(False)
    def testWrappedConformity(self):checkConformingAndSweep(True)
    def testBiasAndClearance(self):testBiasAndClearance()
    def testBareAnalyticalPressure(self):testBareAnalyticalPressure()

if __name__=="__main__":unittest.main()
