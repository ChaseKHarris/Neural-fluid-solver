import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.verification.axialOrderStudy import AxialOrderStudy,basis

class AxialSine:
    centers=np.array([[0.,0.]])
    orbit=0.
    pitch=1.
    def evaluate(self,x):
        return np.sin(np.pi*x[:,2]),np.column_stack((np.zeros((len(x),2)),np.pi*np.cos(np.pi*x[:,2])))

def convergence():
    z=np.linspace(0,1,25);xy=np.array([[0.,0.],[1.,0.],[0.,1.]])
    p=np.vstack([np.column_stack((xy+[.2*t**3,0],np.full(3,t))) for t in z])
    cells=np.arange(6)[None]+3*np.arange(24)[:,None]
    m=CubicSweep(p,cells)
    study=AxialOrderStudy(p,cells,AxialSine(),m)
    return [study.run(order,span,quadratureOrder=5,errorQuadratureOrder=8)[0]
            for order in (1,2,3) for span in (12,6,3)]

def testCubicBasisReproducesPolynomials():
    x=np.linspace(0,1,4)
    for t in np.linspace(0,1,11):
        n,d=basis(t,3)
        for k in range(4):
            np.testing.assert_allclose(n@x**k,t**k,atol=2e-14)
            np.testing.assert_allclose(d@x**k,k*t**(k-1) if k else 0.,atol=2e-14)

def testAxialConvergence():
    rows=convergence()
    for p in (1,2,3):
        r=[x for x in rows if x['order']==p]
        l2=np.log2(r[-2]['l2Error']/r[-1]['l2Error'])
        h1=np.log2(r[-2]['gradientError']/r[-1]['gradientError'])
        assert l2>p+.8 and h1>p-.15
        assert all(x['residual']<1e-10 for x in r)
