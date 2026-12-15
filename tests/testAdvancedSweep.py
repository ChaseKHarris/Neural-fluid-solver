"""Focused polynomial, derivative and geometry verification."""
import numpy as np
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.verification.axialOrderStudy import basis,HelicalManufacturedField

def testQuadraticBasis():
    for t in (0,.2,.5,.8,1):
        v,d=basis(t,2);x=np.array([0.,.5,1.])
        np.testing.assert_allclose(v.sum(),1);np.testing.assert_allclose(d.sum(),0,atol=1e-14)
        np.testing.assert_allclose(v@x**2,t*t,atol=1e-14);np.testing.assert_allclose(d@x**2,2*t,atol=1e-14)

def testCubicSweep():
    z=np.array([0.,.2,.7,1.]);xy=np.array([[0.,0.],[1.,0.],[0.,1.]])
    p=np.vstack([np.column_stack((xy+np.array([.1*t**3,0.]),np.full(3,t))) for t in z]);c=np.arange(6)[None,:]+np.arange(3)[:,None]*3
    s=CubicSweep(p,c);r=s.determinantBounds();assert r['uncertifiedCells']==0;np.testing.assert_allclose(r['volume'],.5)
    for k in range(3):
        q,d=s.evaluate(k,.4);t=z[k]+.4*(z[k+1]-z[k]);np.testing.assert_allclose(q[:,:2],xy+[.1*t**3,0],atol=1e-14)
    assert CubicSweep.bound(np.array([[1.],[-.1],[1.]]))[0]>0

def testHelicalManufacturedGradient():
    f=HelicalManufacturedField(np.array([[0.,0.],[.0127,0.]]),.0254);x=np.array([[.004,.001,.009],[.008,.004,.012]]);u,g=f.evaluate(x)
    for j in range(3):
        h=np.zeros(3);h[j]=1e-8;v=(f.evaluate(x+h)[0]-f.evaluate(x-h)[0])/2e-8
        np.testing.assert_allclose(v,g[:,j],rtol=1e-7,atol=1e-6)
