import numpy as np
from numericalResearch.geometry.rectangle import RectangleGrid
from numericalResearch.solvers.poisson import solvePoisson
from numericalResearch.reduction.pod import fitPod, reconstructPod

def testManufacturedPoisson():
    g=RectangleGrid(2,1,31,31); x,y=g.coordinates()
    exact=np.sin(np.pi*x/2)*np.sin(np.pi*y)
    f=1.25*np.pi**2*exact
    u,r,_=solvePoisson(g,f); v,_,_=solvePoisson(g,f,'direct')
    assert r<1e-9
    np.testing.assert_allclose(u,v,atol=1e-9)
    assert np.linalg.norm(u-exact)/np.linalg.norm(exact)<.002

def testPod():
    rng=np.random.default_rng(14); data=rng.normal(size=(20,3))@rng.normal(size=(3,15))
    m,b,_=fitPod(data,3)
    np.testing.assert_allclose(reconstructPod(data,m,b),data,atol=1e-12)
