import numpy as np
import pytest
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.projectedFlow import ProjectedFlow

@pytest.mark.parametrize('d',[2,3])
def test_step_mesh_geometry(d):
    g=annularDomain(.00762, .0127, .0254, ((.01016, .01016), (.01524, .00762)))
    m=GradedAnnulusMesher(.002,1,.00035,1.25,12,True).mesh(g,d)
    assert m.faceTopology().componentCount==1
    assert set(m.surfaceNames)=={'inlet','outlet','heated','outer'}
    assert sum(len(m.surfaceFaceIds(k)) for k in m.surfaceNames)==len(m.faceTopology().boundaryIds)
    assert m.metrics['minimumQuality']>0
    s=ProjectedFlow(g,m,dt=.02)
    vol=g.volume
    factor=1 if d==2 else np.sin(2*np.pi/12)/(2*np.pi/12)
    assert np.isclose(s.e.mass.sum(),vol*factor,rtol=1e-12)
    if d==2:
        assert np.isclose(s.weights['heated'].sum(),g.heatedArea,rtol=1e-12)

@pytest.mark.parametrize('mode',['laminar','sst'])
def test_passive_heat_scaling(mode):
    g=annularDomain(.00762, .0127, .0254, ((.01016, .01016), (.01524, .00762)))
    m=GradedAnnulusMesher(.002,1,.00035,1.25,12).mesh(g,2)
    a=ProjectedFlow(g,m,mode,heat=5000.,dt=.02)
    b=ProjectedFlow(g,m,mode,heat=20000.,dt=.02)
    for _ in range(5):
        a.step()
        b.step()
    assert np.allclose(a.u,b.u,rtol=1e-10,atol=1e-12)
    assert np.allclose(b.T,4*a.T,rtol=1e-10,atol=1e-10)
    assert min(b.T)>=-1e-8
