import numpy as np
import pytest
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.projectedFlow import ProjectedFlow
from numericalResearch.solvers.periodicPrismFlow import PeriodicPrismFlow

@pytest.mark.parametrize('mode',['laminar','sst'])
def test_rotational_restriction_matches_full(mode):
    g=annularDomain(.00762, .0127, .0254, ((.01016, .01016), (.01524, .00762)))
    m=GradedAnnulusMesher(.002,1,.00035,1.25,12,True)
    full=ProjectedFlow(g,m.mesh(g,3),mode,dt=.02)
    reduced=PeriodicPrismFlow(g,m.periodicStencil(g, compact=False),mode,dt=.02)
    for j in range(5):
        full.step()
        reduced.step()
    u,T,p=reduced.fullFields()
    assert np.allclose(u,full.u,rtol=2e-6,atol=1e-8)
    assert np.allclose(T,full.T,rtol=2e-6,atol=1e-7)
    assert np.allclose(p,full.p,rtol=2e-6,atol=1e-8)
    assert abs(reduced.energyError)<1e-10
    assert reduced.metrics()['minT']>=-1e-10
    assert np.allclose(reduced.mass.sum()*6,full.e.mass.sum(),rtol=1e-12)
