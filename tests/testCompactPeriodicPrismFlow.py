import numpy as np
import pytest
from numericalResearch.geometry.annularDomain import annularDomain
from numericalResearch.meshing.steppedMesh import GradedAnnulusMesher
from numericalResearch.solvers.periodicPrismFlow import PeriodicPrismFlow
from numericalResearch.solvers.compactPeriodicPrismFlow import CompactPeriodicPrismFlow

@pytest.mark.parametrize('mode',['laminar','sst'])
def test_compact_matches_original(mode: str) -> None:
    """A prebuilt mesh stencil must reproduce the existing full periodic operator."""
    g=annularDomain(.00762, .0127, .0254, ((.01016, .01016), (.01524, .00762)))
    m=GradedAnnulusMesher(.002,1,.00035,1.25,16,True)
    a=PeriodicPrismFlow(g,m.periodicStencil(g, compact=False),mode,dt=.02)
    stencil = m.periodicStencil(g)
    b = CompactPeriodicPrismFlow(g, stencil, mode, dt=.02)
    assert b.fullCount==len(a.fullCells) and b.fullNodeCount==len(a.fullPoints)
    assert np.isclose(b.quality['minQ'],a.quality['minQ'],rtol=1e-10)
    for _ in range(5):
        a.step()
        b.step()
    for x,y in zip(a.fullFields(),b.fullFields()):
        assert np.allclose(x,y,rtol=2e-6,atol=1e-8)
    assert b.linearResidual<=1e-9
    assert abs(b.energyError)<1e-8
