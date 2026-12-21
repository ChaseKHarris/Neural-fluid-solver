"""Factor replacement must not retain the rejected inverse during allocation."""
import weakref
import numpy as np
import pytest
from scipy.sparse import diags
from numericalResearch.solvers import sparseSystems as ss


@pytest.mark.parametrize("method,ctor", [
    ("geometric-lu", "EquilibratedLU"),
    ("axial-gmres", "AxialSchwarz"),
])
def test_rejected_cached_factor_is_released_before_rebuild(monkeypatch, method, ctor):
    actual = getattr(ss, ctor)
    refs = []

    def checked_constructor(*args, **kwargs):
        if refs:
            assert refs[-1]() is None, "failed cached factor still retained"
        factor = actual(*args, **kwargs)
        refs.append(weakref.ref(factor))
        return factor

    monkeypatch.setattr(ss, ctor, checked_constructor)
    n = 12
    planes = np.arange(n)
    coords = np.column_stack((planes, np.zeros(n), np.zeros(n)))
    settings = ss.ReuseSettings(method=method, relativeTolerance=1e-9,
                                schwarzBlockPlanes=2, schwarzOverlap=1,
                                schwarzAdditive=True, restart=12, maxCycles=3)
    solver = ss.ReusedLinearSystems(settings, dofPlanes=planes, dofCoordinates=coords)
    A = diags([-np.ones(n-1), 4*np.ones(n), -np.ones(n-1)], [-1,0,1], format="csr")
    b = np.linspace(1.,2.,n)
    fixed = np.array([], dtype=int)
    values = np.array([], dtype=float)
    x=solver.solve(A,b,fixed,values,1e-9,field="momentum")
    assert np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-9
    assert len(refs)==1 and refs[0]() is not None
    real_gmres = solver._gmres
    calls = 0

    def reject_reuse_once(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 1:
            return None
        return real_gmres(*args, **kwargs)

    monkeypatch.setattr(solver, "_gmres", reject_reuse_once)
    B = A + diags(np.ones(n), format="csr")
    y=solver.solve(B,b,fixed,values,1e-9,field="momentum")
    assert np.linalg.norm(B@y-b)/np.linalg.norm(b)<1e-9
    assert len(refs)==2 and refs[0]() is None and refs[1]() is not None
