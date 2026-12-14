"""Smoke check on the actual helical benchmark section, not a mesh-convergence claim."""
import json
from pathlib import Path
import numpy as np
from numericalResearch.solvers.helical import HelicalSection,solveHelical


def test_helical_reference_conservation():
    path=Path(__file__).resolve().parents[1]/"benchmarks"/"004_heated_wrapped_pin"/"referenceSection.json"
    d=json.loads(path.read_text())
    s=HelicalSection(d["points"],d["cells"],d["edges"],d["tags"])
    refined=s.refine()
    assert len(refined.cells)==4*len(s.cells)
    row,f=solveHelical(s,tol=2e-4,maxIter=80)
    assert row["converged"]
    assert row["minQuality"]>.3
    assert row["fluxRelativeError"]<1e-8
    assert row["thermalAlgebraicResidual"]<1e-8
    assert row["thermalCompatibility"]<1e-8
    assert np.isfinite(f["velocity"]).all()
    assert 0.32<row["bulkRiseK"]<0.33
    assert 250<row["pressureDropPa"]<400
