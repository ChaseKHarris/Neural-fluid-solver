# Numerical operators: user guide and readiness audit

Version 0.2.0. These APIs solve independent algebraic systems or analyze numerical arrays. They do not assemble governing fluid or thermal equations. The repository remains a numerical research toolkit, not a complete flow solver.

## Quick start

```bash
python -m pip install -e ".[dev,amg]"
python -m pytest -q
jupyter lab
```

Run [05NumericalOperators](../benchmarks/05NumericalOperators.ipynb). No commercial CFD package is required for this independent algebraic notebook.

## Select a solver

| Situation | API | Important conditions |
|---|---|---|
| SPD explicit or matrix-free system | solveLinear(method="cg") | SPD operator and compatible SPD preconditioner |
| General nonsingular real system | solveLinear(method="gmres") | Restart and conditioning matter |
| Explicit square system, one-off direct solve | solveLinear(method="lu") | Setup cost not included in result.solveSeconds |
| Fixed explicit matrix, repeated RHS | SparseFactorization | Rebuild when matrix changes |
| Explicit SPD system, diagonal preconditioner | jacobiPreconditioner | Nonzero positive diagonal |
| Explicit suitable SPD matrix, optional AMG | AlgebraicMultigrid | PyAMG dependency; not geometry-specific |
| Matrix-free operator | scipy.sparse.linalg.LinearOperator | User supplies action and appropriate solver |
| Centered POD / uncentered SVD | fitBasis | Consistent feature units; reconstruction, not dynamics |
| Performance and storage accounting | timeCalls, arrayStorageBytes | Not peak RSS; setup timed separately |
| Independent case execution | mapIndependent | Importable picklable function; main guard for process pool |

```python
import numpy as np
from scipy.sparse import diags
from numericalResearch.solvers import (
    solveLinear, SparseFactorization, jacobiPreconditioner, AlgebraicMultigrid
)
A = diags([-1., 3., -1.], [-1, 0, 1], shape=(100, 100), format="csr")
b = np.ones(100)
result = solveLinear(A, b, preconditioner=jacobiPreconditioner(A))
assert result.converged
factor = SparseFactorization(A)
other = factor.solve(2*b)
print(factor.setupSeconds, other.solveSeconds, other.relativeResidual)
amg = AlgebraicMultigrid(A)
mgResult = solveLinear(A,b,preconditioner=amg.asPreconditioner())
```

A has generic units [B/X], b [B], x [X]; mixed-unit systems require caller-controlled scaling. The final true residual is recomputed independently. Convergence does not certify a physical model or guarantee solution error in an ill-conditioned system. LU and iterative solveSeconds exclude residual verification, and LU excludes factorization setup. timeCalls includes all code inside the supplied callable.

## POD and SVD

```python
from numericalResearch.reduction import fitBasis
rng = np.random.default_rng(4)
data = rng.normal(size=(40,3)) @ rng.normal(size=(3,10))
model = fitBasis(data[:30], rank=3)
coords = model.encode(data[30:])
reconstructed = model.decode(coords)
```

Use center=False for uncentered SVD; energyFraction=.99 can replace rank (not both). The reported energy fraction is training squared singular-value content, not physical energy or an error guarantee. The original fitPod/reconstructPod interface is retained.

## Timing and independent case execution

```python
from numericalResearch.diagnostics import timeCalls, arrayStorageBytes
print(timeCalls(lambda: factor.solve(b), repeats=5, nativeThreads=1))
print(arrayStorageBytes(A), factor.storedBytes)
```

For multiple independent jobs, put an importable worker function in a Python module and use mapIndependent inside a script's if __name__ == "__main__" guard. It uses a spawned process pool and limits supported native threadpools per job. Serialization and memory duplication can erase any speedup. Notebook-local worker functions and shared mutable factorization objects should not be passed to the process pool. This is not MPI or parallelism inside one sparse system.

## Function profiling

```python
from numericalResearch.diagnostics import profileCall
profile = profileCall(lambda: factor.solve(b))
print(profile.statistics)
print(profile.pythonPeakBytes)
```

This gives cumulative Python function costs and the peak memory tracked by Python's allocation tracer. It is intentionally separate from uninstrumented timing. Native library allocations and process RSS are not fully captured. Use the numerical array storage functions for explicit matrix and factor buffers. Run `python examples/independentCases.py` for a guarded serial/process-parallel comparison that includes worker startup and data serialization.

The legacy rectangular Poisson convenience function now delegates to the shared linear solver, preserving its method names, input shapes and returned tuple. Its direct timing includes factorization; generic reused LU solve time excludes it.

## Readiness audit

| Capability | Evidence / limitation |
|---|---|
| Scalar rectangular elliptic equation | Maintained Poisson API; homogeneous Dirichlet, independent scalar problem |
| Sparse CG/direct solver | Maintained scalar API; new generic real linear interface |
| General GMRES and reused LU | New algebraic API with independent regression cases |
| Geometric multigrid and matrix-free experiments | Archived cube and scalar cylinder scripts; no general geometry interface |
| Algebraic multigrid | New optional third-party adapter, not a new physical model |
| Reduced representation | Maintained snapshot POD and SVD; no prediction or closure |
| Structural dynamics | Maintained independent dry beam API |
| Full transient multidimensional incompressible equations | Not implemented as a general maintained solver |
| Geometry import, mesh generation for connected fluid domains | Not implemented |
| Physical boundary conditions and coupled flux/pressure interfaces | Not implemented |
| Turbulence and thermal transport | No validated maintained implementation |
| Local wall-temperature prediction | Not established |
| Distributed solve / GPU / MPI | Not implemented |
| External physical validation | Outstanding |

Do not treat the archive as a completed production physical solver. The new APIs intentionally accept preassembled algebraic operators without implementing physical geometry, coupled-domain models, or problem-specific closures. Archived results are historical, not rerun by this refactor. Reusable factorizations must not be cached across changed matrices. A matrix-free operator may save explicit storage but its actual temporary buffers and runtime need independent measurement. The toolkit does not automatically infer mesh/time alignment or convergence; relativeError compares already aligned arrays.

## References

- [SciPy sparse linear algebra](https://docs.scipy.org/doc/scipy/reference/sparse.linalg.html)
- [PyAMG smoothed aggregation](https://pyamg.readthedocs.io/en/latest/generated/pyamg.aggregation.html)
- [PyAMG multilevel interface](https://pyamg.readthedocs.io/en/latest/generated/pyamg.multilevel.html)
- [threadpoolctl](https://github.com/joblib/threadpoolctl)
- [Research report](researchReport.md) and [provenance](provenance.md)
