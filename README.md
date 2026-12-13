# Numerical Research Toolkit

Independent scalar numerical verification, algebraic model reduction, and dry linear structural mechanics. This is an initial research package, not a production CFD solver.

## Research progress report

[Read the research findings and verification report](docs/researchReport.md) — research history, benchmark definitions, quantitative results, negative findings, limitations and references through V0.61.

## Reusable numerical operators (v0.2.0)

[Solver selection, examples and readiness audit](docs/numericalOperators.md) · [Numerical operators notebook](benchmarks/05NumericalOperators.ipynb)

The maintained API now includes real sparse CG/GMRES, reusable LU, optional PyAMG, snapshot POD/SVD, timing, storage diagnostics and independent case parallelism. These accept numerical arrays/operators and do not provide a full physical flow solver.

## Getting started

```bash
python -m pip install -e ".[dev,amg]"
python -m pytest -q
jupyter lab
```

Open the notebooks under benchmarks/ and run all cells to generate the figures. Public maintained functions and fields use camelCase, classes use PascalCase; Python special methods, pytest discovery and archival code retain conventional names. SI physical units are documented in docstrings.

| Path | Role |
|---|---|
| src/numericalResearch/geometry/ | Mesh definitions |
| src/numericalResearch/solvers/ | Scalar elliptic verification |
| src/numericalResearch/reduction/ | Algebraic POD |
| src/numericalResearch/diagnostics/ | Error, timing, storage and independent batches |
| src/numericalResearch/structures/ | Static, modal and prescribed mechanical load histories |
| benchmarks/ | Runnable Jupyter examples and historical figures |
| tests/ | Regression tests |
| archive/ | Selected independent historical benchmark source and results |
| docs/ | Design, provenance, conventions |

## Notebooks

- [01 Scalar verification](benchmarks/01ScalarVerification.ipynb) — rectangular mesh and CG/direct comparison.
- [02 Dry beam](benchmarks/02DryBeam.ipynb) — static, modal and transient mechanics.
- [03 POD](benchmarks/03Pod.ipynb) — held-out reconstruction.
- [04 Historical verification](benchmarks/04HistoricalVerification.ipynb) — measured runtime comparisons.

- [05 Numerical operators](benchmarks/05NumericalOperators.ipynb) — selection, independent algebraic comparison, timing and POD/SVD.

## Historical archive

Versions V0.25, V0.54 and V0.57–0.61 are retained separately from the maintained API. See docs/provenance.md for migration details and limitations. No CFD turbulence validation, specialized coupled solver, or large datasets are included. No license selected.
