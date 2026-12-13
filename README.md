# Numerical Research Toolkit

Independent scalar numerical verification, algebraic model reduction, and dry linear structural mechanics. This initial package is not a production CFD solver.

## Getting started

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
jupyter lab
```

Open the notebooks under `benchmarks/` and run all cells to generate the figures. Public maintained functions and fields use camelCase, classes use PascalCase; Python special methods, pytest discovery and archival code retain conventional names. SI physical units are documented in docstrings.

| Path | Role |
|---|---|
| `src/numericalResearch/geometry/` | Mesh definitions |
| `src/numericalResearch/solvers/` | Scalar elliptic verification |
| `src/numericalResearch/reduction/` | Algebraic POD |
| `src/numericalResearch/structures/` | Static, modal and prescribed mechanical load histories |
| `benchmarks/` | Runnable Jupyter notebooks with plotting cells |
| `tests/` | Regression tests |
| `docs/` | Design, provenance, conventions |

No CFD turbulence validation, specialized coupled solver, or large datasets are included. No license selected.
