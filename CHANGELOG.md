# Change log

## 0.2.0 — Numerical operator consolidation

- Added real-valued generic CG, GMRES and reusable sparse LU, with true-residual verification.
- Added optional PyAMG adapter for independent explicit SPD matrices.
- Added centered POD and uncentered truncated SVD with reusable encode/decode operations.
- Added aligned-array convergence metrics, repeated timing, numerical storage accounting, Python function and allocation profiling, and independent process execution.
- Routed the existing scalar rectangular Poisson interface through the shared solver API.
- Added tests, an executable independent numerical operators notebook and a human-readable selection and readiness guide.
- Retained historical geometric multigrid and dry structural mechanics modules; no new physical flow model, coupled-domain solver or physical validation.

## 0.1.0 — Initial repository

- Independent scalar, Stokes, multilevel and dry-beam verification archive.
- Maintained rectangular scalar, POD and structural APIs.
- Research report and reproducibility documentation.
