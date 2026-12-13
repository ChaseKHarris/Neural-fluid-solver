# V0.54 — Independent multilevel algebra benchmark

This is a symmetric positive definite manufactured matrix problem, not CFD, and does not validate fluid or thermal physics. It uses a fixed structured matrix at each size and exact manufactured solution vectors. 256 independent training vectors per size, no temporal trajectories. Independent in-range and shifted spectral/noise distributions. Nine methods: Jacobi CG, symmetric Galerkin multigrid V-cycle CG, sparse LU and three randomized POD Galerkin warm starts (global 128, 16 disjoint local blocks with 128 or 512 total coordinates), each paired with either CG preconditioner. No neural network trained. All iterative solutions checked against the same full relative residual threshold 1e-8 (audit allows 1% rounding margin), and exact manufactured solutions. Timings include warm starts and solve but exclude setup, data generation and verification. CPU single BLAS thread, one seed, randomized method order. Sizes 3969 and 16129: six cases per distribution, two timings each. Size 65025: two cases per distribution, one timing each due to runtime cap. This sample is less robust. No physical mesh convergence claim. Direct LU is reused with fixed matrix. Multigrid uses two weighted Jacobi sweeps before and after coarse correction. Basis training uses manufactured vectors, not CFD. Full-system correction retains all fine variables.

Reproduce with Python and NumPy/SciPy:
```
python benchmark.py --sizes 63 127
python benchmark.py --sizes 255 --tests 2 --repeats 1
```
Each command overwrites CSV output; save the first output elsewhere before running the second if reproducing. The initial larger six-case run was stopped by runtime limit and excluded. The original raw case table is retained in the prepared local ZIP; this repository contains the historical summary and setup tables.
