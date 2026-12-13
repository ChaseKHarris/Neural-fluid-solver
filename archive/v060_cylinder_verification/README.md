# V0.60 — Circular cylinder scalar numerical verification

Independent manufactured scalar Poisson problem on a straight circular cylinder, radius 1 and length 20 (length/diameter = 10). Zero scalar boundary values on the ends and curved outer surface. The angular coordinate wraps around; the axis has zero radial face area. No fluid flow, heat transport, turbulence, pressure–velocity coupling, or commercial solver is represented by this test.

Run `python benchmark.py` with NumPy and SciPy installed. The script compares assembled sparse CSR and matrix-free Jacobi-preconditioned CG at a relative residual tolerance of 1e-10 on three meshes. Timings are medians of three single-threaded CPU runs. The operator storage counts exclude shared preconditioner vectors, solution arrays, temporary arrays and process memory. The operator setup timing excludes shared coefficient preparation, and the matrix-free setup time measures wrapper construction only; do not use it as a full setup comparison. No multigrid is implemented in this version. The manufactured solution is smooth and contains only low angular and axial frequencies; the results are not a general performance claim.

All six comparisons pass operator agreement, convergence and discrete solution agreement assertions. See results.csv for measured results.
