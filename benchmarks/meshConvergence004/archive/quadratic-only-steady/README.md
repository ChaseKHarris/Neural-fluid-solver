# Quadratic-only steady Benchmark 004 evidence

The [benchmark README](../../README.md#19-quadratic-only-steady-refinement)
gives the mesh requirements, acceptance gates and reproducible commands.

- The [upstream manifest](upstream-artifacts.json) links the two exact
  archived initialization records and publishes their verified artifact hashes.
- The [mesh sequence](mesh-sequence.json) gives the fingerprints and local
  elapsed geometry-build times for the six required cross-line and diagonal meshes.
- The [linear probe](pardiso-linear-probe.json) measured a single original-system
  factorization and reproduced the earlier rejected velocity update.
- The [cold hydraulic verification](quadratic_t0_a18_inlet_independent.json)
  independently formed and solved the strict fixed-point map on T0/20°.
  The [progress CSV](quadratic_t0_a18_inlet_independent_progress.csv) shows the
  22 Krylov iterations and both mass checks. Its [hydraulic field](quadratic_t0_a18_inlet_independent_hydraulic.npz)
  and [SHA-256](quadratic_t0_a18_inlet_independent_hydraulic.sha256) support exact
  thermal replay. The older archived state's factor served as a preconditioner.
- The [thermal screen](quadratic_t0_a18_inlet_thermal_screen.json) preserves
  the three rejected thermal fields' metrics on those hydraulics, including
  the inlet-temperature, heat-balance and wall-gradient checks.

The data were generated using the original 004 mesh-convergence physical case.
Elapsed times are local diagnostic times, with initialization and replay costs
identified in the benchmark README.
