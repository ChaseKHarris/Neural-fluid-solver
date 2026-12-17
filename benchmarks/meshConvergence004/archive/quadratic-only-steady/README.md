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

An alternate geometric-LU Newton attempt ended with exit 137 after 818.86 s.
The PARDISO recovery produced a checkpoint with a reassembled scaled
steady residual of 1.44e-11. Fresh-factor checks wrote hydraulic fields before
the thermal stage completed. A single-thread attempt reached its 135 s total
budget during that thermal stage. Reusing the archived earlier state's factor
in GMRES yielded a hydraulic-only run with a strict cold-start verification
record.

The first bounded attempt reached its 480 s wall-clock limit. Residual
reporting identified stagnation in the final unfloored equation. The
[recovered bounded thermal replay](quadratic_t0_a18_inlet_extremum_replay.json)
converged the original nonlinear scalar residual with five generalized Newton
steps, then failed the minimum-temperature and wall-gradient criteria. The
[progress excerpt](extremum-recovery-progress.txt) records the scalar plateau
and handoff. The [quadratic-only gate](ASSESSMENT.md) contains the measured
builds and completed screens. Its [JSON](assessment.json) records the result
in machine-readable form.

The [exclusive T0/10° retry](quadratic_t0_a36_inlet_refined_resume.json)
continued the checkpoint from the earlier interrupted fine attempt. All
five attempted Newton steps reduced the original steady residual and
satisfied the strict linear residual gate. The result is an initializer;
the independent steady check has yet to pass on that mesh.
