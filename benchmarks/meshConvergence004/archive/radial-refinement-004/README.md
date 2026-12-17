# Benchmark 004 controlled radial study

The [study in the benchmark README](../../README.md#20-controlled-wall-normal-refinement-at-20)
describes the shared geometry, mesh controls, verification gates, and
numerical comparison.

- The geometry JSONs contain actual first corner and midside steps, all
  layer thickness distributions, wall-normal duct clearances, first-spoke
  angles, Jacobian certificates, and geometry fingerprints.
- The five-layer reference is the existing verified coarse hydraulic state
  and bounded thermal replay. Its radial profiles were evaluated from the
  original saved temperature field on the exact mesh.
- Newton records contain initializer histories. Hydraulic records are written
  after the independent steady map and conservation checks. Result records
  add the bounded scalar residual, physical thermal diagnostics, and the
  matched finite-element profiles.

The seven-layer Newton run began before an initializer regression exposed
a maximum 58 nm transverse-coordinate discrepancy in the earlier one-coordinate
projection. The correction inverts both Q8 coordinates. The seven-layer
state passed its subsequent cold-start map on the original equations and the
later temperature evaluation used the corrected physical sampling. The
initializer discrepancy therefore affected only the starting iterate and its
recovery runtime.

## Reproduction

From the repository root, set `layers` to 5, 7, or 9. The mesh-only entry
point prints a geometry record and writes the full mapped section.

```bash
python benchmarks/meshConvergence004/run.py --family quadratic --level 0 \
  --intervals 18 --mesh-policy wall_inlet_graded --radial-layers "$layers" \
  --mixed-pressure --mesh-only --tag _audit
```

Use the previous verified radial level's hydraulic field for `previous_state`.
The seed step and hydraulic verification are separate phases. PARDISO is the
repository's optional sparse solver dependency.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python -u benchmarks/meshConvergence004/run.py --family quadratic --level 0 \
  --intervals 18 --mesh-policy wall_inlet_graded --radial-layers "$layers" \
  --mixed-pressure --method pardiso --equilibration 4 --no-reuse --warm \
  --from-state "$previous_state" --newton-initialize --newton-seed-only \
  --newton-iterations 20 --newton-velocity-regularization 0.025 --tag _seed
python -u benchmarks/meshConvergence004/run.py --family quadratic --level 0 \
  --intervals 18 --mesh-policy wall_inlet_graded --radial-layers "$layers" \
  --mixed-pressure --method pardiso --equilibration 4 --no-reuse --warm \
  --from-state "benchmarks/meshConvergence004/results/quadratic_t0_a18_r${layers}_seed_seed.npz" \
  --cold-linear-start --maxit 3 --schemes extremum_supg --tag _verified
```
