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

From the repository root, set `layers` to 5, 7, 8, or 9. The mesh-only entry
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

The [nine-layer Anderson record](r9-anderson.json) and [unshifted Newton
record](r9-unshifted.json) preserve the two restart outcomes after the
original [cold check](r9-cold-probe.json). The [unshifted Newton
checkpoint](r9-unshifted-seed.npz) is an initializer with a [SHA-256
record](r9-unshifted-seed.sha256). The [eight-layer geometry audit](r8-geometry.json)
contains the intermediate mesh controls.

The [eight-layer hydraulic field](r8-hydraulic.npz) has a [SHA-256
record](r8-hydraulic.sha256). Its [complete result](r8-result.json) contains the
steady cold-map evidence and bounded scalar diagnostics. The [matched profile
comparison](profile-comparison.json) reports maximum and RMS changes at
identical physical points across the completed levels.

The [eight-to-nine-layer recovery](r9-from-r8.json) records the subsequent
13-step Newton initialization and two strict cold maps. Its
[recovery seed](r9-from-r8-seed.npz) and [checksum](r9-from-r8-seed.sha256)
preserve the state before the cold maps.

The subsequent [nine-layer cold steady check](r9-hydraulic.json) verifies
the hydraulic state. Its [field checkpoint](r9-hydraulic.npz) and
[checksum](r9-hydraulic.sha256) support the thermal replay on that same mesh.

The [nine-layer thermal and hydraulic result](r9-result.json) completes the
original 5/7/9 comparison. The 8-layer result also provides an intermediate
sample. The matched-profile comparison includes both adjacent-level pairs
and the direct 7→9 pair at identical physical coordinates.
