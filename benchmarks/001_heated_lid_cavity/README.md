# 001 — Heated lid-driven cavity: transient verification

**Executed:** 13 simulations, 520 accepted timesteps. Late-transient convergence screen passed. This is fluid thermal transport with prescribed wall BCs, **not** a solid/fluid conjugate heat-transfer solution.

## 1. Geometry and boundary conditions

![Square cavity, moving cooled lid and heated bottom wall](case.svg)

| Domain | Lid peak speed | Bottom heating | Time span |
|---|---:|---:|---:|
| 10 × 10 mm, unit depth | 0.01 m/s | 500 W/m² | 10 s |

Laminar, SST URANS and a stationary-wall conduction check. Initial water temperature 293.15 K; top held at 293.15 K; adiabatic sides. No buoyancy.

## 2. Mesh and quality

![Actual structured mesh connectivity at 12, 24 and 48 subdivisions](reviewFigures/meshPlanes.svg)

![Shape quality and local continuity diagnostic versus mesh refinement](reviewFigures/quality.svg)

The reconstructed grids use the identical structured triangle algorithm and recorded dimensions. All have q = 0.8660, positive areas and exact boundaries.

## 3. Spatial and temporal convergence

![Spatial refinement at dt = 0.25 s](plots/space.svg)

![Three timestep levels on the 24 mesh](plots/time24.svg)

![Fine mesh timestep comparison](plots/time48.svg)

Selected 48 × 48, dt = 0.25 s for comparisons at 2.5–10 s. Fine spatial field differences at 10 s: 2.32% velocity, 0.65% temperature rise. Startup ramp is not temporally qualified.

## 4. Results: velocity, temperature and conduction check

![Measured sampled velocity and temperature fields](plots/fields.svg)

![Bottom wall temperature distributions](plots/wallProfile.svg)

![Wall temperature evolution versus conduction and analytical check](plots/wallHistory.svg)

At 10 s, laminar and SST velocity fields differ by 0.00103%; temperature-rise fields by 0.00731%. SST decays effectively to laminar flow in this low-Re case. Not experimental turbulence validation.

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/001_heated_lid_cavity/run.py
```

[Inputs](case.json) · [Measured CSV](results.csv) · [Full numerical summary](resultsSummary.json) · [Detailed numerical record](DETAILS.md)

