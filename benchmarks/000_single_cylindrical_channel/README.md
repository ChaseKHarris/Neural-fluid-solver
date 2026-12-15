# 000 — Heated cylindrical pipe: exact-solution verification

**Accepted within scope:** steady, fully developed, axisymmetric laminar radial FV; not a general 3D CFD reference.

## 1. Geometry and boundary conditions

![Pipe geometry, uniform wall heating and flow boundary conditions](case.svg)

| D / L | Mean flow | Wall heat flux | Fluid |
|---|---:|---:|---|
| 1 / 200 mm | 0.10 m/s | 500 W/m² | Water, Re = 100 |

## 2. Mesh and quality

![Actual radial subdivisions reconstructed from the measured reference](reviewFigures/radialMesh.svg)

One-dimensional annular control volumes have positive measures. Triangle/prism shape metrics are not applicable.

## 3. Spatial convergence

![Velocity and temperature convergence versus radial cell count](convergence.svg)

Observed order ≈ 2 for both fields; 64-cell pressure-drop GCI 0.0306%. All defined reference checks passed.

## 4. Solution and analytical comparison

![Computed and analytical radial velocity and temperature profiles](profiles.svg)

| Quantity | Numerical, 64 cells | Exact |
|---|---:|---:|
| Pressure drop (Pa) | 639.843788 | 640 |
| Bulk temperature rise (K) | 0.956938 | 0.956938 |
| Wall-to-bulk rise (K) | 0.190938 | 0.190972 |
| Nusselt number | 4.364411 | 4.363636 |

Mass flow and bulk rise are imposed consistency constraints, not independent predictions.

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/000_single_cylindrical_channel/run.py
```

[Inputs](case.json) · [Exact and numerical evidence](reference.json) · [Detailed numerical record](DETAILS.md)

