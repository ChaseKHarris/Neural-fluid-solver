# Benchmark 003 — Steady heated stepped annulus

**Status:** Verification in progress; no qualified 2D/full-3D pair yet.

## 1. Problem description

![Actual adopted geometry and boundary conditions](steadyVerification/referenceCheckpoint/steady_geometry.png)

| Input | Common value |
|---|---:|
| Pin / step / duct radius | 7.62 / 10.16 / 12.70 mm |
| Step axial start / end | 10.16 / 15.24 mm |
| Domain length | 76.2 mm |
| Mean inlet velocity | 0.05 m/s |
| Inlet temperature | 293.15 K |
| Heat flux, all pin/collar/shoulder surfaces | 20,000 W/m² |
| Water density / dynamic viscosity | 1,000 kg/m³ / 0.001 Pa·s |
| Thermal conductivity / heat capacity | 0.6 W/(m·K) / 4,180 J/(kg·K) |

Developed annular velocity, no-slip walls, adiabatic duct, pressure outlet with developed tangential traction. Both models use identical geometry, material, governing equations and boundary conditions.

## 2. Mesh and mesh convergence

| Model | Element formulation | Verification |
|---|---|---|
| Independent axisymmetric 2D | Q2 velocity/temperature, Q1 pressure | In progress |
| Full 360° 3D | Curved 24-node hexahedra and 18-node prisms, mixed linear pressure | In progress |

Final mesh figures, independent spatial-refinement plots and verification tables will be included only when both models qualify. The acceptance requirements include 1% scalar and full-field convergence, full-wall thermal gradient, physical mass/energy balances and strict steady algebraic residuals.

## 3. Results and solver comparison

The verified 2D and full-domain 3D solutions will be compared using pressure drop, velocity and temperature fields, peak wall temperature, wall-normal thermal gradient, bulk temperature rise, mass/energy balance and controlled solve timing. **No final comparison is available yet.**

[Detailed development history, diagnostics, intermediate figures and reproducibility](DETAILS.md) · [Active verification workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49912268154)
