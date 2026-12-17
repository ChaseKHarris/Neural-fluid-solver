# Benchmark 003 — Steady heated stepped annulus

**Status:** The steady 2D axisymmetric reference is verified. The finest full-volume 3D candidate matches the principal scalar quantities, but the temperature field has not qualified. No final pair is claimed.

## 1. Problem description

![Actual adopted geometry and boundary conditions](steadyVerification/archive/run-49926016803/steady_geometry.png)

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

![Verified 2D mesh](steadyVerification/archive/run-49926016803/axisymmetric_mesh.png)

| Model | Elements | Nodes | Verification |
|---|---|---:|---|
| Independent axisymmetric 2D | Q2 velocity/temperature, Q1 pressure | 196,069 | Independent radial, axial and corner refinements passed |
| Full 360° 3D candidate | Curved 24-node hexes and 18-node wedges, mixed linear pressure | 377,232 | Steady flow and strict scalar residual passed; temperature qualification open |

[2D refinement figures](steadyVerification/archive/run-49926016803/axisymmetric_convergence.png) · [2D acceptance data](steadyVerification/archive/run-49926016803/axisymmetric_assessment.json) · [Full-volume 3D campaign and artifacts](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49987979343)

## 3. Measured comparison

| Quantity | Verified 2D | Finest 3D candidate |
|---|---:|---:|
| Pressure drop (Pa) | 4.22883 | 4.23201 |
| Peak wall temperature rise (K) | 78.06320 | 77.73483 |
| Bulk temperature rise (K) | 1.18345 | 1.18296 |
| Wall-gradient relative L2 error | 0.771% | 0.930% |
| Heat imbalance | 0.00156% | 0.00278% |
| Minimum temperature rise (K) | −0.0000025 | **−0.03185** |
| Strict scalar residual | 4.64e−10 | 3.81e−10 |

The finest 3D candidate differs from the 2D reference by 0.70% in velocity L2
and 7.77% in **temperature-rise** L2. It fails both the 1% thermal field
criterion and the 1 mK undershoot limit, despite passing mass, heat balance,
wall-gradient and algebraic checks. No criterion was relaxed. The 3D model
assembles the full 360° mesh and checks its full rows; the orbit momentum
solve uses the rotationally symmetric algebraic subspace. The separate
unrestricted LU pilot is coarser and did not qualify.

[Verified 2D fields](steadyVerification/archive/run-49926016803/axisymmetric_fields.png) · [Finest 3D job](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49987979343/job/154084772143) · [Detailed development history](DETAILS.md)
