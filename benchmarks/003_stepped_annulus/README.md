# Benchmark 003 — Steady heated stepped annulus

**Status:** The independent steady 2D axisymmetric reference is verified. Full 360° quadratic 3D qualification is pending. The final benchmark comparison will be published here only after both models independently qualify.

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

## 2. Verified reference mesh

![Verified 2D mesh](steadyVerification/archive/run-49926016803/axisymmetric_mesh.png)

The selected independent axisymmetric Q2/Q1 reference has 196,069 nodes and 48,720 cells. Independent radial, axial and corner refinement passed the unchanged verification criteria.

[Reference refinement figures](steadyVerification/archive/run-49926016803/axisymmetric_convergence.png) · [Reference acceptance data](steadyVerification/archive/run-49926016803/axisymmetric_assessment.json)

## 3. Verified reference results

![Verified 2D fields](steadyVerification/archive/run-49926016803/axisymmetric_fields.png)

| Quantity | Verified 2D |
|---|---:|
| Pressure drop (Pa) | 4.228827 |
| Peak wall temperature rise (K) | 78.063196 |
| Bulk temperature rise (K) | 1.183446 |
| Wall-gradient relative L2 error | 0.770531% |
| Heat imbalance | 0.001562% |
| Minimum temperature rise (K) | −0.00000251 |
| Strict scalar residual | 4.64e−10 |

The selected full 3D mesh, independent convergence figures, side-by-side fields and quantitative solver comparison, including controlled timings, will be added upon qualification. [Detailed development history](DETAILS.md).
