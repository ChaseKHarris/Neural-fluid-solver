# Benchmark 003 — Steady heated stepped annulus

**Verified:** independent 2D axisymmetric reference and full 360° quadratic 3D solution agree within 1% in the specified scalar and volume-field norms, with all physical and algebraic acceptance gates passed. Local sharp-corner derivative values are not pointwise-converged.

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

## 2. Meshes and independent convergence

![Actual selected 2D and 3D meridional meshes and step detail](steadyVerification/verifiedFigures/selected_meridional_meshes.png)

![Actual full 360° quadratic transverse mesh](steadyVerification/verifiedFigures/selected_transverse_mesh.png)

| Selected model | 2D axisymmetric | Full 360° 3D |
|---|---:|---:|
| Discretization | Q2/Q1 | Curved Q8×P2 / T6×P2, mixed pressure |
| Base refinement parameters (r / z / corner) | 64 / 120 / 6 | 18 / 62 / 6 |
| Actual radial / axial partitions | 140 / 384 | 50 / 210 |
| Circumferential cells | — | 40 (9° per cell) |
| Elements | 48,720 | 383,400 |
| Nodes | 196,069 | 2,316,640 |
| Pressure nodes | 49,315 | 388,200 |

The 3D model contains 370,200 24-node and 13,200 18-node curved quadratic swept elements. Independent refinement changes one direction at a time, on identical physics. The selected meshes and each reported comparison mesh pass physical gates.

![Independent scalar and field convergence: actual measured changes](steadyVerification/verifiedFigures/independent_convergence.png)

| Family | Independent refinement interval | Velocity L2 (%) | Temperature-rise L2 (%) | Max scalar change (%) |
|---|---|---:|---:|---:|
| 2D | r48 → r64 | 0.0055 | 0.0145 | 0.0010 |
| 2D | z96 → z120 | 0.0270 | 0.7437 | 0.1334 |
| 2D | c5 → c6 | 3.03e-7 | 4.32e-7 | 4.47e-7 |
| 3D | 50 → 52 radial cells (r18 → r19) | 0.0859 | 0.4264 | 0.0128 |
| 3D | 186 → 210 axial cells (z54 → z62) | 0.0952 | 0.8081 | 0.1115 |
| 3D | 36 → 40 angular cells | 0.0113 | 0.1870 | 0.0047 |
| 3D | 48 → 50 radial cells (local) | 0.0099 | 0.0204 | 0.0081 |
| 3D | c6 → nested half-tip cells | 0.0015 | 0.0025 | 0.0008 |

Values are physical-volume-weighted relative L2 differences; 3D comparisons use the maximum from both quadrature directions and orders 3/4. Scalar changes cover pressure loss, peak/mean wall and bulk rise, RMS velocity (plus flow, heated area and heat input for 3D). The unchanged acceptance criterion is 1% for each reported quantity. The c6 sharp-corner check halves the smallest corner intervals without removing existing edges. [2D assessment](steadyVerification/archive/run-49926016803/axisymmetric_assessment.json) · [3D directional data](steadyVerification/verifiedFigures/convergence.json) · [Full corner check](steadyVerification/archive/run-50659723121/direct-corner.json).

## 3. Verified steady results

![Physical meridional velocity, temperature rise and pressure comparisons; identical color scales](steadyVerification/verifiedFigures/selected_fields.png)

Both columns use the actual selected fields; the right column is a physical meridional slice of the full 360° solution. Pressure colors alone are clipped to −1–6 Pa for display of the bulk field; actual corner extrema are not clipped in the solution or integrated quantities.

| Common quantity | 2D axisymmetric | Full 360° 3D | Relative difference |
|---|---:|---:|---:|
| Pressure drop (Pa) | 4.228827 | 4.228942 | 0.00271% |
| Peak wall temperature rise (K) | 78.063196 | 77.971562 | 0.1174% |
| Mean heated-wall rise (K) | 24.689201 | 24.691518 | 0.00939% |
| Bulk temperature rise (K) | 1.183446 | 1.183445 | 0.0000634% |
| RMS velocity (m/s) | 0.06152765 | 0.06152892 | 0.00206% |
| Heat input (W) | 80.262465 | 80.262410 | 0.0000678% |
| Flow (m³/s) | 1.621464e−5 | 1.621464e−5 | < 1e−9% |

| Verification metric | 2D axisymmetric | Full 360° 3D | Acceptance |
|---|---:|---:|---:|
| Full heated-wall gradient relative L2 error vs prescribed flux | 0.770531% | 0.970796% | < 1% |
| Physical heat imbalance | 0.001562% | 0.003298% | < 0.1% |
| Relative physical mass imbalance | 1.88e−15 | 2.14e−8 | < 2e−6 |
| Minimum temperature rise (K) | −2.51e−6 | −9.22e−5 | ≥ −0.001 |
| Outlet backflow fraction | 0 | 0 | < 1e−5 |
| Strict momentum linear residual (original rows) | 7.52e−10 | 2.57e−11 | < 1e−9 |
| Strict final scalar residual | 4.64e−10 | 6.73e−10 | < 1e−9 |
| Nonlinear steady update / residual | 4.71e−11 | 1.17e−5 | < 1e−9 (2D) / 2e−5 (3D) |

Direct comparison over the common full fluid volume gives **0.08986% velocity L2** and **0.85458% temperature-rise L2** (excluded geometric sliver fraction 1.08e−7). Full heated-wall trace differences are 1.000–1.028% temperature-rise L2 and 0.638–0.739% normal-gradient L2, with a largest sampled wall temperature difference of 1.923 K. The integrated physical gradient criterion includes all wall faces; pointwise singular sharp-corner pressure/gradient extrema are not established as converged. The finer corner partition confirms bulk and peak rise, with maximum sampled wall-temperature change 0.00153 K. These are numerical verification results for the ideal laminar continuum geometry, not experimental validation. [Actual field comparison](steadyVerification/archive/run-50610348358/3d_r18_z62_t40_bounded-all-angle_comparison.json) · [Full wall comparison](steadyVerification/archive/run-50572982097/wall-cross-2d.json).

### Solver comparison on matched hardware

Sequential runs on the same AMD EPYC 7763 runner (4 logical CPUs, 16.76 GB RAM; one BLAS thread). Each starts from its own converged momentum field and recomputes the steady thermal solution and original residuals. The 2D initializer meets the nonlinear gate without a new momentum linear solve; both 3D methods perform one momentum solve. These are **warm steady verification timings**, not cold-start time-to-solution.

| Method | Momentum (s) | Thermal (s) | Solve (s) | Total elapsed (s) | Peak RSS (GiB) |
|---|---:|---:|---:|---:|---:|
| 2D direct | — | — | 8.91 | 10.22 | 1.72 |
| Full 3D orbit acceleration | 793.33 | 396.87 | 1,190.21 | 1,431.39 | 14.89 |
| Full 3D all-angle momentum | 3,418.65 | 412.46 | 3,831.10 | 4,074.69 | 14.88 |

The orbit method accelerates the symmetric subspace of the full assembly, not a sector mesh. The all-angle method retains all 40 angular modes in the momentum correction; both methods check the original full rows. The conservative 3D scalar uses SUPG with conservative local diffusion and unrestricted residual correction. Both 3D timing solutions are bitwise identical to the selected full-domain field; the orbit solve is 3.22× faster in solve time. This comparison verifies the symmetric solution and its unrestricted momentum correction, not independent nonlinear branch stability.

[2D solution and assessment](steadyVerification/archive/run-49926016803/) · [Full 3D solution artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50610348358/artifacts/17362685603) · [Matched timing run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50666254946) · [Timing records and hardware](steadyVerification/archive/run-50666254946/) · [Detailed development record](DETAILS.md).
