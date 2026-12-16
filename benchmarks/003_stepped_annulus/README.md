# Benchmark 003 — Steady heated stepped annulus

**Current status: independent 2D reference not yet qualified; full-volume 3D convergence pending.** This benchmark is steady state only. There are no transient events, timestep studies or turbulence-model comparisons in its active verification procedure. Earlier investigations are preserved separately in [historical studies](HISTORICAL_README.md).

## 1. Geometry and common physics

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

Developed annular velocity, no-slip walls, adiabatic duct, pressure outlet with developed tangential traction. The longer outlet is deliberately retained from the successful steady diagnostic; the original 25.4 mm geometry is a distinct, unqualified historical case. The two active formulations use identical geometry, material, equations and boundary conditions.

## 2. Stage 1 — independent axisymmetric reference

Independent Q2/Q1 finite elements on the meridional section with exact cylindrical weighting and hoop stress. The full-convection steady incompressible laminar momentum and energy equations are solved, without imposing an interior solution from 3D.

![Actual candidate meridional mesh and step refinement](steadyVerification/referenceCheckpoint/axisymmetric_mesh.png)

![Actual candidate steady velocity and temperature fields](steadyVerification/referenceCheckpoint/axisymmetric_fields.jpg)

| Mesh (r/z/corner layers) | Nodes | Peak rise K | Pressure Pa | Bulk rise K | Full gradient error | Physical gate |
|---|---:|---:|---:|---:|---:|---|
| 32/80/6 | 73,109 | 77.87014 | 4.228469 | 1.183446 | 0.8261% | FAIL: −1.184 mK minimum |
| 48/64/6 | 84,565 | 77.82242 | 4.228646 | 1.183446 | 0.8830% | PASS |
| 48/80/6 | 103,669 | 77.87451 | 4.228745 | 1.183446 | 0.8348% | PASS |

The current candidate has physical energy imbalance 0.002531%, relative mass imbalance 5.43e−15, nonlinear residual 5.52e−11, linear residual 3.61e−10, thermal residual 4.78e−10, and no outlet backflow. Minimum temperature rise is −0.0647 mK. However, independent full-field convergence is a separate requirement.

![Independently measured convergence of scalar and field quantities](steadyVerification/referenceCheckpoint/axisymmetric_convergence.png)

| Independent change | Peak rise | Pressure | Velocity field L2 | Temperature field L2 | Status |
|---|---:|---:|---:|---:|---|
| Radial 32→48, z80/c6 | 0.00561% | 0.00653% | 0.01816% | 0.06036% | PASS |
| Axial 64→80, r48/c6 | 0.06688% | 0.00236% | 0.09031% | 1.54347% | **FAIL** |
| Corner 5→6, r48/z64 | <0.000001% | <0.000001% | <0.000001% | <0.000001% | PASS |

All listed scalar changes are <1%; **the axial temperature field is not yet independently converged.** We retain the 1% criterion and refine z96→120, r48→64 and corner 5→6 around the predeclared r64/z120/c6 candidate. The gate checks actual 2D quadrature-weighted velocity and temperature differences and every scalar figure of merit, plus all final physical and residual criteria. Data: [measured assessment JSON](steadyVerification/referenceCheckpoint/axisymmetric_assessment.json), [run 49910344515](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49910344515), [prior corner data](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49789406074).

## 3. Stage 2 — full 360° mixed quadratic volume

![Actual prior coarse full-domain quadratic mesh; original shorter geometry, diagnostic only](steadyVerification/mixed_mesh.jpg)

The applicable current quadratic mesher is `normalContourSection` + `QuadraticSweepMesh` + `steppedQuadraticMesh`, using curved Q8×P2 (24-node hex) and T6×P2 (18-node prism) with mixed Q1/P1×P1 pressure. The step removes whole conforming cells at exact axial stations. The standalone helical/bisection refinement on the other research branch is for six-node swept triangles, not this stepped quadratic geometry.

After Stage 1 passes, the [reference-first workflow](../../.github/workflows/stepped-annulus-reference-first.yml) launches only complete 360° meshes (no cyclic seam faces). It includes unrestricted LU and Schur-BiCGSTAB pilots and full-assembled rotational-orbit acceleration with independent original full-system residual checks. The orbit solution is a symmetric-subspace accelerator, not a demonstration of unrestricted nonaxisymmetric stability; fine sector diagnostics from the earlier campaign do not qualify as full 3D. No final 3D mesh has been accepted. The full pilot matrix measures actual peak memory, checks positive Jacobians, physical balances, local peak, heated-wall gradient, residuals and actual full-domain field differences against the qualified 2D result. Any failed pilot is kept.

## 4. Final verification and deliverables

- [ ] Independently converge 2D scalar **and full field** metrics and all final physical gates.
- [ ] Independently converge the full-domain quadratic 3D radial, axial, angular and corner refinement paths without periodic boundary shortcuts.
- [ ] Compare final 2D/3D fields and all physical figures of merit within 1%; include actual meshes, field plots and local wall temperature.
- [ ] Record timings only after qualification, with matched hardware and documented initialization.

The 1% full-wall gradient, 0.1% energy balance, 2e−6 mass mismatch, 1 mK minimum temperature allowance, and strict algebraic/steady criteria are unchanged. The extremely small corner cells are a numerical sharp-corner idealization. Timings and final 3D figures remain withheld until qualified. [Detailed prior steady research](steadyVerification/README.md).
