# 003 — Steady heated stepped annulus, independent 2D and mixed quadratic 3D

**Historical detailed steady research; not yet qualified.** See the [active steady-only benchmark](../README.md) for the stricter independent 2D-first workflow. The 002 verified mixed-pressure formulation now runs on a full 360° volume mesh with both element families used by the wrapped pin. No transient simulation or external solver is used. The adopted comparison length is 76.2 mm (50.8 mm longer outlet); the original 25.4 mm model is retained below as a historical diagnostic. See the measured long-outlet campaign and current status at the end.

## Geometry and common physics

| Quantity | Value |
|---|---:|
| Inner / step / outer radius | 7.62 / 10.16 / 12.70 mm |
| Step begins / ends | 10.16 / 15.24 mm |
| Original length | 25.4 mm |
| Mean inlet velocity | 0.05 m/s |
| Inlet temperature | 293.15 K |
| Pin, collar and shoulder heat flux | 20,000 W/m² |
| Water density / viscosity | 1000 kg/m³ / 0.001 Pa s |
| Conductivity / heat capacity | 0.6 W/(m K) / 4180 J/(kg K) |

Developed annular inlet velocity integrated to the same mass flow, no slip, adiabatic outer duct, outlet zero prescribed pressure with fully developed tangential traction. The outlet condition is a boundary model and does not enforce a developed velocity; reversed flow is allowed by the momentum equations. The physical energy calculation retains the natural thermal outlet condition. Heat is applied on the step shoulders and all inner wetted surfaces. Both models solve the original full-convection steady laminar equations.

![Mixed quadratic volume mesh](mixed_mesh.jpg)

2D: independent Q2/Q1 meridional finite elements with exact cylindrical weighting and hoop stress. 3D: Q8×P2 and T6×P2 curved swept volume cells, Q1/P1×P1 pressure, conservative SUPG excess-temperature formulation as qualified on 002. Whole elements are removed within the collar, and compact IDs preserve section/station indices. No collapsed cells or symmetry restriction. Unit test checks analytic fluid volume, boundary topology, positive Jacobian and constant pressure prolongation.

## Solver development and measured original-length pilots

The independent Newton solve initially stalled near 68–70% of full convection. Adaptive convection continuation followed by pseudo-transient Newton recovery (mass regularizes updates only) reached a full steady residual of 3.13e−12 on the coarse mesh. Fresh direct LU on each 3D nonlinear iteration avoids the poorly conditioned cached-factor Krylov path; the coarse 3D hydraulic solution now also passes its 2e−5 update criterion.

| Original geometry | 2D r8/z12 | 3D r3/z4/θ8 |
|---|---:|---:|
| Velocity/temperature nodes | 1,837 | 3,288 |
| Elements | 432 Q2 | 368 hex24 + 128 wedge18 |
| Pressure loss (Pa) | 5.30433 | 5.02288 |
| Bulk rise (K) | 0.465742 | 0.464526 |
| Mass mismatch | 2.09e−16 | 2.09e−16 |
| Linear residual | 2.39e−13 | 1.49e−13 |
| Nonlinear criterion | 3.13e−12 (residual) | 1.88e−5 (update) |
| Minimum axial velocity at outlet nodes (m/s) | −0.02050 | −0.06571 |
| Wall gradient relative L2 error | 106.16% | 655.17% |
| Minimum temperature rise (K) | −848.55 | −301.73 |
| Recovered energy imbalance | 0.4498% | 0.3437% |
| Measured total solve time (s) | 13.28 | 142.35 |
| Thermal qualification | FAIL | FAIL |

Both coarse physical solutions exhibit outlet backflow. The temperatures are inadmissible despite small algebraic residual and good mass conservation. Comparing their fields diagnostically gives velocity L2 difference 36.85%, temperature-rise L2 difference 104.58%; **neither is a mesh-converged reference**. Run timings overlapped locally and are diagnostic only, not performance rankings.

![Actual rejected temperature and velocity fields](outlet_diagnostics.jpg)

## Separate longer outlet diagnostic

Extend the fully heated downstream annulus by 50.8 mm (total length 76.2 mm). This changes geometry and total heat input; do not substitute this result for the original 25.4-mm problem. Both measured 2D meshes remove outlet backflow and solve the complete steady momentum equation.

| Extended diagnostic | r8/z20 | r24/z40 |
|---|---:|---:|
| Nodes | 3,029 | 17,625 |
| Pressure drop Pa | 4.23935 | 4.22911 |
| Peak wall rise K | 101.702 | 77.7453 |
| Mean wall rise K | 25.1683 | 24.6453 |
| Bulk rise K | 1.183445 | 1.183446 |
| Gradient L2 error | 23.45% | 9.48% |
| Recovered energy imbalance | 0.00718% | 0.00489% |
| Minimum rise K | −0.09357 | −0.001139 |
| Outlet backflow fraction | 0 | 0 |
| Solve time s (diagnostic) | 3.58 | 67.72 |

Energy and mass pass, but peak changes by 30.8% relative to fine, gradient still fails 1% and minimum rise exceeds the 1 mK allowance. Refinement near the reentrant/convex step corners and thermal boundary layer is still essential. The longer model is a useful diagnosis of the short-outlet problem, not a silently changed benchmark.

## Independent mesh convergence and comparison

CI runs the original 2D and 3D radial, axial, and 3D azimuthal refinements. Acceptance gates: mass <2e−6, recovered wall gradient L2 <1%, physical energy imbalance <0.1%, undershoot ≤1 mK, outlet reverse-flow fraction <1e−5. Scalar differences must be ≤1% on consecutive refinement paths and between selected 2D and 3D models. A shared physical-domain comparison evaluates the independent Q2 solution at 3D quadrature points; weighted velocity and temperature-rise L2 differences must be <1%. Diagnostic extensions do not enter the original qualification. Timing comparisons require repeated isolated runs on the qualified selected meshes on the same hardware. The 3D linear solver uses fresh LU for robustness, so no reuse/AMG speed claim is made.

Reproduce:
```bash
pip install -e '.[dev,amg]'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 2 --nr 8 --nz 12 --tag _ptc
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 3 --nr 3 --nz 4 --nt 8 --tag _fresh
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 2 --nr 8 --nz 20 --outlet-extension .0508 --tag _extended
python benchmarks/003_stepped_annulus/steadyVerification/plot.py
```

Raw local JSON diagnostics are committed; field NPZ and nonlinear history are generated by the drivers and in CI artifacts. Selected reference meshes and speed comparison withheld until qualification.

## Long-outlet convergence campaign (76.2 mm adopted geometry)

The extended, fully heated downstream annulus is now the primary 003 verification case. All physical inputs remain unchanged apart from the explicitly adopted length; the old short-outlet results above are historical diagnostics. Both independent meridional Q2/Q1 and Cartesian Q8×P2/T6×P2 mixed-pressure solvers retain exactly the specified physical inlet, developed tangential outlet traction, no slip and wall heat flux. The 3D steady scalar solve uses the same conservative SUPG and physical shape Laplacian as the wrapped-pin volume solver.

### Mesh controls and nonlinear/linear solution paths

* Shared `steppedPartitions` provides independent radial and axial tanh grading, exact shoulder planes, a 10.16 mm near-step downstream partition, and optional nested corner-local geometric layers. The 3.5 grading puts additional normal resolution near all wetted radial boundaries and both shoulder planes; the long downstream region is separately graded. All meshes retain constant-z planes. The normal-contour section, quadratic sweep and mixed-volume connectivity are the same classes used by the wrapped pin. The triangle band is placed away from the sharp shoulder radius.
* Continue full steady momentum and energy with the original mass, temperature and physical gradient gates. 2D interpolated prior fields are **initial guesses only**; 2D converges the independent Newton residual and 3D converges the original nonlinear FE map. No prescribed interior solution.
* Full-360 assembly with a rotational orbit linear accelerator checks the full unconstrained-row residual of the lifted field. At finer resolution the identical 3D elements can instead assemble a single cyclic sector and identify the seam DOFs with the exact rotation, checking all periodic projected equations. This is only applicable to the symmetric branch of this benchmark, **not a substitute for an unrestricted wrapped-pin solve**. A full-volume/sector equivalence check is required; an unrestricted full LU case is also included. Full-volume Schur-GMRES/ILU is being evaluated as a wrapped-pin-relevant solver but is not yet the qualified path.
* Physical wall-gradient calculation still includes all surfaces. A second metric avoids the 100 µm neighborhood of the two reentrant shoulder edges, exclusively to quantify the localized sharp-corner error. It does not replace the 1% full-wall requirement.

### Local measured convergence checkpoint

| 2D biased mesh | Peak rise K | Pressure Pa | Bulk rise K | Full wall gradient error % | Minimum rise K |
|---|---:|---:|---:|---:|---:|
| r32/z40 | 76.33704 | 4.226175 | 1.18344618 | 3.7956 | −0.004538 |
| r48/z40 | 76.33104 | 4.226509 | 1.18344620 | 3.8341 | −0.006084 |
| r48/z64 | 77.82226 | 4.228586 | 1.18344622 | 3.4996 | −0.000376 |
| r48/z64, three corner layers | 77.82242 | 4.228645 | 1.18344622 | 1.7383 | −0.000376 |

The radial peak change is 0.0079%; axial peak change remains 1.92% relative to the finer mesh. The corner-local refinement reduced full gradient error by approximately half with negligible effect on peak and bulk temperature. The three-layer minimum spacing is 12.25 nm; this is a mathematical sharp-corner refinement, not a physical continuum length recommendation. The 100 µm corner neighborhood comprises 0.647% of heated area yet contributes 98.93% of squared gradient error; away from the corner the gradient L2 error is 0.181%. Full-wall 1% criterion remains failed.

| 3D 8/12/8, grading 2.5 | full 360 orbit | cyclic sector |
|---|---:|---:|
| Actual nodes | 27,584 | 5,681 |
| Elements | 4,464 | 558 |
| Pressure drop Pa | 4.22218074 | 4.22217900 |
| Peak wall rise K | 126.564123 | 126.564347 |
| Bulk rise K | 1.182959594 | 1.182959594 |
| Linear momentum residual max | 3.58e−14 (full) | 3.18e−14 (periodic) |
| Total solve s (overlapping local jobs) | 74.83 | 24.44 |
| Physical gates | FAIL | FAIL |

Same-discretization full-domain/sector equivalence passes (peak difference 0.00018%, pressure difference 0.000041%). Their coarse temperatures are inadmissible; this is verification of the algebraic cyclic reduction only, not of thermal accuracy. The unrestricted Schur pilot was interrupted after excessive iterations; a 105,824-node full assembly orbit pilot exceeded local memory. The sector reduces this benchmark's memory without altering the 3D element formulation; general nonaxisymmetric performance remains unverified.

The convergence matrix independently varies radial, axial and circumferential resolution and corner-local layer count. The final qualification requires both physical gates and all independent scalar differences ≤1%, matched 2D/3D scalar quantities and quadrature-weighted field errors <1%. Only qualified meshes may be used in an isolated timing comparison. See `results/LONG_ASSESSMENT.md` and the long-outlet convergence workflow. Results remain **unqualified** until these checks pass.

Reproduce the adopted case:
```bash
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 2 --nr 24 --nz 40 --outlet-extension .0508 --tag _seed
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 2 --nr 48 --nz 64 --radial-stretch 3.5 --axial-stretch 3.5 --downstream-split .01016 --corner-layers 3 --initial benchmarks/003_stepped_annulus/steadyVerification/results/2d_r24_z40_t8_seed.npz --tag _corner3
python benchmarks/003_stepped_annulus/steadyVerification/run.py --dim 3 --nr 24 --nz 40 --nt 12 --method sector --radial-stretch 3.5 --axial-stretch 3.5 --downstream-split .01016 --initial benchmarks/003_stepped_annulus/steadyVerification/results/2d_r24_z40_t8_seed.npz --tag _biased_sector
python benchmarks/003_stepped_annulus/steadyVerification/assessLong.py
```

### Updated measured refinement results

| Mesh | Actual nodes | Peak rise K | Pressure drop Pa | Bulk rise K | Full wall gradient error % | Minimum rise K | Physical gates |
|---|---:|---:|---:|---:|---:|---:|---|
| 2D r64/z64 (CI) | 90,881 | 77.82167 | 4.228638 | 1.18344623 | 3.5405 | −0.000478 | FAIL |
| 2D r48/z64, corner5 | 81,727 | 77.82242 | 4.228645 | 1.18344622 | 1.1039 | −0.000376 | FAIL |
| 2D r48/z64, corner6 | 84,565 | 77.82242 | 4.228646 | 1.18344622 | 0.8830 | −0.000376 | PASS |
| 3D cyclic r16/z24/θ8 | 21,917 | 75.03907 | 4.242686 | 1.18295996 | 4.3323 | −0.045217 | FAIL |
| 3D cyclic r24/z40/θ16 | 54,085 | 76.40198 | 4.225805 | 1.18341508 | 3.7829 | −0.018332 | FAIL |

The CI r64/z64 result and local r48/z64 base result differ by 0.00076% in peak temperature and 0.00124% in pressure drop. The 2D corner6 physical gate passes on all wetted surfaces; the 0.191 nm minimum radial spacing is well below a meaningful physical continuum length, and is not a mesh recommendation for actual rounded geometry. This result still needs independent axial convergence. The 3D r24/z40/θ16 run has 5,180 hex24 and 200 wedge18 cells and 10,946 pressure nodes, minimum scaled Jacobian 0.0988, zero outlet backflow, mass error 3.85e−13, heat imbalance 0.00275%, and away-from-corner gradient error 0.2396%. Its pressure and bulk rise agree with the corner6 2D case to 0.067% and 0.0027%; its peak differs by 1.825% (relative to 2D). No accepted 3D mesh yet.

The reduced 3D system uses the same reusable sparse-system implementation as the general volume solver: factorization reused for 12 of 13 momentum solves, 60 Krylov iterations total, strict maximum projected residual 5.69e−13 and thermal residual 7.69e−13. Hydraulic and thermal times were 103.98 s and 5.22 s (co-running local workloads). These are measured solve times, not an isolated speed benchmark. A separate unrestricted full-volume LU solve on the coarse 4/6/8 grid, initialized with the full orbit field, independently converged in one iteration. Both coarse thermal fields fail; this tests algebraic equivalence alone.

![Convergence and physical checks](results/long_convergence.png)

![Independent 2D and 3D field slices](results/long_field_comparison.jpg)

See [numeric convergence assessment](results/LONG_ASSESSMENT.md) and the [running CI campaign](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49789406074) for the independent refinement and field-comparison gates. The next workflow dispatch also includes six-corner-layer grids and cached linear solves; these changes do not restart the in-progress campaign. Final mesh designation and qualified solver timing comparison remain withheld.

The volume-weighted diagnostic on the two latest local fields gives 0.4622% velocity L2 and 7.4978% temperature-rise L2 difference (0.00442% excluded quadrature volume from the curved-versus-exact domain mismatch). Thus the velocity field passes the comparison tolerance, but the temperature field does not. This is a stronger check than bulk energy agreement alone.

CI also completed the independent r48/z80 baseline grid (85,249 nodes): peak rise 77.87441 K, pressure drop 4.228686 Pa, full wall gradient error 3.30249%, minimum rise −0.00006466 K. Relative to r48/z64 without corner layers, axial peak changes 0.0670%, mean wall rise changes 0.229%, and all other scalar changes are below 0.01%; the base axial refinement passes the scalar convergence criterion. Six corner layers still need the matching axial check.

![Independent mesh grading and downstream step detail](results/long_mesh_grading.jpg)

The displayed Q2 plotting subdivisions are not additional solved triangular elements.


## Completed long-outlet campaign and final refinement candidate

[Run 49789406074](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49789406074) completed all 19 numerical refinement jobs, but its verification gate correctly failed. The [exact assessment excerpt](archive/run-49789406074/LONG_ASSESSMENT.md) preserves the actual results, historical failed intervals and artifact metadata.

The finest measured 3D cyclic grid (r48/z64/θ16/corner3, 191,026 nodes) converged momentum and energy, with maximum strict momentum residual 3.24e−12, scalar residual 1.34e−11, zero backflow, mass mismatch 5.69e−13 and heat imbalance 0.00319%. Peak rise 77.84522 K, pressure drop 4.22908 Pa and bulk rise 1.183415 K. The cross-family comparison against r48/z64 2D corner5 gives 0.03298% velocity L2, 0.06408% temperature L2 and 0.02928% peak difference. **Not qualified**: the 3D full-wall gradient error is 1.7385% and the 2D corner5 error is 1.1039%, both exceeding 1%. Approximately 98.93% of the squared gradient error is concentrated in the 100 µm sharp-corner neighborhood (0.6464% of area), which remains included in the physical gate.

The next campaign targets six corner layers, matching the earlier measured 2D corner6 physical pass. Candidate selected grids are r48/z80/corner6 (2D) and r48/z80/θ16/corner6 (3D cyclic). Independent axial, radial, angular and corner paths are explicitly checked against or leading to those candidates. The same-discretization full orbit/sector and unrestricted/orbit coarse checks remain mandatory. The old failed coarse intervals remain visible but cannot permanently veto a successful subsequent finer independent interval; the same 1% threshold applies to every final path. The gate now explicitly requires successful strict algebraic/steady solves on final paths and both selected physical gates; it cannot qualify a fallback diagnostic field. All domain geometry, thermal BCs, material, temperature undershoot and full-wall gradient thresholds are unchanged. Sharp-corner layers are a mathematical idealization at nanometre scale, **not a recommended physical manufacturing mesh**. Cyclic restriction still cannot establish that no nonaxisymmetric steady branch exists. No timing comparison until qualification.

The earlier scientific test subset passed; the general CI at 51bd2c4 reported 222 passed, 6 failed, 4 skipped (four benchmark CLI/configuration tests and two unrelated mesh API mismatch tests). This targeted run repeats the specific stepped geometry, mixed sweep, steady scalar and rotational reducer tests; it does not claim the entire repository test suite passes.

## Reference-first checkpoint

The actual run 49910344515 completed the 2D r48/z80/c6 candidate, passing every physical criterion. Independent quadrature comparison of the saved fields, however, measures 1.54347% axial temperature-field difference. The active benchmark now retains the 1% field gate and performs additional axial, radial and corner refinement before launching full 360° meshes. See [checkpoint data and figures](referenceCheckpoint/axisymmetric_assessment.json) and [active README](../README.md). Fine cyclic sector corner-six attempts failed the strict internal reduced-LU residual; they do not constitute full-volume verification. Equilibrated direct LU and defect correction are added to the orbit accelerator without changing its original full-system residual acceptance criterion.


## 2026-12-16: fine-axisymmetric timeout and recovery campaign

[Run 49912268154](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49912268154) passed targeted tests but all four axisymmetric jobs reached the configured 45-minute limit during nonlinear continuation/recovery. No final NPZ or JSON was produced; the assessment correctly failed because artifacts were missing, and full-volume jobs were skipped. The last logged scaled original steady momentum residuals were:

| Mesh | Recovery iteration | Residual | Observation |
|---|---:|---:|---|
| r64/z96/c6 | 40 | 1.94506e−6 | timeout |
| r48/z120/c6 | 40 | 8.34450e−6 | fraction 0.995 had converged to 3.32906e−11, but full problem did not |
| r64/z120/c6 | 20 | 9.62536e−7 | timeout |
| r64/z120/c5 | 60 | 9.68692e−6 | fraction 0.995 had converged to 2.00969e−11, but full problem did not |

These are unqualified intermediate solver iterates, not final results. The next run uses the same meshes, boundary data, governing equations and exact original steady residual and physical criteria. Direct sparse Newton/energy solves now use row/column equilibration and iterative defect correction (shared with the rotational accelerator), which targets conditioning across the highly graded sharp-corner mesh. Backtracking diagnostics distinguish linear-gate and nonlinear line-search failure. A supplied initializer bypasses the unnecessary Stokes factorization but preserves the Stokes-based residual normalization. Smaller continuation increments are permitted, with no change to the final full-advection residual criterion; an explicit final unscaled-equation check remains mandatory. A 150-minute job allowance, memory/timing logs, and atomic, explicitly unqualified momentum restart NPZs protect against losing all work at timeout. A restart has no solved temperature and cannot be used as a verified benchmark result. The local small steady cold/warm-start regression and the original-equation sparse scaling regression executed successfully; the fine-grid behavior is not yet known. No geometry, physics, or qualification gates have been relaxed.


## 2026-12-16: independently qualified axisymmetric reference

[Run 49926016803](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803), at solver commit `042858302a7385d1f04aeb1f0ee1006e9708e0ed`, completed the four independently refined steady Q2/Q1 reference solves and its [axisymmetric qualification gate](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/job/153942125925). The actual assessment returns `axisymmetricQualified: true`. This qualifies **the 2D reference only**, not the 3D model or the final benchmark pair.

| Independent grid | Nodes | Peak heated-wall rise (K) | Pressure drop (Pa) | Full heated-wall gradient error | Physical gates |
|---|---:|---:|---:|---:|---|
| r48/z120/c6 | 151,429 | 78.062382 | 4.22879719 | 0.765069% | pass |
| r64/z96/c6 | 158,965 | 77.959080 | 4.22880888 | 0.810875% | pass |
| r64/z120/c5 | 191,615 | 78.063196 | 4.22882708 | 0.965679% | pass |
| **r64/z120/c6** | **196,069** | **78.063196** | **4.22882710** | **0.770531%** | **pass** |

| Independent refinement to selected grid | Maximum scalar change | Volume-weighted velocity L2 change | Volume-weighted temperature-rise L2 change | Gate (<1% each) |
|---|---:|---:|---:|---|
| radial r48→64 | 0.00104318% | 0.00545260% | 0.01452015% | pass |
| axial z96→120 | 0.13337351% | 0.02697383% | 0.74365714% | pass |
| corner c5→6 | 0.000000447% | 0.000000303% | 0.000000432% | pass |

Selected reference: 48,720 cells, 49,315 pressure nodes; bulk rise 1.183446231 K; heated-wall mean rise 24.68920059 K; full-wall gradient L2 0.770531% (corner included); energy imbalance 0.00156242%; relative mass error 1.8806e−15; minimum rise −2.51432e−6 K; zero outlet backflow. Final nonlinear update 4.71440e−11, linear momentum residual 7.51658e−10 and energy algebraic residual 4.63950e−10. The equilibrated direct solver completes the selected warm-start solve in 179.21 s; its axial predecessor required 6,737.46 s. These are observed CI durations, **not** a controlled timing comparison. The earlier failed 1.54347% axial field interval is retained above; the newer independent axial interval passes the unchanged gate.

Archived, byte-for-byte CI outputs:

- [Selected 2D field NPZ](archive/run-49926016803/2d_r64_z120_t8_2d-r64-z120-c6.npz) (SHA-256 `0bfe62798acbeb07ff4ed92b594ada0f8a547482456c7658f67e886a0c95f470`) and [selected diagnostics JSON](archive/run-49926016803/2d_r64_z120_t8_2d-r64-z120-c6.json).
- [Full independent reference assessment JSON](archive/run-49926016803/axisymmetric_assessment.json), [geometry](archive/run-49926016803/steady_geometry.png), [actual mesh](archive/run-49926016803/axisymmetric_mesh.png), [mesh convergence](archive/run-49926016803/axisymmetric_convergence.png), and [reference fields](archive/run-49926016803/axisymmetric_fields.png).
- Original Actions artifacts: [selected solved reference](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17056219242) and [assessment](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17067555397), both currently expiring 2027-03-16. The NPZ in this archive is the **solved** momentum-and-temperature result, not the unqualified restart.

The gate released the six full-domain pilot jobs. At this checkpoint the unrestricted coarse LU r4/z6/θ8 pilot finished with a tight linear residual (3.57e−13) but grossly nonphysical temperature extrema (peak 35,851 K rise, minimum −27,056 K) and failed gradient, energy, temperature minimum and backflow gates; it **does not qualify**. The unrestricted r8/z12/θ8 Schur-BiCGSTAB pilot failed the true momentum residual gate (relative iterative residual approximately 1.80e4 near termination). The remaining full-volume orbit pilots are queued or in progress; no full 360° mesh is yet qualified, and no final 3D or solver timing comparison is asserted. No additional competing solve was launched while the existing jobs were running. The primary README remains reserved for the verified benchmark pair.


## 2026-12-16: full-volume pilot campaign completed; scalar residual correction

The full-domain jobs in [run 49926016803](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803) completed. The independently qualified 2D result above remains unchanged. All full-volume meshes were actually assembled, not cyclic sectors. None qualified.

| Full 360° pilot | Nodes | Original full momentum linear residual (maximum) | Original scalar residual | Peak RSS | Outcome |
|---|---:|---:|---:|---:|---|
| r8/z12/θ8/c3 orbit | 47,288 | 3.523e−13 | 1.179e−10 | 2.22 GiB | solved, physical gate failed |
| r16/z24/θ8/c6 orbit | 183,248 | 5.580e−11 | 1.2294e−9 | 7.91 GiB | scalar residual failure |
| r16/z24/θ12/c6 orbit | 274,872 | 5.676e−11 | 1.7480e−9 | 11.70 GiB | scalar residual failure |
| r24/z40/θ8/c6 orbit | 377,232 | 6.073e−11 | 2.2602e−9 | 14.96 GiB | scalar residual failure |

The solved r8/z12/θ8/c3 pilot had 2.248% full-wall gradient error, 0.3208% heat imbalance, minimum temperature rise −443.2 K, velocity-field L2 difference 3.973%, temperature-field L2 difference 168.0% versus the qualified axisymmetric reference. Tight algebraic residual does not establish physical convergence. Its coarse unrestricted Schur run failed the original momentum linear gate, and the still coarser unrestricted LU result failed physical checks. The fine corner-six volume failures occurred **after** the hydraulic solver returned converged; they were not OOM kills or timeouts, and the original scalar acceptance limit is 1e−9. The largest actual runner reported 15 GiB RAM plus 3 GiB swap; at 14.96 GiB measured RSS it is close to the physical-memory limit. Larger independent angular/fine grids will likely require memory reductions or a larger runner, but no memory failure is inferred from this run.

Actual [pilot JSON diagnostics and progress CSVs](archive/run-49926016803/full-pilots/) are archived. Original artifact IDs: r4/z6 LU [17066846942](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17066846942), r8/z12 Schur [17066447542](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17066447542), r8/z12 orbit [17065104875](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17065104875), r16/z24/θ8 [17068001027](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17068001027), r16/z24/θ12 [17067742332](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17067742332), r24/z40/θ8 [17067909810](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49926016803/artifacts/17067909810). The last three have no solved temperature field.

Next campaign: reuse the permanently archived qualified 2D NPZ directly, rather than needlessly rerun the reference. An orbit solution is only a symmetric-subspace initializer; when the full scalar residual exceeds its original gate, solve the residual correction with right-diagonally-preconditioned GMRES on the unrestricted original free rows, with a bounded Krylov basis and explicit recomputation of the true original residual after every accepted update. The gate is unchanged and will reject a nonconverged correction. The diagnostic reports before/after and accepted correction counts. The new unit regression intentionally uses nonidentical orbit rows and requires a genuinely unrestricted scalar answer to the unchanged tolerance. The momentum accelerator is still **not** unrestricted; a separate same-grid unrestricted LU warm-start pilot checks the full solver and remains unqualified until all physical and convergence requirements pass. A 3D momentum-only restart is now persisted before thermal assembly to avoid losing expensive hydraulic work. It has no temperature and must never be used as a verified result.

The continuation matrix includes independent radial, axial and corner paths to r24/z40/θ8/c6 and angular variation on the smaller r16/z24 grid, pending physical success and memory evidence. An independent angular check on the selected final mesh is still mandatory. The primary report remains verified-only; no timing comparison or full-domain qualification is asserted.


## 2026-12-19: full-domain angular-40 cold-cell refinement checkpoint

[Run 50536235556](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50536235556), commit `7fa47d9fae0bf3838b79dfaeae8c66ab3a4e2e38`, solved the actual full 360° r18/z62/θ40/c6 mesh (2,215,600 nodes, 366,600 elements), using the current disk-backed original full-row momentum assembly and bounded conservative SUPG thermal assembly. The measured original momentum residual was 2.12045e−11; full unrestricted scalar defect correction reduced 2.00823e−9 to 6.63805e−10. The nonlinear update was 1.86960e−5. Peak sampled process RSS was 15,030,382,592 bytes, including mapped file pages.

| Quantity | Measured pilot |
|---|---:|
| Peak heated-wall rise (K) | 77.971633 |
| Pressure drop (Pa) | 4.228993 |
| Bulk rise (K) | 1.183445 |
| Full-wall gradient L2 error | 0.970759% |
| Physical energy error | 0.00329825% |
| Mass error | 2.41566e−9 |
| Outlet backflow | 0 |
| Minimum rise (K) | **−0.0010486501** |
| Velocity / temperature L2 difference vs qualified z120 2D | 0.090805% / 0.854560% |
| Velocity / temperature L2 difference vs finer z136 2D diagnostic | 0.090408% / 0.806332% |

The candidate **fails** the unchanged 1 mK undershoot gate; all other physical gates and the cross-family global field limits pass. This is not a mesh-qualified 3D result. The solved artifact was downloaded and examined directly: 40 nodes (one angular orbit) violate the minimum gate, at r=10.85291843 mm and z=10.88455841 mm. The deepest rise is −1.048650 mK. The adjacent radial edges are approximately 10.68618732 and 11.01964954 mm; the existing minimum location is an edge in the radial partition. No clipping, gate relaxation, or temperature substitution is used.

Next: strictly bisect both adjoining radial intervals, preserving **every** old radial edge and the complete existing axial, angular, and corner grid. The added edges are approximately 10.769553 and 10.936284 mm. The target mesh independently solves the original momentum and thermal equations; the archived prior full nodal field is solely a warm initializer and the target boundary values are reapplied. This is a local radial refinement path, not a complete independent global-radial or all-direction convergence certification. Independent axial, angular and corner checks and an unrestricted solver check remain outstanding. The original 640 MiB runner headroom guard is retained. Local partition-generation checks against the actual saved artifact passed to 1e−14 m, with identical axial partition and no removed radial edges.

[Actual diagnostics, comparison JSON and sampled memory log](archive/run-50536235556/) are archived; original solved and restart NPZs and figures are available from [artifact 17329952916](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50536235556/artifacts/17329952916). Solved NPZ SHA-256: `65357262e61cdfdfb4fe927bb1add7d1ae963dc5df2ccf36cd412321364e6c66`. The primary README remains restricted to verified results, with the full 3D comparison withheld.


### Nested radial attempt: initial-guess incompatibility (December 19)

[Run 50550792612](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50550792612) built the intended 2,316,640-node, 383,400-element full-volume mesh (50 radial cells, 210 axial cells, θ40; fingerprint `ff8106bc36e22a61c44b9c890d6edb7d59b4ec057ef689728aeaeed546e80d5a`) and completed original full CSR assembly/projection. The first momentum solve was correctly rejected by the full original-row residual gate: 1.195e−5. No converged hydraulic or thermal NPZ exists in this artifact. Sampled peak RSS was 15,871,729,664 bytes, including mapped file pages; the memory guard did not terminate the process.

The previous warm transfer used independent nearest-node queries for each Cartesian target node. At newly bisected radial cells, equally distant source nodes can lead to inconsistent choices on different angular copies, making the initial advector nonrotational. A direct local reproduction using the actual previously solved 2,215,600-node NPZ and 180 new quarter-point orbits (7,200 nodes) across the collar yielded maximum within-orbit spreads of 0.005468 m/s radial velocity, 4.77e−7 m/s circumferential velocity, 0.016546 m/s axial velocity and 0.690176 Pa pressure. This is a demonstrated initializer defect and explains why a symmetry-restricted linear solve may be incompatible with the unrestricted rows; it does not yet prove that no other numerical issue exists.

Replace that transfer for nested radial refinement with linear interpolation of the old cylindrical velocity components and pressure along the unchanged axial/azimuthal phase lines on one representative per target orbit, then rotate those values to all original Cartesian nodes. The same actual-source quarter-point regression reduced spreads to 1.39e−17, 8.67e−18, 0 m/s and 0 Pa respectively. An identity-transfer check on all 2,215,600 source nodes reproduced velocity to 3.16e−16 m/s and pressure exactly. A synthetic regression also reproduced prescribed linear radial profiles. Only the starting guess is changed; all target equations, boundary values, full momentum residual and physical gates remain unchanged. Rerun the exact nested mesh, not a different physical case.

[Failed run JSON, actual solver log, progress CSV, and sampled memory log](archive/run-50550792612/) are archived; original [artifact 17335998172](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50550792612/artifacts/17335998172). No final 3D qualification or timing claim.


### Nested radial solve and conservative scalar diagnostic (December 19)

[Run 50556492958](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50556492958) solved the strictly nested 2,316,640-node / 383,400-element full volume with the orbit-consistent starting field. Six momentum iterations reached nonlinear update 1.16932e−5 and maximum original full-row linear residual 2.42858e−11. Unrestricted full scalar defect correction reduced the original SUPG residual from 2.00988e−9 to 6.66442e−10.

| Metric | Original full-volume nested refinement |
|---|---:|
| Pressure drop | 4.22894158 Pa |
| Peak pin/wall rise | 77.97415745 K |
| Bulk rise | 1.18344548 K |
| Mean wall rise | 24.69443244 K |
| Full heated-wall gradient relative L2 | 0.970794% |
| Heat imbalance | 0.00329826% |
| Mass imbalance | 2.13645e−8 (fraction) |
| Minimum rise | −1.208462 mK (**fails unchanged gate**) |
| Volume-weighted velocity / temperature L2 vs qualified 2D | 0.089863% / 0.853660% |
| Volume-weighted velocity / temperature L2 vs z136 diagnostic | 0.089482% / 0.805500% |

Actual NPZ inspection locates the new minimum at radius 10.686187323 mm and z=10.479610509 mm, not the previous refined edge. Exactly 40 nodes lie below −1 mK; 12,160 below −0.1 mK. Local refinement therefore worsened the minimum rather than establishing monotonic convergence. All other physical gates pass. Peak sampled RSS 15,924,539,392 bytes includes mapped pages; disk-backed full momentum CSR was 18,193,203,028 bytes. Actual solve time 5146.28 s (4797.04 s hydraulics), elapsed 5390.89 s. These are historical diagnostic times, not matched benchmark timings.

[Actual result JSON, comparisons, progress and logs](archive/run-50556492958/) retained. Original complete [artifact 17341220710](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50556492958/artifacts/17341220710), solved NPZ SHA-256 `ec3fe2a8675d57ee21e47d9d1f955da9655a2919ff5538a297d26618c1337eb3`, downloaded artifact ZIP SHA-256 `28aa5d4c4d91f2d91ed3947e52035bc873bf47a7ffa2c4c375cdda6e5c0b0117`.

**Next diagnostic:** hold the actual full-volume hydraulic field and exact mesh fingerprint fixed. Start from the original conservative quadratic SUPG FE matrix and test localized conservative algebraic diffusion on actual assembled rows: activate nodes below −0.1 mK (ten times stricter than the unchanged physical gate), cancel positive off-diagonal entries of activated rows with equal/opposite pair fluxes, and iteratively grow the active support while solving the complete modified FE equations. Symmetric support preserves orbit acceleration; all full modified rows still undergo the original residual test. No clipping or substitution of graph transport for the FE operator; record the untouched SUPG residual separately, net correction, absolute correction row flux, fixed-row correction, maximum temperature change and each active-set pass. The added term vanishes on spatially constant fields and conserves the global equation including fixed-row reactions; this is **not yet proof** of consistency under mesh refinement. A maximum of eight diagnostic passes is permitted; if the bound is not achieved it is reported, not forced. Both small local regression checks passed (conservation, original/modified residual distinction, admissible state unchanged); the full 3D test is pending.

Even a successful replay is explicitly diagnostic-only. It cannot qualify a 3D mesh, alter the physical gates, or substitute for independent directional refinements, verification of the correction magnitude under refinement, and an unrestricted full solver check. Geometry, heat input and the main README are unchanged.


### Full-domain conservative local diffusion replay: physical pass, not mesh qualification (December 19)

[Run 50567690295](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50567690295) tested the assembled 2,316,640-node, 383,400-element mesh with the archived original hydraulic field (identical fingerprint). Four scalar solves included three active-set correction passes. The correction achieved the stricter −0.1 mK activation target without clipping temperatures. Every physical gate now passes on this **replay** only.

| Quantity | Original SUPG | Local diffusion replay |
|---|---:|---:|
| Minimum rise (mK) | −1.208462 | −0.092185 |
| Peak wall rise (K) | 77.974157 | 77.971562 |
| Wall mean rise (K) | 24.694432 | 24.691518 |
| Bulk rise (K) | 1.183445479 | 1.183445481 |
| Full wall gradient error (%) | 0.970794 | 0.970796 |
| Physical energy imbalance (%) | 0.00329826 | 0.00329845 |
| Mass imbalance (fraction) | 2.13645e−8 | 2.13645e−8 |
| Strict full scalar equation residual (own operator) | 6.66442e−10 | 6.76680e−10 |
| Temperature field L2 vs qualified 2D (%) | 0.853660 | 0.854578 |

The original SUPG residual of the modified field is 0.00293020, not 6.77e−10: the latter is the residual of the **modified full FE equations**. Maximum change from original temperature is 0.0404462 K. Active nodes increased 12,160 → 12,520 → 12,720 (0.549% of the complete node set); minimum rise improved −0.222355 → −0.117281 → −0.092185 mK. The correction's signed row-source sum is −1.69e−15 W, absolute row-source sum 0.241308 W (0.301% of imposed heat), fixed-row sum zero. The full modified energy balance remains unchanged to practical precision. The directly downloaded NPZ has no node below either −1 mK or −0.1 mK; observed minimum at r=9.63381268 mm and z=4.10664865 mm. This is evidence that localized conservative scalar diffusion can suppress the nonphysical pocket without material change to the thermal result, **not proof of convergence or a qualified solver formulation**.

The scalar runtime was 245.11 s, replay elapsed 405.64 s, peak sampled RSS 15,886,041,088 bytes including mapped pages. These timings omit independent hydraulics and are not benchmark timings. [Archived actual logs/JSON](archive/run-50567690295/); original [artifact 17342690389](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50567690295/artifacts/17342690389); solved NPZ SHA-256 `05f8db5c1cf7eb5aa21e7f47bd3e5370333e9e67d7073d9235ef07d24c652f62`; artifact ZIP SHA-256 `3dae88a37b4b5f32415b4db58ec9e4624a6b76f539ca23d584426f2e3717b849`. Targeted tests passed; the repository-wide tests job still has six pre-existing failures in benchmark configuration, cooling-reference mesh settings and targeted mesh settings (also failing on the parent). These are not evidence of a new local diffusion failure. No unrelated benchmark changes made.

### Next independent full-volume convergence matrix

Enable the experimental scalar formulation on ordinary full-volume solves, not just frozen-field replay. Reject a failed active-set target and retain all original physical and algebraic gates. Every matrix job independently solves hydraulics and the full original-plus-conservative-correction scalar equations; no sector assembly, no transient or altered physical case. Two exact-mesh archived fields serve solely as initial guesses; other directions initialize from the qualified independent 2D solution. No existing result is substituted for a target solution.

| Path | Base nr/nz/θ/corner layers | Actual radial/axial cells | Change from candidate |
|---|---|---|---|
| Candidate | 18/62/40/6 | 50/210 | exact replay mesh |
| Global radial | 16/62/40/6 | 44/210 | radial partition only, no local pocket insertions |
| Local radial | 18/62/40/6 | 48/210 | remove last two nested radial edges only |
| Axial | 18/54/40/6 | 50/186 | axial partition only |
| Angular | 18/62/36/6 | 50/210 | angle only |
| Corner | 18/62/40/7 | 52/214 | strictly nested corner-only refinement |

Direct partition-generation preflight confirmed identical axial edges for both radial paths, identical radial edges for axial path, and all candidate edges retained by the corner refinement. Corner minimum radial/axial spacings become 0.236/0.143 nm; these artificial continuum scales are a **numerical diagnostic**, not a manufacturable recommendation, and may reach conditioning or runner limits. All jobs retain the same 640 MiB memory reserve and 150-minute timeout. Compare actual fields at physical quadrature points, scalar metrics and correction magnitude across directions; require the existing independent convergence gates and full unrestricted solver check before writing a final comparison. The new method's scalar residual is consistently measured against its own modified equations and the unchanged SUPG residual always separately reported. Primary README remains verified-only.


### First independent full-volume directional interval (December 19)

Two matrix jobs in [run 50572982097](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097) completed with independent hydraulic and modified scalar solves, full original momentum rows and full corrected FE scalar rows. Both pass every original physical gate. Neither is yet a mesh-qualified final benchmark; the four remaining directions and unrestricted momentum verification are outstanding.

| Quantity | Local radial coarser (48 radial cells) | Candidate (50 radial cells) |
|---|---:|---:|
| Nodes / elements | 2,215,600 / 366,600 | 2,316,640 / 383,400 |
| Strict momentum relative residual | 2.12045e−11 | 2.23957e−11 |
| Nonlinear update | 1.86960e−5 | 1.16932e−5 |
| Strict modified scalar residual | 6.44826e−10 | 6.72533e−10 |
| Pressure drop (Pa) | 4.22899317 | 4.22894158 |
| Peak wall rise (K) | 77.9670870 | 77.9715617 |
| Mean wall rise (K) | 24.6895162 | 24.6915181 |
| Bulk rise (K) | 1.18344545 | 1.18344548 |
| Full wall gradient error (%) | 0.970719 | 0.970796 |
| Minimum rise (mK) | −0.092185 | −0.092185 |
| Physical heat imbalance (%) | 0.00329863 | 0.00329845 |
| Physical mass imbalance (fraction) | 2.41566e−9 | 2.13645e−8 |
| Temperature-field L2 vs 2D (%) | 0.857614 | 0.854578 |
| Absolute correction row sum (W) | 0.443694 | 0.241308 |

The local-partition refinement reduces the absolute correction row source by 45.6%; the maximum temperature change relative to original SUPG remains about 0.04045 K on either mesh. All scalar differences (peak, mean and bulk rise, pressure, RMS velocity, flow, area, heat input) are below 0.009%. These are direct same-geometry, same-scheme differences.

New reusable `annulusFieldComparison.py` evaluates actual full-360° FE fields in physical space. It inverts the curved Q8 section map using the radial homothety and the exact quadratic unit arc; split T6 cells are individually Newton-inverted, checked against actual section coordinates. The axial shape is P2. No angular orbit averaging, graph smoothing or nodal-nearest comparison. All accepted inverse-map residuals are checked and an unlocated point inside the target physical domain fails. Actual saved Q8 and T6 interpolations were independently cross-checked on 2,000 sampled elements each, maximum component error 7.56e−12 and 2.49e−13 respectively.

Actual downloaded NPZs give:

| Quadrature mesh / order | Velocity L2 difference (%) | Temperature L2 difference (%) |
|---|---:|---:|
| Candidate / 3 | 0.0096648 | 0.0202685 |
| Coarser / 3 | 0.0086180 | 0.0199166 |
| Candidate / 4 | 0.0096648 | 0.0202685 |
| Coarser / 4 | 0.0099308 | 0.0203580 |

The triangular transverse integration retains the original degree-five rule for both orders. Integrated common volume 2.39903392166e−5 m³, zero excluded quadrature volume in all four evaluations. Largest sampled temperature difference 0.02031 K and velocity difference 0.0002314 m/s; these are quadrature samples, not a proof of pointwise maxima. Raw [direct comparison JSON](archive/run-50572982097/direct-local-radial-comparison.json), [actual diagnostics and logs](archive/run-50572982097/). This is one successful local radial interval, not global radial, axial, angular or corner certification. Full wall gradient physical errors are reported independently; a pointwise wall-gradient comparison and unrestricted full-momentum check remain outstanding. The primary README remains verified-only.

Original artifacts: [candidate 17344983691](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17344983691), SHA-256 of solved NPZ `74f8cb3b1eed4192f136d1ac026d3ee1a256898b68645ac96676ce54940965af`; [local radial 17344783608](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17344783608), solved NPZ SHA-256 `cb3023b49e0a1afcf34dab0c9668b1a6a3075e9c5ede8e662ee0f31c36709e34`. Measured elapsed times 1439.10 s and 1408.28 s are warm-start, co-running diagnostics, not a controlled solver timing comparison. No extra competing jobs were launched while the remaining directions are running.


### Independent axial refinement and direct heated-wall traces (December 19)

[Run 50572982097 axial job](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/job/156048963208) completed the full 2,046,240-node / 338,440-element 50 radial × 186 axial × θ40 geometry. The solve used the independently solved 2D initial field, not the candidate solution; nine hydraulic iterations reached original-row relative residual 2.84102e−11 and nonlinear update 1.65221e−5; modified scalar residual 5.56350e−10. All original physical gates passed (gradient error 0.975952%, heat imbalance 0.00375124%, mass mismatch 2.37e−13, minimum rise −0.06327 mK). Peak rise 78.058531 K, mean wall rise 24.691384 K, bulk rise 1.183445419 K, pressure loss 4.228784 Pa. The measured peak RSS was 16,013,574,144 B including mapped pages, total elapsed 6124.34 s. Actual [artifact 17348375513](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17348375513), solved NPZ SHA-256 `e1b49fd30fce4db4f3e522405d7738a973ca0af6252d377ba59cc1d8c95eec4b`.

Direct comparison of actual full 3D fields against the candidate, both quadrature directions/order 3 and 4, gave velocity L2 0.08177–0.09521%, temperature L2 0.79976–0.80809%; zero omitted volume, all eight scalar differences below 0.112%. The absolute scalar correction row source falls 0.340453 → 0.241308 W when refining from 186 to 210 axial cells, a 29.1% reduction. The **specified scalar and volume-field axial interval gates pass**. The axial comparison against 2D is not a substitute for this direct 3D check. Actual [direct axial JSON](archive/run-50572982097/direct-axial.json).

A separate reusable `annulusWallComparison.py` now compares all actual heated-wall traces, including both step shoulders, via true FE shape gradients and outward normals. Compare at corresponding nominal radius, physical angle and axial position on each curved wall; measure actual curved area and report the geometric projection distance. No corner cropping, no nodal averaging. A self-comparison on the actual full state gives precisely zero trace differences and reproduces the independently integrated full-wall physical gradient error to 4e−11 absolute (order 3). All shoulder and cylinder faces are included (0.00401312051 m²), and the two axial meshes have zero geometric projection distance.

| Wall comparison | Wall-temperature L2 | Wall-normal gradient L2 | Largest sampled temperature difference |
|---|---:|---:|---:|
| Axial 186 vs 210; both quadrature directions/orders | 0.9975–1.0111% | 0.0576–0.0687% | 1.707 K |
| Candidate 3D vs qualified 2D; candidate quadrature orders 3/4 | 1.0004–1.0283% | 0.6379–0.7386% | 1.923 K |

These wall-temperature norms are slightly above 1% on some quadrature choices; the previously specified 1% scalar/volume-field gate does **not** imply a 1% surface-temperature norm or pointwise match. Do not round these to a pass or claim perfect local convergence. Local candidate-vs-2D temperature difference of 1.923 K occurs at z≈32.185 mm on the pin (20.552 K versus 18.629 K rise), approximately 10.3% of that local rise despite small whole-field L2. The largest sampled gradient differences are at the mathematically sharp downstream corner: axial difference up to 2.77e5 K/m within 0.7 nm of z=15.24 mm; cross-family difference up to 3.09e6 K/m within 0.22 nm. This is not a pointwise gradient-converged solution there, and the large local gradient difference cannot be dismissed by the small integrated norm. The 2D/3D wall projection difference is at most 12 nm for these curved angular meshes. Full surface L2 gradient differences remain under 1% with every integrated physical gate intact. More axial refinement/pointwise hotspot assessment may be needed after the other directional results; no geometry changes or relaxed gates.

Actual [wall trace order 3](archive/run-50572982097/direct-wall-axial.json), [order 4](archive/run-50572982097/direct-wall-axial-q4.json), [2D/3D traces](archive/run-50572982097/wall-cross-2d.json) and [raw diagnostics](archive/run-50572982097/). A regression for exact shoulder orientation and zero self-difference was added; the current actual-artifact trace checks ran locally. The existing six unrelated repository test failures are unchanged; the new direct 3D interpolation test passed in the latest suite. Global radial, angular and corner jobs still running. Main report unchanged; no final qualification, timing comparison or Benchmark 004 work.


### Angular interval, failed coarse global radial interval and corner memory retry (December 19)

[Run 50572982097](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097) completed the circumferential and globally coarser radial cases; corner hydraulic solution completed but thermal assembly was stopped by the existing memory guard. All use identical adopted steady physics. Raw logs, JSON and progress records are [archived here](archive/run-50572982097/).

| Actual full-domain mesh | θ36 angular | r16 global radial | c7 corner |
|---|---:|---:|---:|
| Quadratic nodes / elements | 2,084,976 / 345,060 | 2,034,880 / 336,600 | 2,445,720 / 404,800 |
| Original momentum row residual | 2.32951e-11 | 1.87525e-11 | 9.19697e-11 |
| Nonlinear velocity update | 1.69008e-5 | 1.72967e-5 | 1.64453e-5 |
| Modified scalar residual | 6.77854e-10 | 7.39189e-10 | not solved |
| Physical full-wall gradient error | 0.97074455% | **1.02466094%** | not solved |
| Peak rise (K) | 77.9719656 | 76.718605 | not solved |
| Absolute scalar correction row sum (W) | 0.29089778 | 26.18655 | not solved |
| Physical gate | pass | **fail** | incomplete |

Angular case heat error 0.00329889%, mass mismatch 3.84e-13, minimum rise −0.0920056 mK, pressure loss 4.22888615 Pa, bulk rise 1.183445036 K. Actual elapsed 7326.9 s; peak sampled RSS 16,025,669,632 B including mapped pages. Direct comparison of actual θ36 and θ40 solutions on both meshes with both quadrature orders gives velocity L2 0.01109–0.01127%, temperature L2 0.18302–0.18698%; every scalar change below 0.005%, excluded geometric sliver < 9.1e-8 volume fraction. Full wall trace (order 3) temperature L2 0.18274–0.18511%, gradient L2 0.001383–0.001399%, largest sampled wall temperature difference 1.526 K; full walls included. This independently satisfies the specified angular scalar and volume-field interval gate. Actual [direct fields](archive/run-50572982097/direct-angular.json), [wall traces](archive/run-50572982097/direct-wall-angular.json), [artifact 17348189770](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17348189770), NPZ SHA-256 `67243a6113cd11e7b9e88e501dd851fc8e8ea6c76ecd688d61e1850f5edd`.

Global r16 is not qualified: its 44 radial cells omit the candidate's local pocket subdivisions. It differs from the candidate in peak rise by 1.607% and wall mean by approximately 3.57%; 2D volume temperature L2 is 7.25505%. Baseline minimum −0.0428428 K required much larger correction (maximum change 4.9718 K); tight algebraic residuals alone are not accuracy. This is a failed diagnostic, not an accepted comparison or convergence interval. [Artifact 17348858378](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17348858378), NPZ SHA-256 `d1ed7e2bfa2e6886df570c97349fe4141063f3d0022ff3673bf0d46d32010425`.

Corner c7 52 × 214 × θ40 split geometry (fingerprint `200e8349ddd5289b6f369c8324aed1367fc543c45ec518c3e56dc40c34410374`) reached the hydraulic gate in 8193.89 s after nine iterations, wrote the unqualified restart, then the existing guard killed it during original SUPG matrix assembly at RSS 15,822,852,096 B, cgroup headroom 628,285,440 B (<640 MiB); peak sampled RSS 15,988,994,048 B. Exact momentum CSR had occupied 19.220 GB disk backing. [Artifact 17349796508](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50572982097/artifacts/17349796508), restart SHA-256 `da9b8307e13bfdc87a9360848f4050b3c7e539e728673add16c5a5a261117cd0`. No temperature in this restart; not a qualification result.

Next campaign retries the identical c7 geometry from its SHA-checked momentum restart, rechecking the full original hydraulic rows, and tests a finer global r19 (52 radial cells, same 210 axial/θ40/c6 partitions as candidate, local pocket subdivisions retained with adjusted locations on the finer grid). It initializes r19 from the independent 2D state. The memory fix spills the exact existing energy CSR and streamline scratch before assembling the original SUPG addition and uses bounded element assembly, with no change to operator coefficients or gates. A small full FE CSR equivalence regression and targeted test suite are included, pending runner execution. The retry timeout is 180 minutes; memory margin remains unchanged. Latest suite before this patch: 235 passed and six previously recorded unrelated failures. Remaining: finer radial and corner gates, local temperature/gradient convergence and unrestricted full solver checks, followed by final figures and matched timing only after qualification. Main report remains verified-only; no 004 work.

Direct failed-interval diagnostic was subsequently evaluated using actual 3D fields and both quadrature directions/orders: velocity L2 0.11351–0.11687%, temperature L2 **7.02699–7.42853%**, zero omitted volume; maximum sampled temperature discrepancy 4.273 K. Both-physical-passed and field/scalar-under-one-percent flags are false. See [direct radial diagnostic JSON](archive/run-50572982097/direct-radial-global.json). This result confirms that the radial thermal sensitivity is real and cannot be inferred from the hydraulic convergence. The finer-radial and corner-restart campaign is [run 50588544912](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50588544912), queued from `d927fb72f618a34fd338ec0ae900c03234991055`.


### Corner strict residual recovery (December 20)

The c7 memory-bounded restart in [run 50588544912, job 156097142318](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50588544912/job/156097142318) succeeded in assembling the exact original scalar operator, without hitting the memory guard; 15 targeted tests passed, including the bounded assembly regression. Same full 2,445,720-node/404,800-element fingerprint as before. Peak sampled RSS 15,955,054,592 B (includes mapped pages); disk-backed SUPG intermediates 6,010,739,524 B. Original hydraulic gate rechecked in one iteration (1004.688 s, original full-row relative residual 9.05038735e-11, nonlinear update 1.64453213e-5). The scalar solver, however, **failed the unchanged 1e-9 original-row gate**: full-space defect correction improved 6.61536341e-9 to 2.52485955e-9 with all six outer corrections accepted, then stopped at its iteration budget. There is no qualified temperature or physical thermal result; elapsed 1621.758 s. The extraordinarily small c7 corner spacing (0.14322 nm axial, 0.23562 nm radial) is numerically demanding. Do not infer thermal convergence from the hydraulic result or call this a memory failure.

Actual [artifact 17351254369](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50588544912/artifacts/17351254369) downloaded and inspected; checkpoint SHA-256 `b01c89f975ddc5547e725868f392cee78241ab1a35cc8f66025d358b89f8618f`, contains velocity and pressure but no temperature. [Archived JSON, progress and logs](archive/run-50588544912/). Full repository suite for this commit: 236 passed, 6 failed (same six pre-existing unrelated failures), 4 skipped. Finer radial job remains in progress.

Next c7 retry uses the new SHA-checked checkpoint for initialization only, reassembles and rechecks the original full hydraulic equations and exact scalar equations. Increase the maximum number of unrestricted full-space scalar defect corrections from 6 to 24, preserving the existing 24-vector Krylov restart and original tolerance, stopping on success or non-improvement. Record every accepted relative original-row norm in JSON. A deterministic sparse-system regression with short inner restart demonstrated that more than six strictly decreasing outer corrections can be necessary: relative residual 5.22259e-8 after six, 7.15694e-11 after 21, against unchanged 1e-10 test target (locally executed with SciPy 1.17). New full-volume result and test suite are pending. No changes to mesh, geometry, physical BC, scalar scheme or gate. The previous r19 run is left uninterrupted. No final benchmark report or Benchmark 004 work until qualification.


### Corner stagnation, independent half-cell refinement and roundoff diagnosis (December 20)

[Run 50593680916](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50593680916) rechecked the same full 2,445,720-node c7 mesh; 16 targeted tests passed. Hydraulic original-row residual 9.05038735e-11, nonlinear update 1.64453213e-5, one iteration in 885.27 s. Bounded exact scalar assembly completed, peak sampled RSS 15,994,109,952 B, no memory guard. Thermal original-row defect history was 6.61536e-9 → 2.80349e-9 → 2.64688e-9 → 2.55090e-9 → 2.53024e-9 → 2.52932e-9 → 2.52486e-9 → 2.48558e-9, then stagnation (7 accepted of 24 budget). **Failed** unchanged 1e-9 gate, no thermal or physical result. This demonstrates plateau rather than outer-iteration cap; extreme subnanometre corner conditioning and summation roundoff are possible causes but not yet established. Actual elapsed 1365.95 s. [Artifact 17353891470](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50593680916/artifacts/17353891470) downloaded and inspected; hydraulic restart NPZ SHA-256 again `b01c89f975ddc5547e725868f392cee78241ab1a35cc8f66025d358b89f8618f`. [Actual logs, JSON and progress](archive/run-50593680916/).

Next two independent full-volume paths: (1) same c7 from verified-hash hydraulic-only initializer, reassemble and recheck originals, allow a longer inner Krylov attempt on stagnation (12 cycles rather than 2, same restart/storage); accept any update only if the original float64 free-row norm decreases. If it still fails, compute a chunked wider-precision accumulation of the exact stored CSR and unchanged iterate alongside the original residual as a **diagnostic only**; it cannot pass or replace the original gate. (2) Strictly nested alternative corner refinement on candidate c6: bisect each of the six smallest corner intervals, retaining every original radial and axial edge, the same geometry, angular mesh, all material/BC inputs and unchanged physics/thresholds. This reduces both minimum radial and axial size by a factor of two (rather than c7's factor of roughly four), to approximately 0.5013 and 0.2864 nm respectively. It is still an independent finer corner mesh (52 radial/214 axial, 40 angular); it starts from the independently solved 2D field, not the failed c7 thermal result. The severe c7 failed interval remains in the record. The alternative is not a gate change, and must pass its own physical, algebraic, scalar/field and wall checks. Local execution of both new regression functions passed: exact strict nesting and unchanged original residual in wider-accumulation diagnostic. Full CI pending. r19 independent radial job is still in progress; no interruption or new 004 work. Main README remains verified-only.


### Global radial refinement physical pass and c7 roundoff diagnosis (December 20)

[Run 50588544912 radial-finer](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50588544912/job/156097142588) completed the full r19/z62/θ40/c6 grid, 52 radial × 210 axial cells, 2,407,000 nodes / 398,400 cells, same adopted case and scalar scheme. All original physical gates passed. Actual NPZ confirms exactly unchanged axial partitions and the radial count increases 50 → 52. Seven hydraulic iterations from independent 2D initial state reached nonlinear update 1.62654e-5 and original full-row relative residual 2.53172e-11; corrected scalar residual 6.17914e-10. Peak RSS 15,972,491,264 B (mapped pages included), hydraulic 7151.40 s, thermal 385.21 s, total elapsed 7749.37 s.

| Actual physical values | Candidate r18 | Finer r19 |
|---|---:|---:|
| Peak rise (K) | 77.9715617 | 77.9676389 |
| Mean heated-wall rise (K) | 24.6915181 | 24.6883594 |
| Bulk rise (K) | 1.183445481 | 1.183445475 |
| Pressure loss (Pa) | 4.22894158 | 4.22851919 |
| RMS velocity (m/s) | 0.06152892 | 0.06152713 |
| Full-wall gradient physical error | 0.970796% | 0.957098% |
| Absolute scalar correction row sum (W) | 0.241308 | 0.0842273 |

All eight scalar changes below 0.013%; the correction falls by 65.10%. Finer physical heat imbalance 0.00329738%, mass mismatch 1.14570e-12, minimum rise −0.0907813 mK. Independent 2D comparison velocity L2 0.0740293%, temperature L2 0.769444%, not a substitute for direct 3D-to-3D refinement. Actual [artifact 17355745309](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50588544912/artifacts/17355745309) downloaded; NPZ SHA-256 `1c4711c8e62d3c405a17aee3b526b2ed989e3966ef4b9de4f100eff9a80fedb5`. Full [wall-trace direct comparison](archive/run-50588544912/direct-wall-radial-finer.json), on both mesh quadrature directions and orders 3/4, yields temperature L2 0.34233–0.39507%, normal gradient L2 0.06557–0.08429%, including all heated walls. Largest sampled local temperature change 1.963 K (upstream shoulder, ~6.5% of the sampled local rise); gradient difference up to 4.30e5 K/m within 1 nm of downstream corner. Integrated norms are not pointwise convergence. Direct volume-field comparison started using the actual NPZs; qualification of this directional interval awaits that result.

[Run 50599021668 c7 long Krylov](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50599021668/job/156129498262) reassembled exact same c7; one hydraulic iteration passed again (9.05039e-11 original residual, 1.64453e-5 nonlinear update). Longer inner cycles accepted nine corrections but stagnated at **2.44007e-9**, above 1e-9 gate. Chunked wider accumulation on same unchanged CSR and iterate gives 1.88372e-9, with accumulation difference 1.66042e-9 relative (63 explicit mantissa bits). This demonstrates substantial float64 accumulation sensitivity **but wider residual also fails**, so cannot attribute all error to summation or certify c7. Original unchanged gate failed, no temperature. Peak RSS 15,941,636,096 B, total elapsed 2373.45 s. [Actual artifact 17357035092](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50599021668/artifacts/17357035092) downloaded; restart SHA-256 still `b01c89f975ddc5547e725868f392cee78241ab1a35cc8f66025d358b89f8618f`. Both new targeted tests passed (18 total); full suite 239 passed, same 6 unrelated pre-existing failures, 4 skipped. The strictly nested half-cell corner alternative is still running. No further repeat of failed c7 until alternative result; no changes to tolerances/geometry, no 004 work, main README remains verified-only. Full unrestricted momentum check remains outstanding.

The actual direct independent r18 → r19 volume comparison is complete: both physical gates true, temperature L2 **0.39351–0.42643%**, velocity L2 **0.07793–0.08593%**, maximum sampled temperature difference 2.099 K and velocity difference 0.001204 m/s. All four quadrature comparisons cover full common 2.39903392166e-5 m³ with zero excluded volume. All scalar changes <0.013%. Thus the specified independent radial scalar/volume-field interval gate passes; integrated wall gradients and wall temperatures also differ by <1%, while the above sampled local differences remain explicitly disclosed. [Direct radial JSON](archive/run-50588544912/direct-radial-finer.json). This is a directional convergence result, not overall full-domain qualification. The existing independently converged axial and angular scalar/volume intervals and the independent local radial interval remain in force. Corner, local cross-family hotspot/gradient assessment and unrestricted momentum check remain outstanding.


### Full-space angular momentum solver check (December 20)

The independent half-cell corner job from run 50599021668 remains in progress; the earlier global/local radial, axial and angular scalar/volume intervals have passed. The outstanding unrestricted momentum check is pursued in parallel on the actual r18/z62/θ40/c6 candidate (2,316,640 nodes, 383,400 elements), initialized only from the SHA-checked candidate NPZ (artifact 17344983691; SHA-256 `74f8cb3b1eed4192f136d1ac026d3ee1a256898b68645ac96676ce54940965af`). All original full-domain Cartesian rows are reassembled, with the existing disk-backed CSR and memory guard. No cyclic-sector mesh or sector boundary condition.

New all-angular linear method transforms the actual full Cartesian free unknowns into rotating-component azimuthal Fourier coordinates, retaining **all 40 harmonics** (21 real/complex factors by conjugacy), including genuinely nonaxisymmetric components. Its memory-bounded circulant inverse uses representative block rows of the full assembled matrix; it is exact for rotationally equivariant coefficients and an approximation if numerical/nonlinear symmetry is imperfect. Therefore the original full Cartesian residual must independently pass the same 1e-9 gate; no projected residual or zero-mode-only solution is accepted. It rejects nonuniform rotational free constraints rather than silently suppressing unknowns. Factor sequentially, with no full set of factors held simultaneously. A local deterministic nonsymmetric Cartesian RHS regression with rotating component coordinates and nonsymmetric block-circulant matrix passed against unrestricted dense LU to 1e-12. The actual 3D result remains pending. Existing orbit scalar solve with full residual and unrestricted defect correction retained, heat and all physical gates unchanged. This method is applicable to the rotationally invariant benchmark; it is not claimed as a general nonaxisymmetric flow solver or an independently initialized nonlinear branch stability test. If the actual full solve fails its original-row gate, retain the failed result and investigate. No claim of final qualification or timing from this new method until actual results; no Benchmark 004 work.


### December 20: full unrestricted angular check and half-corner retry

[Run 50610348358](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50610348358) (artifact 17362685603) completed the original full 360° equations, 2,316,640 nodes and 383,400 cells, using all 40 angular modes (21 factors). Original unrestricted momentum relative residual 2.566e-11, nonlinear update 1.1693e-5, scalar residual 6.7253e-10. All physical gates passed; gradient error 0.970796%, energy imbalance 0.00329845%, mass imbalance 2.13645e-8, minimum temperature rise -0.092185 mK. Direct 2D comparison: velocity L2 0.089863%, temperature-rise L2 0.854578%. Peak sampled RSS 15,872,245,760 bytes; hydraulic 3398.186 s, thermal 418.510 s. These warm-initialized times are not controlled performance measurements. The delivered NPZ and source candidate NPZ have identical SHA256 `74f8cb3b1eed4192f136d1ac026d3ee1a256898b68645ac96676ce54940965af` and identical field/connectivity arrays: the unrestricted nonlinear map accepted the initialized fixed point, not an independent cold-start nonlinear branch test.

[Run 50599021668](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50599021668) (artifact 17361468426) timed out at 180 min on the independent half-corner refinement (2,445,720 nodes, 404,800 cells, 52 radial × 214 axial cells, 40 angular sectors; fingerprint `72cb76156430d85caaea519dfe9d52822bbcb4c40bec3bd4f521b53c105d385b`). Six original momentum solves achieved 5.89–6.27e-11 residuals; seventh assembly finished before cancellation during projection. Assembly took 904–1047 s per iteration; last sampled RSS 16,000,262,144 B, available 5,433,626,624 B; no memory-guard kill. No thermal solution or qualifying field was obtained. Archived actual logs and metadata below. Retry with 240 min and a nearby source initializer from the passed full-volume candidate, transferring one cylindrical value per target rotational orbit and regenerating BCs. The new mesh retains all prior radial/axial edges; all target equations and qualification gates remain unchanged. Corner refinement is not yet qualified; no final results are added to the main README.


### December 20: half-corner hydraulic completion, scalar precision retry

[Run 50621942376](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50621942376), artifact 17367316043, solved the same independent corner mesh hydraulics in four iterations: original momentum residual ≤6.080e-11, nonlinear update 2.576e-6, 3454.47 s. Peak sampled RSS 15,941,115,904 B. The thermal baseline failed the unchanged 1e-9 gate after four accepted full-row corrections (4.855e-9 to 1.823e-9). Extended accumulation of the same full rows measured 1.451e-9, with accumulation difference 1.130e-9; neither calculation passes. No temperature field or physical qualification exists. Archived actual metadata/logs; hydraulic-only NPZ artifact SHA256 `b6e7db71fea7747ba7d89e2276a6e4a9f131dac043beee5ec7770e1e37e864bb`, qualified=False, hydraulicConverged=True. Retry identical mesh and physics with checkpoint initializer, rerunning the original hydraulic gates; refine scalar defect with all angular harmonics and extended-precision accumulation on unchanged stored rows. Both raw and accurate residuals must pass the original 1e-9 gate. No physical/mesh acceptance criterion changed. Repository-wide CI has the same six pre-existing failures as run 50610348134; targeted regression tests passed.


### December 20: half-corner cancellation diagnosed; dual residual polishing

[Run 50634178379](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50634178379), artifact 17369944199, rechecked full half-corner hydraulics in one iteration (844.28 s, original residual 6.080e-11, nonlinear update 2.576e-6). Peak sampled RSS 15,937,347,584 B. Three all-angular unrestricted scalar defect corrections reduced the accurate original-row norm from 1.45141e-9 to 2.59791e-10, but naive float64 accumulation remained **1.14729e-9**; the existing dual gate correctly rejected it. No thermal field or physical qualification. Actual run archive below; hydraulic-only restart SHA256 `6e4fa90a3b8e04977d597a45fc6e2e4b9e6fe4b82fa0e3e8ceba5537fbdd0356`. This is strong evidence of cancellation in the subnanometre sharp-corner discretization rather than a remaining large linear defect. Retry original rows from hash-checked hydraulic initializer with a full-space Krylov line search minimizing the larger of naive and accurate residual norms, checking both at each accepted correction. Both must satisfy the existing 1e-9 threshold. The exact matrix, geometry, field precision and physical acceptance criteria are unchanged. Targeted tests passed on the prior run; the new polish is tested on a deterministic small nonsymmetric CSR. No main report or Benchmark 004 work until actual qualification.


### December 20: eliminate float64 cancellation by retaining the higher-precision unknown

[Run 50640390306](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50640390306), artifact 17373441601, again rechecked full half-corner hydraulics (873.28 s, original residual 6.080e-11, update 2.576e-6). Peak sampled RSS 15,118,213,120 B. Dual polish stagnated after three corrections at naive 1.1403968e-9 and accurate 2.1508378e-10. The float64 state is **rejected**. No thermal field or physical qualification. Actual logs and JSON below; hydraulic-only restart SHA256 `6e4fa90a3b8e04977d597a45fc6e2e4b9e6fe4b82fa0e3e8ceba5537fbdd0356`. The remaining naive residual is dominated by cancellation, despite the independently more accurate residual being substantially below the algebraic threshold.

Next retry changes arithmetic precision of the actual solved temperature state (not the acceptance threshold): if float64 dual correction fails, retain the extended-precision unknown, apply original full stored CSR directly to that state with chunked promotion, independently verify explicitly promoted CSR, require **both** original-row relative residuals ≤1e-9. Record the failed residual when the accepted state is cast down to float64; such a cast is not a qualified state. Preserve the higher precision through local diffusion, final original physical energy residual, temperature field and NPZ. Original coefficients, geometry, BCs, physics and mesh/physical gates remain unchanged. This is numerical precision escalation, not acceptance of the failed double-precision case. Local deterministic regression demonstrates a cancellation example where naive double fails but the actual wider state passes both full-row arithmetic checks. Targeted tests passed previously; actual full thermal and independent corner comparison remain pending.


### December 20: half-corner full physical and algebraic gates passed

[Run 50646800276](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50646800276), artifact 17377475387, completed the actual independent finer corner mesh (same fingerprint, 2,445,720 nodes / 404,800 cells). Momentum 6.18707e-11, nonlinear update 2.57563e-6; all four scalar solves passed original full-row threshold, worst 2.72959e-10, final original energy residual 2.04543525e-10 with float128 temperature state. Naive cast-down residual 1.14407e-9 remains rejected, not accepted or compared. All physical gates passed: full heated-wall gradient error 0.870355%, heat imbalance 0.00329865%, mass mismatch 3.34328e-14, minimum rise −0.0921851 mK, zero backflow. Peak wall rise 77.9719466 K, wall mean rise 24.6913574 K, bulk rise 1.183445456 K, pressure drop 4.2289090 Pa. Peak sampled RSS 16,001,159,168 B, hydraulic 873.05 s, thermal 2610.84 s, elapsed 3741.42 s (warm-start; not matched timing). Actual NPZ SHA256 `48656de2a8da33775804cccaa126f8e16a3088b49b4a608799fe0b3aa42424c0`; archived metadata, log and progress below. The job's post-solve comparison failed because the reconstruction helper neglected cornerTipRatio, not because of the solve. Fixed forwarding of the actual corner partition and wider scalar field support in postprocessing. Next action evaluates direct candidate/finer full volume and wall trace both quadrature directions and orders, and cross-family checks from actual archived NPZs. The final README remains withheld until directional verification is complete; no 004 work.


### December 20: independent corner interval passes; matched timing launched

[Run 50659723121](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50659723121), [artifact 17379917191](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50659723121/artifacts/17379917191), successfully evaluated the two actual SHA-checked fields. Both physical gates true, all eight scalar changes ≤0.000771%, direct volume velocity L2 0.001456%, temperature-rise L2 0.002488% (both integration directions and q3/q4, zero excluded volume), full-wall temperature L2 0.001465%, normal-gradient L2 0.333–0.509%. Maximum sampled temperature difference 0.001527 K. [Volume](archive/run-50659723121/direct-corner.json) and [wall](archive/run-50659723121/direct-wall-corner.json) records. This completes the independent scalar/volume directional intervals on the selected c6 full mesh. The finer corner independently compares to 2D at 0.089793% velocity and 0.855074% temperature-rise L2. Cross-family wall temperature-rise L2 1.001–1.029% and largest sampled difference 1.922 K; local corner gradient samples remain nonconvergent, as expected at the ideal sharp corner; all-wall physical gradient gates pass, and the integrated cross-family gradient L2 is 0.429–0.446% on the refined corner grid. These limitations are not hidden and the verification is in the stated scalar, volume-field and physical-integral norms, not pointwise. No gate changed.

Matched warm steady verification timing now runs sequentially on one runner using the exact selected meshes, one BLAS thread, each initialized with its own converged momentum field and recomputing temperature and original residuals. It compares 2D direct, full 3D orbit accelerator, and full 3D all-angular momentum. This measures fixed-point re-verification cost, not cold-start time-to-solution. Final report will include actual mesh/field figures and measured timings only after completion.


### December 20: verified pair and controlled warm timings

[Run 50666254946](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50666254946) completed successfully, [artifact 17385923781](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50666254946/artifacts/17385923781); downloaded and inspected actual JSON and logs, archived here. Same runner AMD EPYC 7763, 4 logical CPUs, 16,759,398,400 bytes RAM, one BLAS thread, sequential runs, each initialized from its own verified momentum solution and recomputing temperature. 2D direct solve 8.91308 s, elapsed 10.21670 s; initializer already meets nonlinear residual so zero fresh momentum linear solves (the reported linearResidual=0 is a no-solve sentinel, not a measured residual; original selected 2D solve 7.51658e-10). 3D orbit solve 1190.20765 s, elapsed 1431.38639 s; all-angle solve 3831.10229 s, elapsed 4074.69178 s. Peak RSS 1,800,824 / 15,615,592 / 15,607,084 KiB, respectively. Both 3D methods one momentum solve, strict original full residual 2.23957e-11 / 2.56593e-11; final scalar residual 6.72533e-10, all physical gates true. Timing 3D solved NPZs both SHA-256 74f8cb3b1eed4192f136d1ac026d3ee1a256898b68645ac96676ce54940965af, bitwise identical to each other and to the selected full-space result. The 2D timing NPZ SHA-256 58fefcfba8279f252d7a28d0855a15349f5511ebd2edac45aac518bc360412d3. These are fixed-point checks, not cold-start time-to-solution. All directional scalar and volume L2 gates pass; all physical gates pass; cross-family wall trace/pointwise singular limitations retained in main report. Actual figures generated from selected solved NPZs and documented by plotVerified.py. The primary README now reports the verified pair.
