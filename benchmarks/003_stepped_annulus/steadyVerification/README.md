# 003 — Steady heated stepped annulus, independent 2D and mixed quadratic 3D

**Status: not yet qualified.** The 002 verified mixed-pressure formulation now runs on a full 360° volume mesh with both element families used by the wrapped pin. No transient simulation or external solver is used. The original 003 geometry is retained. A separately labeled extended-outlet diagnostic is not a reference for the original model.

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
