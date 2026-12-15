> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 006 — Developing helical-coordinate coupled-plane benchmark

**Status: 24 steady solves numerically converged. Pressure/bulk-flow reduction demonstrated; local thermal convergence not established.** This is a steady
developing-flow extension of [004](../004_heated_wrapped_pin/README.md), not
the earlier fully developed two-coordinate approximation. No flow symmetry
is imposed at the inlet or in the rotating frame.

![Common geometry and physical boundary conditions](../004_heated_wrapped_pin/figures/setup.svg)

| Physical input | Value |
|---|---:|
| Pin diameter | 7.62 mm |
| Wire diameter / overlap | 1.50 / 0.10 mm |
| Infill | 0.7 |
| Circular duct ID | 11.22 mm |
| Minimum wire-tip clearance | 0.40 mm |
| Pitch / span | 50.8 mm |
| Mean axial inlet speed | 0.8 m/s |
| Inlet temperature | 293.15 K |
| Pin heat flux | 50 kW/m² |
| Turbulent inlet intensity / scale | 5% / 0.07 hydraulic diameter |
| Other walls | adiabatic, no slip |
| Outlet | zero gauge traction |

Inlet is the exact 004 skewed, clearance-tapered profile. The same three
closures and numerical settings are reused. Reference 004 has global
mass balance but high local divergence and unqualified near-wall resolution.

## Coordinate transformation and mesh

For reference Cartesian transverse coordinates q=(q1,q2), physical coordinates
are x_perp = R(kappa*z) q, where kappa=2*pi/P. The physical axial derivative is
d/dz at fixed q minus kappa (J q) dot grad_q. Vector unknowns are physical
Cartesian components (no rotating-basis approximation). Each scalar and
each of the three Cartesian components has independent values on every plane.
The exact map is used for the volume and wall quadrature. The transverse
polygonal approximation is still the measured 004 reference section.

![Common 3D reference mesh](../004_heated_wrapped_pin/figures/common3Dmesh.svg)

Each candidate uses the same 236 triangles and 159 reference vertices.
The axial basis is continuous piecewise linear, with 5, 9, 17, 33, 49, 65, 129 or 257
planes, not a collection of independent 2D solves. Pressure, momentum,
temperature and turbulence transport are coupled over the entire pitch.
Four Gauss points along each axial interval integrate the curved map.
The displayed straight-sided prism cells are visualization/connectivity
only; mapped Jacobians are analytic and positive. Their chordal mean ratio
is not a shape metric for the curved coordinate elements.

The wall-distance field and omega wall values for both SST-based cases
are sampled or axially interpolated from the same fine 65-plane chordal discretization as 004.
This isolates the effect of the axial solution DOFs from changing the wall
distance approximation. No wall-resolved turbulence validation is claimed.

| Axial planes | Prism basis cells | Nodes | DOF reduction vs 65 |
|---:|---:|---:|---:|
| 5 | 944 | 795 | 13.0 |
| 9 | 1,888 | 1,431 | 7.22 |
| 17 | 3,776 | 2,703 | 3.82 |
| 33 | 7,552 | 5,247 | 1.97 |
| 49 (targeted) | 11,328 | 7,791 | 1.33 |
| 65 | 15,104 | 10,335 | 1.0 |
| 129 | 30,208 | 20,511 | 0.50 |
| 257 | 60,416 | 40,863 | 0.25 |

![Mapped reference section and axial degrees of freedom](figures/mappedMesh.svg)

## Comparison and acceptance

Run `python benchmarks/006_coupled_plane_wrapped_pin/run.py`. Each run saves
the actual fields and section plots, numerical convergence, global and
per-plane continuity, pressure drop, wall temperature, bulk temperature rise,
wall time and peak process memory. Compare the candidate interpolated fields
on the common reference-coordinate nodes with the finest mapped solution,
and compare that solution with the existing Cartesian 004 results separately.

The provisional axial-accuracy targets are 2% pressure drop, 5% outlet
velocity weighted L2 error, 5% bulk-temperature rise and 5% peak pin
temperature rise. The finest reference is not automatically mesh-converged;
a finer axial run is required if the last independent refinement has not
stabilized. Transverse discretization is fixed for this stage. Local
continuity and numerical diffusion are reported separately from nonlinear
convergence. A small residual alone is not a validation claim.

## Measured developing-flow results

All 24 numerical solutions completed through 257 planes. [Run 1](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49330396424), [run 2](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49331168920), [run 3](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49331909299). The actual field archives were downloaded and compared using section mass and axial integration weights. The 257-plane result is the finest available comparator, not a proven mesh-converged truth.

![Pressure, temperature and computational cost versus axial resolution](figures/axialConvergence.svg)

| Closure | Planes | Pressure drop (Pa) | Peak pin (°C) | Bulk rise (K) | Time (s) | Peak memory (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| laminar | 5 | 2017.09 | 26.53 | 0.17974 | 3.6 | 160 |
| laminar | 9 | 1512.93 | 29.41 | 0.27619 | 5.9 | 199 |
| laminar | 17 | 1399.21 | 29.48 | 0.30817 | 15.4 | 281 |
| laminar | 33 | 1361.52 | 28.48 | 0.31910 | 36.5 | 472 |
| laminar | 49* | 1348.07 | 26.22 | 0.32225 | 44.6 | 648 |
| laminar | 65 | 1343.96 | 26.33 | 0.32231 | 74.6 | 839 |
| laminar | 129 | 1332.88 | 24.99 | 0.32362 | 118.3 | 1562 |
| laminar | 257 | 1328.83 | 23.99 | 0.32427 | 252.0 | 2958 |
| prescribed_sst | 5 | 2061.25 | 23.79 | 0.17958 | 3.3 | 202 |
| prescribed_sst | 9 | 1557.04 | 24.60 | 0.27622 | 5.8 | 241 |
| prescribed_sst | 17 | 1446.71 | 25.78 | 0.30820 | 17.5 | 324 |
| prescribed_sst | 33 | 1409.66 | 24.73 | 0.31909 | 38.8 | 514 |
| prescribed_sst | 49* | 1396.10 | 24.13 | 0.32225 | 59.6 | 713 |
| prescribed_sst | 65 | 1392.32 | 23.78 | 0.32231 | 49.0 | 888 |
| prescribed_sst | 129 | 1381.14 | 23.09 | 0.32362 | 122.7 | 1640 |
| prescribed_sst | 257 | 1376.94 | 22.62 | 0.32427 | 193.2 | 3058 |
| k_omega_sst | 5 | 2025.51 | 26.31 | 0.17951 | 4.6 | 202 |
| k_omega_sst | 9 | 1516.49 | 31.72 | 0.27609 | 13.3 | 242 |
| k_omega_sst | 17 | 1401.51 | 30.06 | 0.30814 | 40.3 | 326 |
| k_omega_sst | 33 | 1363.50 | 29.14 | 0.31909 | 76.9 | 518 |
| k_omega_sst | 49* | 1349.20 | 26.48 | 0.32224 | 147.0 | 714 |
| k_omega_sst | 65 | 1345.49 | 26.58 | 0.32231 | 119.0 | 900 |
| k_omega_sst | 129 | 1333.91 | 25.03 | 0.32361 | 221.7 | 1641 |
| k_omega_sst | 257 | 1329.12 | 23.98 | 0.32427 | 310.5 | 3071 |

*49 = targeted nonuniform candidate. Timings are measured on workflow runners and are not controlled hardware microbenchmarks.*

### Errors against 257 planes

Temperature error is normalized by temperature **rise above the inlet**, not absolute Kelvin temperature. Full-field errors use weighted relative L2 norms; outlet velocity uses its section mass weights.

| Closure | Planes | Pressure (%) | Bulk rise (%) | Peak wall rise (%) | Outlet velocity (%) | Full velocity (%) | Full thermal rise (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| laminar | 33 | 2.46 | 1.59 | 112.73 | 4.67 | 7.08 | 104.93 |
| laminar | 49 | 1.45 | 0.62 | 56.12 | 4.12 | 5.44 | 69.36 |
| laminar | 65 | 1.14 | 0.60 | 58.78 | 3.43 | 4.93 | 45.45 |
| laminar | 129 | 0.30 | 0.20 | 25.28 | 1.87 | 2.62 | 17.18 |
| prescribed_sst | 33 | 2.38 | 1.60 | 80.57 | 4.53 | 6.95 | 66.24 |
| prescribed_sst | 49 | 1.39 | 0.62 | 57.65 | 3.99 | 5.32 | 58.00 |
| prescribed_sst | 65 | 1.12 | 0.60 | 44.27 | 3.31 | 4.84 | 42.00 |
| prescribed_sst | 129 | 0.30 | 0.20 | 18.00 | 1.80 | 2.56 | 13.06 |
| k_omega_sst | 33 | 2.59 | 1.60 | 129.95 | 4.71 | 7.13 | 104.69 |
| k_omega_sst | 49 | 1.51 | 0.63 | 63.10 | 4.14 | 5.50 | 77.01 |
| k_omega_sst | 65 | 1.23 | 0.60 | 65.59 | 3.43 | 5.00 | 56.60 |
| k_omega_sst | 129 | 0.36 | 0.20 | 26.63 | 1.86 | 2.64 | 18.36 |

The targeted 49-plane grid is the smallest tested grid that meets the provisional pressure (2%), bulk rise (5%) and outlet velocity (5%) criteria for all closures. It does **not** meet the 5% local peak wall rise criterion; full velocity errors are also slightly above 5%. 129 to 257 refinement changes peak wall rise by 18–27% and the thermal field by 13–18%. No tested coarser grid meets the complete acceptance set. No claim of a verified thermally converged solution is made. Improve scalar discretization and transverse near-wall resolution before using peak wall temperatures for design.

At 65 mapped planes, the full velocity errors relative to the original 004 Cartesian solutions are 0.297%, 0.286%, and 0.303% for the three closures respectively. Thermal rise errors are 2.033%, 1.057%, and 5.925%. This verifies the coordinate transformation at comparable resolution, not grid convergence of 004. At 257 planes the velocity differs by 4.83–5.00% and temperature rise by 36.6–47.6% from the original coarse 004 solutions. The fully developed 2D3C comparison remains in [004](../004_heated_wrapped_pin/README.md); its pressure and temperature are not equivalent to the developing inlet problem.

[Machine-readable measured comparison](resultsSummary.json).

## POD: half the available empirical rank

An offline analysis of the three measured 004 field archives uses section mass-weighted, mean-centered snapshots. Velocity is vector-valued; temperature is expressed as rise above 293.15 K. For each variable retain the ceiling of half the numerical rank (singular values above 1e-12 of the largest). This is empirical rank, not half the nominal FE unknowns. All three closures yield 195 snapshots; SST quantities use 130 snapshots from the two SST closures. A separate holdout fits only even axial stations and tests odd stations. Projection uses the held-out field itself and is an oracle compression diagnostic; cubic interpolation uses only coefficients of known even stations, so it is a more stringent interpolation test. Neither is a solved ROM.

| Field | Full rank | Retained | In-sample weighted L2 error (%) | Holdout modes | Holdout projection error (%) | Cubic modal interpolation (%) | Direct linear interpolation (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| velocity | 192 | 96 | 0.0001750 | 48 | 0.7444 | 1.2561 | 2.2003 |
| velocityRotating | 192 | 96 | 0.00009397 | 48 | 0.7253 | 1.2676 | 2.1801 |
| staticPressure | 158 | 79 | 0.0001102 | 49 | 0.3431 | 1.4633 | 1.5664 |
| temperature | 159 | 80 | 0.00002255 | 48 | 0.0212 | 5.3767 | 3.8161 |
| k | 53 | 27 | 0.000001019 | 16 | 0.1242 | 0.4818 | 1.0155 |
| omega | 64 | 32 | 0.0002482 | 16 | 0.1418 | 0.5405 | 1.7736 |

Rotating the velocity components provides only a modest difference in held-out projection error (0.725% versus 0.744% for global Cartesian components); it does not eliminate asymmetric development. The temperature-rise coefficient interpolation is harder than velocity despite small oracle projection error. A predictive ROM still needs projected momentum/continuity/thermal operators, inlet lifting, pressure stability, turbulence positivity and conservation checks. See [measured POD summary](podSummary.json) and run `python benchmarks/006_coupled_plane_wrapped_pin/podStudy.py` after extracting the 004 solution archives into 004/results.
