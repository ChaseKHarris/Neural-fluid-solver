# 006 — Developing helical-coordinate coupled-plane benchmark

**Status: implemented; numerical acceptance pending.** This is a steady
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
