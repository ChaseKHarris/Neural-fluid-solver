> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 004 — Heated single wrapped pin, three-closure comparison

One full axial wire lead, 50.8 mm, in a concentric circular duct. One 7.62 mm pin,
1.5 mm wire, 0.10 mm overlap, 0.7 primary tangent infill and 0.40 mm minimum
unfilled wire-to-duct clearance. Water with constant room-temperature properties.
The same asymmetric axial velocity profile is normalized to 0.8 m/s mean
throughflow, inlet 293.15 K, pin inward heat flux 50 kW/m², duct and wire
adiabatic, no slip on all solid walls and zero outlet traction.

`python benchmarks/004_heated_wrapped_pin/run.py` runs all three cases. The
benchmark uses the full Cartesian 3D equations, not a 2D helical reduction.
The mesh search uses a rotating reference section, gap-aware boundary seeding,
protected radial offset sites and a quality/element-count search. Offset sites
are not certified wall-normal inflation layers; no mesh-convergence or y-plus
qualification is claimed.

Cases: Laminar; PrescribedSST (SST viscosity limiter evaluated with prescribed
k/omega, no turbulence transport); SST (transported SST-2003m k-omega).
The latter two have the same 5% inlet turbulence intensity and 0.07 hydraulic
diameter length scale. PrescribedSST is an explicitly nonstandard comparison,
not a second independent standard SST model. The steady laminar equations
are a numerical comparison, not a claim of a physically laminar regime.

The output records convergence, mass flux, pressure, temperature, wall
temperature, eddy viscosity, an advective-only heat balance (not including
conductive end flux), and actual field arrays and plots. Modified pressure
is converted to static pressure by subtracting 2 rho k / 3 for both SST
viscosity cases. Failed iterations are labeled and rejected.

## Geometry and boundary conditions

![Full-pitch geometry and boundary conditions, including the helical reduction](figures/setup.svg)

## Common 3D discretization

The three developing-flow cases use **one** mesh. The following figure is reconstructed from the verified first-layer coordinates, boundary connectivity, and all 65 rotating stations, not a substitute mesh.

![Actual common 3D prism mesh and its first layer](figures/common3Dmesh.svg)

## Verified initial comparison

All three cases converged in [workflow 49319171793](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49319171793), using the same connectivity and coordinates within 3.47e-18 m. The first unsuccessful steady run was rejected; the accepted numerical iteration uses skew convection, grad-div stabilization, pseudo-continuation, adaptive relaxation, and conservative graph temperature transport. The inlet clearance taper is 0.20 mm. The latter scheme introduces first-order numerical diffusion. Full model and mesh qualification remain outstanding.

Mesh: 15,104 prisms, 10,335 nodes, 65 axial stations, minimum prism quality 0.30852, minimum triangle quality 0.38032. Actual protected radial offset-site nearest-wall distances span 0.0854–0.220 mm. Hydraulic diameter 3.369 mm; Re 2695; exposed pin heating 55.91 W.

| Case | Iterations | Pressure drop (Pa) | Bulk rise (K) | Peak pin wall temperature (K) | Volume-weighted turbulent viscosity / molecular viscosity |
|---|---:|---:|---:|---:|---:|
| laminar | 20 | 1375.62 | 0.322082 | 299.5750 | 0.00000 |
| prescribed_sst | 20 | 1423.95 | 0.322078 | 296.9381 | 0.43547 |
| k_omega_sst | 44 | 1377.20 | 0.322076 | 299.7528 | 0.02242 |

[Machine-readable measured results](resultsSummary.json). The workflow artifacts contain full NPZ fields, figures and solver progress. The local velocity divergence RMS is approximately 184 1/s even though global mass flux balances; do not interpret numerical convergence as validated flow physics. Thermal graph correction is about 2.2% in edge-flux norm, and discrete thermal energy balances to numerical precision. The direct advective-only energy mismatch is about 0.82% (not the full energy balance).

## Fully developed helical 2D3C discretization

![Actual nested helical section meshes](figures/helicalMeshes.svg)

The reduced meshes are based on the extracted first layer of the common 3D mesh. They are independently refined for the helical solver. The section polygon is fixed; the mesh refinement study therefore measures solution-discretization error, not CAD/chord-approximation convergence.

### Measured fully developed helical comparison

The 2D3C solver prescribes mass flow, heating and a developed pressure gradient, not the asymmetric inlet development of 004. The measured local sequence is retained in [helicalResultsSummary.json](helicalResultsSummary.json).

| Closure | Transverse triangles | Pressure drop (Pa) | Peak pin temperature (°C) | RMS divergence (1/s) |
|---|---:|---:|---:|---:|
| laminar | 236 | 316.53 | 30.46 | 31.26 |
| laminar | 944 | 310.88 | 31.60 | 21.84 |
| laminar | 3776 | 270.67 | 36.23 | 7.11 |
| laminar | 15104 | 268.97 | 40.15 | 2.91 |
| prescribed_sst | 236 | 349.80 | 25.52 | 31.11 |
| prescribed_sst | 944 | 324.10 | 27.74 | 18.41 |
| prescribed_sst | 3776 | 310.40 | 30.55 | 6.97 |
| k_omega_sst | 236 | 316.53 | 30.46 | 31.26 |
| k_omega_sst | 944 | 310.88 | 31.60 | 21.84 |

Laminar pressure changes 0.63% from 3,776 to 15,104 triangles, but peak wall temperature is not mesh-converged: thermal-only refinement to 241,664 triangles raises it to 43.95 °C. The 3,776-triangle transported SST iteration did not converge and is excluded above. For the asymmetric developing flow, see [006 coupled helical planes](../006_coupled_plane_wrapped_pin/README.md), which keeps the independent axial coordinate.
