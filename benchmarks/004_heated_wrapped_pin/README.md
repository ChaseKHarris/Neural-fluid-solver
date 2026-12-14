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
