# 009 — Transient turbulent interstitial channels

**Status: geometry and mesh verified locally; CFD reference pending.**

## Problem

![Geometry and boundary conditions](case.svg)

Seven Ø50.8 mm circular exclusions on triangular pitch, one central and six surrounding it. The fluid is the area inside the enclosing circle but outside the seven inner circles, extruded axially.

| Geometry | Value |
|---|---:|
| Inner diameter | 50.8 mm (2 in) |
| Triangular pitch | 51.8 mm |
| Inner-to-inner minimum gap | 1.0 mm |
| Outer inside diameter | 156.4 mm |
| Outer minimum gap | 1.0 mm |
| Length | 2 m |
| Fluid area | 5023.784 mm² |
| Hydraulic diameter | 12.493 mm |

**Flow / BCs:** Water with constant density 1000 kg/m³, viscosity 0.001 Pa·s, conductivity 0.6 W/(m·K), specific heat 4180 J/(kg·K). Inlet temperature 293.15 K; axial inlet U = 1 m/s × [1 + 0.15 x/R + 0.10 sin(2πt/1 s)], with R the outer radius; zero transverse inlet velocity. Outlet p = 0 Pa gauge. All walls no slip. Inner-wall heat flux 500 W/m² into the fluid; outer wall adiabatic. Nominal Re based on Dh = 12,493.

**Physics:** Transient incompressible turbulent flow, heat transfer, lateral redistribution and narrow-gap mixing; mesh generation on a multiply connected cross-section. Proposed model is unsteady RANS k–ω SST, inlet turbulence intensity 5%, length scale 0.07 Dh; initialize from an independently converged mean-inlet steady solution. Model-dependent reference, not DNS.

## Mesh verification

Polygon-conforming triangular cross-section with eight tagged wall loops; layerwise extrusion into triangular prisms. Three cross-sections were generated and validated locally for connectivity, boundary edges, positive triangle areas and analytic area convergence.

| Target spacing (mm) | Axial layers | Section triangles | Implied prisms | Area error (%) |
|---:|---:|---:|---:|---:|
| 0.3333 | 100 | 89,964 | 8,996,400 | 0.006942 |
| 0.2500 | 150 | 160,099 | 24,014,850 | 0.003900 |
| 0.1667 | 200 | 360,799 | 72,159,800 | 0.001735 |

First prism and last wall-face layers were generated and checked. Full extrusions are represented implicitly; counts do not mean full volume meshes were allocated. These are geometric checks, **not flow-field convergence**. Local wall/gap refinement is needed to reduce the cell count.

## Reference solution

Pending 3D incompressible momentum/pressure, energy, turbulence and transient solver implementations. No CFD solution has been run or accepted. Require independent mesh and timestep convergence, appropriate wall resolution and turbulence treatment, periodic/statistical convergence, conservation and convergence of pressure loss, crossflow, velocity and temperatures. No experimental results yet.

Inputs: [case.json](case.json).

## Reproduce geometry verification

```bash
python -m pip install -e .
python benchmarks/009_transient_turbulent_interstitial_channels/run.py --output bundle-mesh-results
```

[Reusable geometry and mesher](../../src/numericalResearch/geometry/circularBundle.py) · [Mesh verification workflow](../../src/numericalResearch/benchmarks/bundleMeshStudy.py) · [Executed mesh results](meshVerification.json). Mesher executed in isolation; full package integration and CFD solver are not yet verified.
