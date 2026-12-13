# 004 — Steady heated wrapped pin

**Status:** planned 3D steady laminar-equation benchmark; no CFD result.

![Wrapped pin](../shared/wrappedPin.svg)

| Input | Value |
|---|---|
| Pin / wire diameter | 7.62 / 1.5 mm |
| Duct ID / length / wire lead | 16 / 101.6 / 101.6 mm |
| Junction | 0.15 mm overlap, 50% primary fill |
| Inlet | Mean axial speed 0.6 m/s, T=293.15 K |
| Outlet | Gauge pressure 0 |
| Pin | No slip, inward heat flux 500 W/m² |
| Wire / duct | No slip, adiabatic |
| Fluid | Same constant-property incompressible water |

The higher common speed is selected for the later turbulent comparison: bare-annulus Re≈5028; actual wired hydraulic diameter differs. Steady laminar equations are a numerical comparison at this forcing, not proof that physical flow remains laminar or steady. If no steady solution converges, record the failure rather than force acceptance; any lower-speed auxiliary run must be labeled separately. Geometry is periodic but inlet/outlet flow is not assumed periodic.

## Approximate hand checks

| Quantity | Comparison basis |
|---|---|
| Pressure drop | Bare-annulus fully developed relation from 002, evaluated at the actual wired volume flow; ignores wire resistance and entrance effects |
| Bulk heat rise | Qheat/(ṁcp) for negligible diffusive inlet/outlet heat flux; use actual exposed pin area, not nominal full circumference |
| Wall temperature | Bare-annulus radial temperature profile as a scale, not exact local wire-junction prediction |
| Conservation | Net mass and complete energy fluxes including axial diffusion |

## Mesh / results plan

| Item | Required evidence |
|---|---|
| Mesh | Fixed-ray prisms; at least three related circumferential, gap and axial resolutions; verify wall and gap geometry |
| Quality | qmin, q01, bad fraction, Jacobian, 2D hotspot maps; inflation anisotropy assessed separately |
| Convergence | Pressure drop, velocity profiles, pin wall temperature and thermal balance |
| Results | Sections at several wire phases, axial velocity/crossflow, pin temperature map and approximate comparisons |

[Common physical inputs and proposed mesh levels](../shared/wrappedPin.json) · [Case controls](case.json). No mesh accepted for this single-pin case yet.
