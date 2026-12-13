# 006 — Coupled axial-plane wrapped-pin solver

**Status:** planned experimental reduced solver; blocked on the accepted 005 reference.

![Coupled planes](case.svg)

Use exactly the physical inputs, turbulence model and transient forcing of 005. Solve transverse sections with three velocity components (u,v,w), then couple axial fluxes between sections. A collection of independent 2D in-plane solves cannot represent throughflow, axial momentum or continuity.

| Required coupling | Purpose |
|---|---|
| Mass and pressure | Conservative axial/transverse continuity and pressure coupling |
| Momentum | Advective and diffusive fluxes for all three components |
| Energy | Axial thermal transport and pin heat input |
| Turbulence variables | Consistent exchange/closure with reference 005 |
| Geometry | Direct Z-plane geometry; shared node correspondence when valid, conservative transfer otherwise |

## Numerical comparison

| Study | Evidence |
|---|---|
| Plane resolution | 33,65,129 candidate planes plus transverse refinement |
| Time resolution | Same converged time basis as 005, independent check |
| Accuracy | Interpolate onto common physical locations; compare pressure, velocity, wall temperature histories, mean/RMS and spectra where defined |
| Conservation | Net mass and total energy; per-plane and interface balance |
| Cost | Wall time, memory and error versus frozen 005 |

A diagnostic slice of an existing 3D mesh is not an independently generated 2D solver discretization. Reference 005 must be frozen before tuning the reduced solver. [Common inputs](../shared/wrappedPin.json) · [Case controls](case.json).
