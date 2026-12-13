# 003 — Stepped heated annulus

**Status: planned only; not solved.**

![Localized annular constriction](case.svg)

Insert a short increase in pin diameter (decrease in annular flow area), followed by a return to the original pin diameter. This isolates abrupt acceleration, separation, recirculation and recovery before adding helical wire geometry. The constriction may increase turbulence production; it does not guarantee sustained turbulence at low Reynolds number.

| Parameter | Proposed baseline |
|---|---|
| Pin OD / duct ID | 7.62 / 16 mm |
| Domain length | Match the subsequently accepted 002 reference |
| Step | Local pin OD increase; step diameter, length and axial location to be selected before running |
| Thermal BCs | Match accepted 002; specify heat flux separately on radial shoulder faces |
| Solvers | Transient laminar and SST URANS on identical meshes/forcing |
| Geometry | Sharp contraction and expansion; exact shoulder planes, no artificial ramp unless explicitly studied |
| Acceptance | Three spatial and time levels, local mass/energy balance, pressure loss, wall temperature, velocity and temperature difference fields |

Hand estimates: continuity U₂/U₁=A₁/A₂, hydraulic diameters and local Reynolds numbers; contraction/expansion pressure-loss scales and exposed-area heat input. These are approximate, not exact separated-flow solutions. No numerical results yet. Baseline 002 must be qualified first.
