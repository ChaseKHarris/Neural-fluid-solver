# 004 — Varying channel geometry

**Purpose:** Geometric sensitivity.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Two Ø1 mm channels, L = 200 mm; opening chord varies smoothly as w(z) = 0.1 mm × [1 + 0.5 sin(2πz/L)]. Centers move symmetrically about the midplane, spacing sqrt(D²−w²). Common outlet pressure.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A/B: 0.12 / 0.08 m/s; T = 293.15 K. q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Steady.

**Evaluate:** Pressure drop, lateral flow redistribution, sensitivity to geometry, local velocity and wall temperature.

**Status:** Proposed.
