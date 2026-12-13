# 006 — Turbulent coupled channels

**Purpose:** Turbulent crossflow and mixing.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Same coupled geometry as 001; nominal Re = 6000 and 4000. Specify turbulent inlet statistics/precursor, outlet pressure, wall treatment and averaging protocol.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A/B: 6 / 4 m/s; T = 293.15 K. q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Statistically steady.

**Evaluate:** Mean and fluctuating fields, interchannel transport, turbulence-model sensitivity and statistical convergence.

**Status:** Proposed; turbulence closure and statistical verification needed.
