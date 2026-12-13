# 003 — Nonuniform wall heating

**Purpose:** Local temperature prediction.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Same geometry and hydraulic boundaries as 001. Exterior wetted arcs assigned to A and B; constant heat flux 250 and 1000 W/m² respectively.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A/B: 0.12 / 0.08 m/s; T = 293.15 K. q″ = 250 / 1000 W/m². No slip, impermeable exterior walls; no buoyancy. Steady.

**Evaluate:** Local wall temperature, thermal mixing, peak temperature and energy balance.

**Status:** Proposed.
