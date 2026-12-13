# 008 — Conjugate heat transfer

**Purpose:** Solid-fluid thermal coupling.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Fluid geometry of 001 surrounded by a 0.1 mm solid offset shell, excluding openings and inlet/outlet faces. Solid k = 15 W/(m·K); axial solid ends adiabatic. Continuity of T and normal heat flux at fluid-solid interface; fluid outlet p = 0 Pa.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A/B: 0.12 / 0.08 m/s; T = 293.15 K. Outer solid q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Steady.

**Evaluate:** Interface heat flux, solid/fluid temperature fields, maximum solid temperature and global energy balance.

**Status:** Proposed; coupled solid thermal solver needed.
