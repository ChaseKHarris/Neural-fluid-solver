# 007 — Transient inlet conditions

**Purpose:** Temporal response.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Same geometry as 001; 1 Hz sinusoidal inlet perturbation, T inlet = 293.15 K. Initialize from the steady 001 solution, common p = 0 Pa outlet.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A: 0.12 + 0.02 sin(2πt) m/s; B: 0.08 m/s. q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Transient.

**Evaluate:** Amplitude/phase, time-dependent crossflow, thermal response, temporal and spatial convergence.

**Status:** Proposed; requires steady and transient coupled-flow capabilities.
