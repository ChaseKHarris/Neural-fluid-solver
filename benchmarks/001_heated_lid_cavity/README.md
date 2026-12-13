# 001 — Transient heated lid-driven cavity

**Status:** specified; initial incompressible transient 2D flow and energy solver implemented and tested on canonical small cases; this benchmark has not yet run.

![Cavity boundary conditions](case.svg)

| Input | Value |
|---|---|
| Square side | 10 mm, unit out-of-plane depth |
| Fluid | Water: ρ=1000 kg/m³, μ=0.001 Pa·s, k=0.6 W/(m·K), cp=4180 J/(kg·K) |
| Lid | U0=0.01 m/s; smooth sin² profile, 0.1 s startup ramp |
| Bottom / top | Uniform inward q″=500 W/m² / fixed 293.15 K |
| Other walls | No slip, adiabatic sides |
| Initial | Fluid at rest, 293.15 K; gravity/buoyancy disabled |
| Reference scales | Re=100 (peak lid speed), Pr≈6.97, thermal diffusion time 696.7 s |

## Hand checks

A moving heated cavity has no general closed-form coupled velocity/temperature transient. First verify the zero-lid pure conduction limit on the identical geometry and thermal BCs. For y measured upward from the heated bottom,

$
\alpha=k/(\rho c_p),\quad
\lambda_n=(n+\tfrac12)\pi/L,\quad
T(y,t)-T_0=\frac{q''(L-y)}{k}
-\frac{2q''}{kL}\sum_{n=0}^{\infty}
\frac{\cos(\lambda_n y)}{\lambda_n^2}e^{-\alpha\lambda_n^2t}.
$

| Quantity | Analytical target |
|---|---:|
| Thermal diffusivity | 1.43541×10⁻⁷ m²/s |
| Long-time bottom temperature rise, zero lid | 8.3333 K |
| Early-time bottom rise at 10 s, zero lid (semi-infinite approximation) | 1.1266 K |
| Full cavity energy balance per unit depth | dE/dt = q″L − Qtop |
| Net mass flux | 0 |

Then restore the lid, compare conservation and field convergence; report centerline velocities, vortex position, wall temperatures and heat transfer. Do not compare the advective transient to the conduction-only curve as an exact solution.

## Planned numerical evidence

| Study | Candidate inputs / outputs |
|---|---|
| Spatial | 32², 64², 128² cells; shape / resolution, velocity and temperature convergence |
| Temporal | Δt=0.01, 0.005, 0.0025 s; common physical times through 10 s, extend as needed |
| Results | XY velocity vectors, temperature contours, wall histories, energy imbalance |

[Inputs](case.json). No numerical results or convergence claimed. Use a common pressure gauge and compatible lid/wall corners.
