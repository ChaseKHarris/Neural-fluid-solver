# 002 — Steady heated annulus

**Status:** analytical targets defined; numerical solver and convergence pending.

![Concentric annulus](case.svg)

| Input | Value |
|---|---:|
| Inner / outer radius | 3.81 / 8.00 mm |
| Length | 101.6 mm |
| Mean axial velocity | 0.05 m/s |
| Inlet bulk temperature | 293.15 K |
| Inner heat flux | 500 W/m² into fluid |
| Outer heat flux | 0 |
| Flow | Fully developed laminar, incompressible, no slip |

Constant water properties as case 000; no wire. This verifies the concentric fully developed reduction, not inlet development.

## Exact hand calculation

For pressure-gradient magnitude G, radius r, and radii a,b:

\[
u(r)=\frac{G}{4\mu}\left[b^2-r^2-
\frac{b^2-a^2}{\ln(b/a)}\ln(b/r)\right],
\]
\[
Q=\frac{\pi G}{8\mu}
\left[b^4-a^4-\frac{(b^2-a^2)^2}{\ln(b/a)}\right],
\quad \Delta T_b=\frac{2\pi a Lq''}{\rho c_p Q}.
\]

| Quantity | Analytical target |
|---|---:|
| Fluid area | 155.4583 mm² |
| Hydraulic diameter | 8.38 mm |
| Re | 419 |
| Volume flow | 7.772913×10⁻⁶ m³/s |
| Pressure drop | 3.44134 Pa |
| Heat input | 1.21610 W |
| Bulk temperature rise | 0.037429 K |

For the thermally developed radial profile θ=T−Tb, solve by one-dimensional quadrature:
\[
(r\theta')' = r(\rho c_p/k)u\,dT_b/dz,\quad
\theta'(a)=-q''/k,\quad \theta'(b)=0,\quad
\int_a^b ru\theta\,dr=0.
\]
This defines an independent analytical profile and inner-wall temperature target; report them when evaluated.

## Planned numerical evidence

| Study | Candidate levels / outputs |
|---|---|
| Radial mesh | 16,32,64,128 cells; positive annular measures, radial convergence |
| Results | u(r), θ(r), Δp, Tw−Tb, heat and mass balance |
| Comparison | Exact momentum, bulk heat balance and radial thermal quadrature |

[Inputs](case.json). No numerical reference yet.
