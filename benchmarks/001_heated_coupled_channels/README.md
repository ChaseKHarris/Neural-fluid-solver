# 001 — Heated coupled channels

**Purpose:** Laminar crossflow and thermal transport.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Union of two Ø1 mm circular fluid domains, L = 200 mm; center spacing 0.994987 mm, open chord 0.1 mm. Uniform axial inlet velocities on the two half-domains; common outlet p = 0 Pa gauge. Uniform inlet temperature.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). A: 0.12; B: 0.08 m/s; T = 293.15 K. q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Steady.

**Evaluate:** 3D pressure/velocity/temperature fields, lateral mass flux versus z, channel flow redistribution, wall temperature, conservation.

**Status:** Specified; full 3D solver and conforming geometry support not yet implemented.

## Reference acceptance

Resolve both circular lobes and the opening; use nominal diameter resolutions 16/24/36/54, opening resolutions 4/6/9/14 and axial divisions 100/150/225/338, with systematic refinement. Require successive/extrapolated uncertainty ≤0.5% for pressure drop and bulk temperature rise, ≤1% for integrated crossflow and wall temperature, ≤2% for transverse velocity. Mass and energy imbalance ≤0.01% and 0.1%. Compare fields on common physical samples, normalize temperature by rise and crossflow by a nonzero scale. For direct steady solution no temporal refinement; if transient integration is used, check settling and repeat with smaller steps. Do not designate a numerical reference until the checks pass.

**Blocked:** maintained source has sparse linear algebra but no connected fluid mesh, multidimensional incompressible momentum/continuity assembly, or thermal transport/physical BC assembly. No results have been computed for this case.
