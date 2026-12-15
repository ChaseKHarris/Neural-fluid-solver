> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 001 — Transient heated lid-driven cavity

**Status:** executed 13 simulations (520 accepted physical timesteps). Laminar and SST URANS pass a defined practical convergence screen at t=2.5, 5, 7.5 and 10 s. Not an experimental or turbulent-physics validation, nor a qualification of the initial lid ramp.

![Boundary conditions](case.svg)

| Input | Value |
|---|---|
| Square side | 10 mm, unit depth |
| Liquid | ρ=1000 kg/m³, μ=0.001 Pa·s, conductivity=0.6 W/(m·K), cp=4180 J/(kg·K) |
| Lid | 0.01 sin²(πx/L)(1−exp(−t/0.1)) m/s |
| Bottom / top | Inward heat flux 500 W/m² / fixed 293.15 K |
| Other walls | No slip; adiabatic sides |
| Initial state | Fluid at rest, 293.15 K, no buoyancy |
| Model | Laminar or SST-2003m URANS; identical physical inputs |
| Scales | Re=100 (peak lid speed), Pr=6.97, L²/α=696.7 s |

SST initially uses k=3.75e−7 m²/s² and omega from the 5% intensity and 0.07L length-scale convention. All walls have k=0 and the solver's mesh-dependent omega wall condition. This low-Re case tests closure integration and laminar-limit behavior, not developed turbulence.

## Hand calculations

| Quantity | Hand estimate | Computed (selected 48, 0.25 s) |
|---|---:|---:|
| Zero-lid wall rise at 10 s | 1.126578 K | 1.122346 K (−0.376%) |
| Mean fluid rise, negligible top loss | 0.119617 K | 0.119447 / 0.119446 K (laminar / URANS) |
| Approximate RMS speed, unconstrained Stokes diffusion | 2.79936 mm/s | 1.866125 / 1.866133 mm/s |
| Closed cavity net volume flux | 0 | < 1e−30 m²/s |

Thermal diffusivity α = k/(ρcp). At 10 s the thermal penetration scale sqrt(αt)=1.198 mm is small relative to L. The semi-infinite stationary-wall solution gives

$$\Delta T_w=\frac{2q''}{k}\sqrt{\frac{\alpha t}{\pi}}.$$

Energy balance, neglecting top heat loss, gives

$$\overline{\Delta T}=\frac{q''t}{\rho c_p L}.$$

For a rough momentum scale, use the infinite-depth impulsively moving wall solution with the prescribed spatial lid amplitude, u ≈ U0 sin²(πx/L) erfc(d/(2 sqrt(νt))), where d is distance from lid. Integrating its square over the finite cavity gives RMS 2.79936 mm/s. It ignores return flow, side-wall confinement, pressure, ramp and advection, so the ~33% lower computed RMS is a scale comparison, not an error acceptance test. No exact general solution exists for the heated moving cavity. The stationary lid check uses the same thermal BCs and solver, with zero velocity. The late-time exact stationary wall rise is 8.333 K.

![Wall history](plots/wallHistory.svg)

## Mesh quality

| Subdivisions per side | Triangles | Nodes | Edge spacing (mm) | q min / q01 | q < 0.05 |
|---:|---:|---:|---:|---:|---:|
| 12 | 288 | 169 | 0.833333 | 0.866025 / 0.866025 | 0% |
| 24 | 1152 | 625 | 0.416667 | 0.866025 / 0.866025 | 0% |
| 48 | 4608 | 2401 | 0.208333 | 0.866025 / 0.866025 | 0% |

Right-isosceles conforming triangles, positive areas, one connected region and exact rectangular boundaries. Uniform geometry has no shape hotspots. The linear FE solver uses the same element type and unchanged physical inputs at all levels.

## Spatial convergence — fixed dt=0.25 s

At 10 s, rises are relative to 293.15 K; velocity is area-weighted RMS. Divergence is the quadrature RMS of div(u).

| Model | N | dt (s) | Mean wall rise (K) | Max wall rise (K) | Mean fluid rise (K) | RMS speed (mm/s) | RMS div (1/s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Laminar | 12 | 0.25 | 1.091780 | 1.216639 | 0.119543 | 1.899383 | 0.33318 |
| Laminar | 24 | 0.25 | 1.102027 | 1.202164 | 0.119460 | 1.871505 | 0.18314 |
| Laminar | 48 | 0.25 | 1.104442 | 1.199136 | 0.119447 | 1.866125 | 0.09451 |
| SST URANS | 12 | 0.25 | 1.091764 | 1.216679 | 0.119543 | 1.899389 | 0.33318 |
| SST URANS | 24 | 0.25 | 1.102002 | 1.202194 | 0.119459 | 1.871512 | 0.18314 |
| SST URANS | 48 | 0.25 | 1.104413 | 1.199158 | 0.119446 | 1.866133 | 0.09451 |

![Spatial refinement](plots/space.svg)

| Final field RMS change | 12→24 laminar / SST | 24→48 laminar / SST |
|---|---:|---:|
| Velocity | 8.141 / 8.141% | 2.318 / 2.318% |
| Temperature rise | 2.749 / 2.749% | 0.654 / 0.654% |
| Mean-removed modified pressure | 11.119 / 11.119% | 3.000 / 3.000% |

Fields evaluated by piecewise linear interpolation on a common 96×96 midpoint grid. Relative norm uses the finer solution. Temperature is compared as rise, not absolute Kelvin; pressure mean removed to avoid gauge effects. At the earlier comparison times, largest fine-pair changes are 2.60% velocity, 1.64% temperature and 3.25% pressure. Centerline return speed changes by 1.02% at 10 s; the principal mean wall/peak wall/mean fluid/RMS speed outputs change by <0.29%. Observed mean wall spatial order ≈2.086, conditional Richardson/GCI fine estimate ≈0.084% (fixed timestep only, assuming asymptotic behavior). It is not a bound on all spatial errors.

## Temporal convergence

Three levels on N=24; additional two-level check on N=48.

| Model | N | dt (s) | Mean wall rise (K) | Max wall rise (K) | Mean fluid rise (K) | RMS speed (mm/s) | RMS div (1/s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Laminar | 24 | 0.5 | 1.097712 | 1.197397 | 0.119350 | 1.870163 | 0.18314 |
| Laminar | 24 | 0.25 | 1.102027 | 1.202164 | 0.119460 | 1.871505 | 0.18314 |
| Laminar | 24 | 0.125 | 1.104185 | 1.204511 | 0.119509 | 1.872524 | 0.18321 |
| SST URANS | 24 | 0.5 | 1.097681 | 1.197418 | 0.119349 | 1.870169 | 0.18314 |
| SST URANS | 24 | 0.25 | 1.102002 | 1.202194 | 0.119459 | 1.871512 | 0.18314 |
| SST URANS | 24 | 0.125 | 1.104161 | 1.204545 | 0.119508 | 1.872532 | 0.18321 |
| Laminar | 48 | 0.25 | 1.104442 | 1.199136 | 0.119447 | 1.866125 | 0.09451 |
| Laminar | 48 | 0.5 | 1.100122 | 1.194944 | 0.119339 | 1.864888 | 0.09452 |
| SST URANS | 48 | 0.25 | 1.104413 | 1.199158 | 0.119446 | 1.866133 | 0.09451 |
| SST URANS | 48 | 0.5 | 1.100088 | 1.194956 | 0.119337 | 1.864894 | 0.09452 |

![Three timestep levels](plots/time24.svg)

![Fine mesh timestep comparison](plots/time48.svg)

On N=24, halving dt from 0.5→0.25→0.125 s decreases final mean wall change from 0.392% to 0.195%; first-order behavior consistent with backward Euler. On N=48, 0.5→0.25 s yields final mean wall change 0.391% and temperature-field RMS change 0.631–0.632%. At t≥2.5 s all fine-grid timestep field changes are ≤2.085%. Pressure final time24 fine-pair change increases slightly (0.120→0.128%), so no monotonic order claim for pressure in time. The coarse timestep is not suitable to qualify the 0.1 s startup ramp.

## Selected solution and model comparison

Use N=48 and dt=0.25 s for the **10 s late-transient benchmark comparison**. Screening criteria used here: primary final scalar changes <1%, spatial field changes <5%, fine-grid temporal field changes <2.5% at the four sample times, estimated final energy error <1%. These are engineering screening tolerances chosen for this case, not universal accuracy limits.

![Sampled actual velocity and temperature fields](plots/fields.svg)

![Bottom-wall temperature profile](plots/wallProfile.svg)

| Quantity at 10 s | Laminar | SST URANS |
|---|---:|---:|
| Mean wall T (K) | 294.254441857 | 294.254413465 |
| Maximum wall T (K) | 294.349136388 | 294.349157925 |
| Mean fluid T (K) | 293.269446943 | 293.269446069 |
| RMS speed (mm/s) | 1.866124978 | 1.866133127 |
| Pressure range (Pa) | 0.021943789 | 0.021943833 |
| Absolute estimated energy imbalance (%) | 0.011921 | 0.011964 |
| Max nonlinear iterations / step | 7 | 23 |
| Max normalized update over all steps | 1.94e−6 | 1.93e−6 |
| Max turbulence floor activations in a step | 0 | 487 |

At 10 s model-to-model relative RMS differences are 0.001026% velocity and 0.007313% temperature rise. The SST mean k decays to 1.01e−12 m²/s²; maximum eddy viscosity 8.89e−13 m²/s (molecular viscosity 1e−6 m²/s). Turbulence-floor activation is reported rather than hidden. The cavity is effectively laminar by the comparison times. Energy imbalance uses stored internal heat plus estimated cumulative molecular conductive flux at the top from owner-element gradients, not an exact discrete conservation residual. Net boundary flux vanishes, but local divergence is nonzero and decreases with mesh refinement. SST closure-variable convergence itself is not established; wall omega scales with mesh spacing.

## Reproduction

```bash
python benchmarks/001_heated_lid_cavity/run.py
```

Set `SUMMARIZE_ONLY = True` in the script to summarize existing results.

The reusable runner uses `IncompressibleSolver` directly, with nonlinear tolerance 2e−6 and full Picard updates. Each case exports JSON histories, NPZ fields at four common times, and quality/energy diagnostics; summary generates field plots and comparisons. The repository figures show the executed compact data (sampled field display and laminar refinement curves; the SST curves nearly overlap). All thirteen runs used local solver files with matching Git blob hashes from commit 16df98735ca2b13a7741466204b66ba874edf689. Full precision archives are generated by the runner. No full repo CI run or experimental comparison. No claim of turbulent validation, exact local mass conservation, or arbitrary-time convergence.

[Inputs](case.json) · [Numerical summary](resultsSummary.json) · [CSV](results.csv) · [Solver API](../../src/numericalResearch/solvers/README.md)
