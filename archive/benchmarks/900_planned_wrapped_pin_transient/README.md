> **Retired plan — formerly benchmark 005.** No runner, mesh or CFD results existed. Its objectives are superseded by the [007 transient comparison](../../../benchmarks/007_pod_wrapped_pin/README.md) and [008 local-cooling reference](../../../benchmarks/008_single_pin_cooling_reference/README.md). Retained as historical evidence only.

# 005 — Transient turbulent heated wrapped pin

**Status:** the initial steady three-closure comparison uses the common revised circular-duct geometry and is implemented in [004](../../../benchmarks/004_heated_wrapped_pin/README.md). The transient reference and spatial/time convergence studies remain pending.

![Same wrapped-pin geometry](../../../benchmarks/shared/wrappedPin.svg)

| Shared with 004 | Changed in 005 |
|---|---|
| Geometry, fluid properties, inlet/outlet and thermal BCs | Enable transient integration and turbulence closure |
| Physical wall IDs | Add turbulence wall treatment and initialization |
| Mesh convergence principles | Add timestep and statistical convergence |

Candidate closure: URANS k–ω SST with inlet intensity 5% and length scale 0.07 hydraulic diameter; implemented in the initial solver as SST-2003m; not yet validated against canonical turbulence reference data. The forcing is unchanged from 004; no imposed oscillatory inlet is added. Initialize from 004 if a steady solution exists. A transient calculation under steady forcing may settle; URANS does not resolve all turbulent fluctuations. Model/resolve thermal fluctuation quantities explicitly before claiming physical fluctuation predictions.

## Reference acceptance

| Check | Required evidence |
|---|---|
| Spatial | At least three qualified meshes, wall treatment and y+ checks |
| Temporal | Candidate Δt 1, 0.5, 0.25 ms; revise for stability/accuracy |
| Statistics | Startup exclusion, averaging window, sampling uncertainty and stationarity |
| Hand checks | Mass/energy balance; bare-annulus scale from 002, not a turbulent exact solution |
| Results | Time histories and mean/RMS pin temperatures, pressure loss, velocity and crossflow, resolved temperature spectra where supported |
| Freeze | Case, mesh, closure, discretization, time settings, fields and statistics for 006 |

[Common physical inputs](../../../benchmarks/shared/wrappedPin.json) · [Case controls](case.json). No CFD result or claimed reference.
