> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 002 — Heated annular flow

**Status: preliminary, not mesh/time converged.** Seven completed transient runs; fine SST timed out. This publishes the actual previous local study without claiming a qualified reference.

![Executed geometry](case.svg)

| Input | Executed study |
|---|---:|
| Pin OD / duct ID | 7.62 / 16 mm |
| Length | 25.4 mm |
| Inner heat flux | 5000 W/m² |
| Nominal mean speed | 0.05 m/s |
| Fluid | ρ=1000 kg/m³, μ=0.001 Pa·s, k=0.6 W/(m·K), cp=4180 J/(kg·K) |
| Inlet | Analytical developed velocity profile, T=293.15 K |
| Outlet | Zero normal modified-pressure traction |
| Initial | Analytical velocity and linear pressure, uniform temperature |
| Models / duration | Laminar and SST URANS; 1 s |

The executed case shortened the original 101.6 mm domain and increased the original 500 W/m² heat flux; the original proposed inputs remain in [plannedFullLength.json](plannedFullLength.json). These are not interchangeable cases. The inlet velocity profile is not normalized to the discrete mesh area, so the integrated inlet flow changes with mesh refinement.

## Hand checks

For a,b the inner/outer radii, G the pressure gradient and U the mean axial velocity,

$$G=\frac{8\mu U}{a^2+b^2-(b^2-a^2)/\ln(b/a)},$$

$$u(r)=\frac{G}{4\mu}\left[b^2-r^2-\frac{b^2-a^2}{\ln(b/a)}\ln(b/r)\right].$$

| Nominal developed-flow quantity | Value |
|---|---:|
| Re based on hydraulic diameter | 419 |
| Pressure drop | 0.860336 Pa |
| Mean speed | 0.05 m/s |
| Mass flow | 0.007772913 kg/s |
| Steady outlet bulk rise, q″2πaL/(ṁcp) | 0.093573 K |

Steady energy-balance values are limits, not exact transient temperature targets. Actual discrete inlet flow and heated wall area differ from nominal quantities. The reported bulk-temperature metric uses the product of triangle nodal means, not exact uT quadrature; recompute for qualification.

## Mesh quality and sensitivity

| Mesh | Radial / angular / axial subdivisions | Nodes | Prisms | Minimum q / q01 | Min scaled Jacobian |
|---|---|---:|---:|---:|---:|
| coarse | 2 / 16 / 4 | 240 | 256 | 0.47739 / 0.47739 | 0.94188 |
| medium | 3 / 24 / 6 | 672 | 864 | 0.48437 / 0.48437 | 0.93274 |
| fine | 4 / 28 / 7 | 1120 | 1568 | 0.45786 / 0.45786 | 0.92548 |

All completed meshes have positive Jacobians and no cells below q=0.05. The angular/radial/axial spacings are not refined by one constant ratio.

| Run | Outlet U (m/s) | Bulk rise (K) | Mean inner wall rise (K) | Mean Δp (Pa) | RMS div (1/s) |
|---|---:|---:|---:|---:|---:|
| laminar_coarse_0.25 | 0.037580 | 0.162944 | 0.875297 | 0.826492 | 0.20480 |
| laminar_medium_0.25 | 0.044488 | 0.106989 | 1.300106 | 0.816669 | 0.17485 |
| laminar_fine_0.25 | 0.046901 | 0.088136 | 1.708145 | 0.820366 | 0.13414 |
| laminar_medium_0.5 | 0.044488 | 0.097252 | 1.200742 | 0.812546 | 0.18118 |
| sst_coarse_0.25 | 0.037580 | 0.162531 | 0.867499 | 0.838714 | 0.20834 |
| sst_medium_0.25 | 0.044488 | 0.106881 | 1.289135 | 0.822160 | 0.17615 |
| sst_medium_0.5 | 0.044488 | 0.097129 | 1.190145 | 0.818312 | 0.18259 |

![Velocity mesh sensitivity](plots/mesh-velocity.svg)
![Bulk temperature mesh sensitivity](plots/mesh-bulkTemperature.svg)
![Wall temperature mesh sensitivity](plots/mesh-wallTemperature.svg)
![Pressure mesh sensitivity](plots/mesh-pressure.svg)

Laminar fine/medium differences relative to fine: outlet U 5.15%, bulk rise 21.4%, wall rise 23.9%. SST has only two spatial levels. Medium laminar timestep halving changes bulk rise 9.1% and mean wall rise 7.6%. Neither model is qualified. The prior statement that the mesh convergence was clear should be understood as a refinement trend only. Nonlinear updates below 1e−4 are not discretization convergence.

## Evolution and model differences

![Velocity history](plots/history-velocity.svg)
![Bulk rise history](plots/history-bulkTemperature.svg)
![Wall rise history](plots/history-wallTemperature.svg)
![Pressure history](plots/history-pressure.svg)

![Axial velocity difference](plots/velocityDifference.svg)
![Temperature difference](plots/temperatureDifference.svg)

Difference plots use actual angular-mean ring data at all 7 axial planes, 4 radial levels, and 4 saved times, with a common signed scale. Axisymmetric differences vary negligibly with angle. Plots are interpolated displays of those nodes; they do not show additional solved points. Full nodal vector differences are summarized separately in JSON.

| Time (s) | Max vector velocity difference (m/s) | Max temperature difference (K) |
|---:|---:|---:|
| 0.25 | 9.61975e-5 | 0.00545505 |
| 0.5 | 1.09591e-4 | 0.01002986 |
| 0.75 | 1.12137e-4 | 0.01352068 |
| 1 | 1.11713e-4 | 0.01631777 |

At 1 s the common-mesh relative nodal L2 differences are 0.1003% for velocity and 0.9300% for temperature rise. This is **agreement between models, not evidence of accuracy**.

Temperature falls below the initial/inlet value in all seven runs (medium laminar minimum rise −0.2475 K; fine laminar −0.2340 K), inconsistent with the heated-only continuum problem. This identifies a numerical boundedness issue. Resolve thermal oscillations, enforce consistent integrated inlet flow, refine the radial/axial/temporal mesh, improve conservation diagnostics and complete fine SST before acceptance.

## Reproduce / data

```bash
python benchmarks/002_heated_annulus/run.py
# Retry the unfinished fine SST case explicitly:
python benchmarks/002_heated_annulus/run.py
```

Set `CASES = ["sst_fine_0.25"]` in the script to run only that case.

[Executed inputs](case.json) · [Histories CSV](histories.csv) · [Compact results](resultsSummary.json) · [Ring fields](ringFields.json).

Repository evidence is compact, rounded from the seven local runs. Original binary NPZ snapshots and GIF animations remain in the separate downloadable archive; the runner regenerates NPZ snapshots and numerical histories. SVG panels preserve the time-dependent difference information in the repository. No new numerical runs were performed in this publication commit.
