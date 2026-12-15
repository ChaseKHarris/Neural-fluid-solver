> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 003 — Stepped heated annulus

## Implementation example

`run.py` is the current explicit compact 3D prism benchmark. Geometry, mesh, material, closure, boundary convention, solver tolerances, timestep, output sampling and plots are defined in the file itself. Set `MODE = "sst"` for the SST study (the default is laminar), then run `python benchmarks/003_stepped_annulus/run.py`. Set `BACKEND = "graded"`, `DIMENSION = 2` for meridional triangles, or `DIMENSION = 3` for unrestricted prisms; set `BACKEND = "periodic"` for the original rotational restriction. The default is compact periodic. All use the same direct source APIs in this run file. The historical 5,000 W/m² orthogonal finite-volume runner remains independently available in `orthogonal/run.py`; all historical evidence is retained. Case JSON files are historical evidence, not an input dependency for the current runner.

**Latest:** [2,027,520-prism-equivalent 3D study](graded/refined/next/README.md). Both closures completed; thermal spatial convergence remains open.

**Latest extension:** [refined periodic 3D solution](graded/refined/README.md), 12 runs, 366,912 full-circle-equivalent prisms; thermal reference not yet accepted.

## Higher-flux graded 2D and 3D extension

**Latest study:** [triangular and full-circumference prism comparison](graded/README.md). Heat flux increased to 20,000 W/m²; 26 completed runs. See the linked report for inflation, spatial and temporal sensitivity, matched dimensional differences, and numerical limitations. Thermal reference convergence remains open.

## Original orthogonal-grid study

**Status: 14 executed runs / 1,700 timesteps; preliminary.** Pressure and velocity show a refinement trend, but thermal spatial convergence has not passed. No experimental validation or accepted reference claimed.

![Geometry](case.svg)

| Input | Value |
|---|---|
| Pin radius / duct radius / step radius | 0.3 / 0.5 / 0.4 in (7.62 / 12.70 / 10.16 mm) |
| Axial length | 25.4 mm |
| Step | 10.16–15.24 mm; length 5.08 mm; sharp shoulders |
| Liquid | 1000 kg/m³, 0.001 Pa·s, 0.6 W/(m·K), 4180 J/(kg·K) |
| Inlet | Developed profile normalized to exact mean speed 0.05 m/s; T=293.15 K |
| Outlet | Zero modified pressure; natural diffusive outflow; incoming backflow values zero (temperature rise, velocity, k, omega) |
| Pin and shoulders | No slip, inward flux 5000 W/m²; duct no slip / adiabatic |
| Initial | Rest, T=293.15 K; SST k/omega initialized from 5% intensity and 0.07Dh scale |
| Duration | 1 s; laminar and SST-2003m URANS |

Length, heat flux and speed retained from the executed 002 study; centered step length selected for this case. **Different backend from 002:** axisymmetric no-swirl finite-volume method, not the general 3D prism finite element solver. Exact cylindrical cell volumes and face areas; all step surfaces aligned. Reuses the existing SST coefficient class, including hoop strain. First-order upwind transport, backward Euler with lagged coefficients, one incremental pressure projection per step and sparse LU. This method cannot represent azimuthal instabilities. No nonlinear iterative residual qualification; local flux balance is checked.

## Hand calculations

| Quantity | Estimate |
|---|---:|
| Area reduction | 43.75% |
| Flow rate | 1.621464e−5 m³/s |
| Mean throat speed | 0.088889 m/s |
| Re upstream / throat | 508 / 451.56 |
| Heated area, including both shoulders | 0.001580927 m² |
| Heat input | 7.904637 W |
| Steady outlet bulk rise Qheat/(rho Q cp) | 0.116627 K |
| Developed-segment friction, sum of exact annular G L | 1.309614 Pa |
| Approx. sudden expansion loss, rho(U2−U1)²/2 | 0.756173 Pa |

Continuity gives U2/U1=(b²−a²)/(b²−c²)=16/9. The segment pressure estimate uses the annular fully developed gradient from 002, neglecting contraction loss, developing profiles and recirculation. Friction plus expansion scale =2.06579 Pa, versus about 4.28 Pa computed at 1 s. This factor-of-two difference is not an accuracy validation: the domain is short, flow is developing and the contraction estimate is incomplete. Outlet bulk rise at 1 s is not the steady heat-balance limit; heat is still accumulating. Reynolds numbers are low; a constriction does not guarantee developed turbulence. This is a laminar-versus-closure comparison, not a turbulent validation.

## Mesh sensitivity (dt=0.01 s)

| Radial × axial cells before solid mask | Fluid control volumes | Meridional aspect | Cell spacing (mm) |
|---|---:|---:|---:|
| 8×40 | 288 | 1 | 0.635 |
| 16×80 | 1,152 | 1 | 0.3175 |
| 32×160 | 4,608 | 1 | 0.15875 |
| 64×320 | 18,432 | 1 | 0.079375 |

All exact annular volumes positive; orthogonal square meridional cells, no skew; no tetrahedral or prism shape metric applies. The step is exact at every level. Spatial refinement ratio two in both coordinates.

| Model | Radial cells | Inlet mean p* (Pa) | Outlet rise (K) | Mean reconstructed wall rise (K) | Peak wall rise (K) | RMS speed (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| laminar | 8 | 3.69857 | 0.088574 | 3.19532 | 4.04282 | 0.064091 |
| laminar | 16 | 4.16556 | 0.068520 | 2.47645 | 5.61169 | 0.066006 |
| laminar | 32 | 4.26805 | 0.052321 | 2.52562 | 6.29802 | 0.067403 |
| laminar | 64 | 4.27678 | 0.044340 | 2.66392 | 6.60439 | 0.067926 |
| sst | 8 | 3.71555 | 0.088772 | 3.15308 | 4.03313 | 0.064068 |
| sst | 16 | 4.17778 | 0.068805 | 2.47156 | 5.61108 | 0.065975 |
| sst | 32 | 4.27656 | 0.052602 | 2.52232 | 6.29837 | 0.067365 |
| sst | 64 | 4.27903 | 0.044676 | 2.66010 | 6.60463 | 0.067875 |

![Pressure convergence](plots/mesh-pressure.svg)
![Outlet thermal sensitivity](plots/mesh-outletTemperature.svg)
![Wall thermal sensitivity](plots/mesh-wallTemperature.svg)
![Peak thermal sensitivity](plots/mesh-peakWall.svg)
![Velocity sensitivity](plots/mesh-velocity.svg)
![Full field refinement](plots/fieldConvergence.svg)

Fine/coarser fields compared by exact volume-weighted restriction of fine-cell values onto coarse cells. Relative RMS uses restricted fine solution. 32→64 changes: laminar velocity 3.425%, temperature 9.584%; SST velocity 3.343%, temperature 9.562%. Final laminar pressure changes 0.204%, outlet rise 18.00%, mean wall rise 5.19%, peak wall rise 4.64% (relative to fine). Thermal mesh sensitivity remains unacceptable. No GCI for a nonmonotonic wall mean. Wall temperature is a face reconstruction from the adjacent cell effective diffusivity and prescribed flux, not a directly solved wall degree of freedom.

## Timestep sensitivity

| Radial cells | dt (s) | Laminar p* | Laminar mean wall rise | SST p* | SST mean wall rise |
|---:|---:|---:|---:|---:|---:|
| 16 | 0.02 | 4.14749 | 2.46776 | 4.15972 | 2.46289 |
| 16 | 0.01 | 4.16556 | 2.47645 | 4.17778 | 2.47156 |
| 16 | 0.005 | 4.18859 | 2.48144 | 4.20082 | 2.47657 |
| 32 | 0.01 | 4.26805 | 2.52562 | 4.27656 | 2.52232 |
| 32 | 0.005 | 4.27146 | 2.53382 | 4.27992 | 2.53053 |

![Time sensitivity](plots/time-wall.svg)

On 32 radial cells, 0.01→0.005 s changes final volume-weighted velocity/temperature fields by 0.548/0.600% laminar and 0.551/0.602% SST. The 64-cell grid has not had a timestep refinement run. Startup and arbitrary-time convergence not established.

## Time histories and difference fields

![Pressure](plots/history-pressure.svg)
![Bulk rise](plots/history-outletTemperature.svg)
![Mean wall rise](plots/history-wallTemperature.svg)
![Peak wall rise](plots/history-peakWall.svg)
![Laminar speed](plots/laminarSpeed.svg)
![Laminar temperature](plots/laminarTemperature.svg)
![Axial velocity difference](plots/velocityDifference.svg)
![Temperature difference](plots/temperatureDifference.svg)
![Model difference history](plots/modelDifferenceHistory.svg)

The map figures are actual volume-weighted 8×20 display blocks of the finest computed fields at 1 s, not interpolated simulation nodes. Full-resolution cell-field differences at all four saved times are regenerated by the runner. Positive difference = SST minus laminar.

| t (s) | Max vector difference (m/s) | Max temperature difference (K) | RMS velocity difference (%) | RMS temperature rise difference (%) |
|---:|---:|---:|---:|---:|
| 0.25 | 8.01370e-4 | 0.007268 | 0.3365 | 0.1278 |
| 0.5 | 7.46320e-4 | 0.012896 | 0.3787 | 0.2755 |
| 0.75 | 7.47028e-4 | 0.017872 | 0.4007 | 0.3495 |
| 1 | 7.47022e-4 | 0.028632 | 0.4110 | 0.4397 |

Fine-grid SST maximum eddy viscosity ~1.193e−6 m²/s, mean k ~6.146e−6 m²/s², cumulative floor activations 567 by 1 s. Model-to-model agreement is not discretization convergence. About 0.32% of inlet volume flow is reversed at outlet at 1 s, so extend downstream length and assess boundary sensitivity before qualification.

## Discrete conservation and limitations

Maximum sampled normalized cell face-flux imbalance 1.05e−16 of inlet volume flow; maximum sampled cumulative discrete energy imbalance 5.29e−15; no negative temperature rise at sampled times. These are discrete algebraic balance checks, not independent physical validation. The reported outlet rise uses signed face flux times adjacent cell temperature; when backflow exists, the energy accounting uses prescribed zero incoming rise instead. Pressure is the area-weighted inlet-adjacent cell modified pressure versus outlet boundary zero, not extrapolated inlet face static pressure. Fine-grid thermal convergence, higher-order transport, wall reconstruction, pressure/velocity validation of the new backend, outlet length, and SST wall/floor sensitivity remain open. No general 3D solver or 3D turbulent reference claim.

## Reproduce

```bash
python benchmarks/003_stepped_annulus/orthogonal/run.py
python -m pytest -q tests/testAxisymmetric.py
```

Three focused local tests passed (0.27 s): exact fluid/heat area, invalid grid rejection, laminar/SST conservation and nonnegative temperature. Replacing duplicated temporary SST formula with the shared coefficient class reproduced the coarse SST histories exactly. The publication uses the same local algorithm, with package imports and a thin configuration runner; no full-repository regression run. [Inputs](case.json) · [Summary](resultsSummary.json) · [Histories](histories.csv) · [Field display data](fieldAverages.json).

## Physical region construction

The current run file constructs `envelope - (pin + collar)` using a fluid cylinder and two structural cylinders. The axial profile used by specialized numerical methods is derived from this expression. The pin and collar are intentionally grouped into the `heated` patch for the uniform heat-flux projection formulation. No new physical convergence claim is made by this refactor.
