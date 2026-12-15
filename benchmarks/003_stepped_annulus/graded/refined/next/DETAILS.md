> Full numerical provenance; see the [figure-led overview](README.md).

# Benchmark 003 — further radial/axial and angular 3D refinement

**Status: six new completed one-second runs (400 physical timesteps). Thermal spatial convergence has not passed.** The 20,000 W/m² heat flux, 0.05 m/s inlet velocity, geometry, material properties and boundary conditions are unchanged from the [preceding study](../README.md). Both closures retain the same rotationally periodic 3D prism formulation; these are not independent full-circle solves.

## Mesh and solver

| Level | Core spacing (mm) | Inflation layers | First height (µm) | Radial / axial subdivisions |
|---|---:|---:|---:|---|
| L3 | 0.4 | 4 | 60.70 | 26 / 83 |
| L4 | 0.2 | 5 | 42.65 | 40 / 148 |
| L5 (mesh only) | 0.1 | 6 | 31.09 | 62 / 270 |

Total inflation thickness .35 mm, growth 1.25, exact shoulders, reflection-symmetric diagonals. L4 A192 is 2,027,520 full-equivalent prisms and 1,053,888 full-equivalent nodes, with 10,978 independent periodic nodes. A two-angular-cell sector has 21,120 prisms. Assemble six angular cells with complete central rows instead of allocating the full replicated mesh. The same prism quadrature and all three velocity components are retained. The compact method reuses the existing GradedStepMesher, PeriodicPrismFlow, SST coefficients and graph diffusion. ILU-preconditioned BiCGSTAB with checked residual and sparse direct fallback accelerates scalar and momentum solves; the existing direct pressure projection is unchanged. Source [CI](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49178887811) passed 90 tests and six subtests, including compact-versus-original equivalence for both closures. The large runs used the same equations with the local boundary facet adapter, not a complete re-execution from the remote checkout.

| Level | Angular divisions | Full-equivalent prisms | Min q | q01 | % below .05 | Min scaled Jacobian |
|---|---:|---:|---:|---:|---:|---:|
| L3 | 96 | 366912 | 0.07507 | 0.09983 | 0.000 | 0.14516 |
| L3 | 192 | 733824 | 0.18406 | 0.24127 | 0.000 | 0.28162 |
| L3 | 384 | 1467648 | 0.32466 | 0.35490 | 0.000 | 0.50626 |
| L4 | 96 | 1013760 | 0.04707 | 0.07286 | 0.114 | 0.10238 |
| L4 | 192 | 2027520 | 0.11700 | 0.17888 | 0.000 | 0.20167 |
| L4 | 384 | 4055040 | 0.27964 | 0.40337 | 0.000 | 0.38080 |
| L5 | 96 | 2880768 | 0.03093 | 0.06058 | 0.600 | 0.07475 |
| L5 | 192 | 5761536 | 0.07738 | 0.14965 | 0.000 | 0.14829 |
| L5 | 384 | 11523072 | 0.18947 | 0.34542 | 0.000 | 0.28728 |

![Minimum shape quality](plots/quality-minQ.svg)
![First-percentile quality](plots/quality-q01.svg)
![Worst prism triangle](plots/worstTriangle.svg)

The mesh-only screen uses the geometrically congruent two-cell repeat. All Jacobians positive; no cells below q=.05 for the selected L4 A192. L4 A96 has 0.114% below threshold; increasing angular subdivisions avoids that issue. L5 and A384 are **mesh-only**, not flow-solved. The actual worst L4 prism is near the outlet/outer duct, not the heated shoulder. The full distributions and locations are in meshQuality.csv.

## Executed results

| Case | Full-equivalent cells | Δp (Pa) | Outlet rise (K) | Mean wall rise (K) | Peak heated wall rise (K) | RMS U (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| L3_A96_laminar_0.02 | 366912 | 4.15301 | 0.249136 | 9.87682 | 25.08152 | 0.065735 |
| L3_A96_sst_0.02 | 366912 | 4.15842 | 0.249405 | 9.87310 | 25.08164 | 0.065726 |
| L3_A192_laminar_0.02 | 733824 | 4.16360 | 0.252180 | 9.82306 | 24.83496 | 0.065642 |
| L3_A192_sst_0.02 | 733824 | 4.16976 | 0.252499 | 9.81850 | 24.83496 | 0.065633 |
| L3_A96_laminar_0.01 | 366912 | 4.13162 | 0.249613 | 9.90747 | 25.15321 | 0.065772 |
| L3_A96_sst_0.01 | 366912 | 4.13695 | 0.249885 | 9.90371 | 25.15336 | 0.065763 |
| L4_A192_laminar_0.02 | 2027520 | 4.08227 | 0.211272 | 10.22180 | 25.32204 | 0.066662 |
| L4_A192_sst_0.02 | 2027520 | 4.09008 | 0.211804 | 10.21496 | 25.32384 | 0.066645 |

L3 A96 dt=.02 results are retained from the preceding study; the other six cases are newly executed. All times t=1 s. Pressure is the area-weighted inlet modified pressure vs zero outlet pressure; wall temperatures are actual heated-wall nodal values. No change to the physical model. Steady bulk heat-balance scale is 0.466507 K; current transient is still accumulating heat. Approximate developed-segment friction plus expansion loss 2.06579 Pa excludes contraction, developing and recirculation losses. Not an exact analytical solution.

![Pressure](plots/mesh-dp.svg)
![Mean wall](plots/mesh-wallMean.svg)
![Peak wall](plots/mesh-wallMax.svg)
![Outlet heating](plots/mesh-bulkRise.svg)
![Velocity](plots/mesh-rmsU.svg)

## Spatial versus temporal convergence

Common 250×100 interior meridional midpoint samples, cylindrical weights, piecewise-linear interpolation of angular means. RMS denominator uses the finer field; temperature is rise above initial value, not absolute temperature. The two angular parities are averaged. This excludes long-wavelength disturbances and does not measure every independent Cartesian component.

| Refinement | Laminar U RMS (%) | Laminar T rise RMS (%) | SST U RMS (%) | SST T rise RMS (%) |
|---|---:|---:|---:|---:|
| L3 A96→A192 (angular only) | 0.461 | 2.309 | 0.466 | 2.322 |
| L3→L4 A192 (radial/axial) | 7.522 | 13.595 | 7.478 | 13.562 |
| L3 A96 dt .02→.01 | 0.367 | 1.192 | 0.367 | 1.191 |

![Field sensitivity](plots/fieldConvergence.svg)

| Scalar sensitivity, L3→L4 at 192 angular divisions | Laminar (%) | SST (%) |
|---|---:|---:|
| Pressure | 1.992 | 1.948 |
| Outlet rise | 19.363 | 19.213 |
| Mean heated wall rise | 3.901 | 3.881 |
| Peak heated wall rise | 1.924 | 1.931 |
| RMS velocity | 1.530 | 1.519 |

The final radial/axial refinement has not reduced full-field changes below the previous study's values; mesh quality and resolution alone are not sufficient. The time-halving check is on L3 A96 only, not L4. At t=1 s, changes due to time halving are ~0.37% velocity and 1.19% temperature rise. No three-level systematic GCI or reference acceptance. A192 angular refinement at L3 is not a complete angular qualification of L4.

| Region at matched angular count | Laminar velocity RMS (%) | Laminar temperature RMS (%) | SST velocity RMS (%) | SST temperature RMS (%) |
|---|---:|---:|---:|---:|
| upstream | 4.563 | 16.894 | 4.517 | 16.864 |
| throat | 4.951 | 6.687 | 4.921 | 6.718 |
| downstream | 10.024 | 10.322 | 9.972 | 10.296 |
| near-heated-wall | 13.440 | 11.407 | 13.398 | 11.366 |

![Mesh temperature difference](plots/meshTemperatureDifference.svg)

## Time histories and closure differences

![Mean wall](plots/history-wallMean.svg)
![Peak wall](plots/history-wallMax.svg)
![Outlet heating](plots/history-bulkRise.svg)
![Pressure](plots/history-dp.svg)
![RMS velocity](plots/history-rmsU.svg)
![Model velocity differences](plots/modelVelocityDifference.svg)
![Model temperature differences](plots/modelTemperatureDifference.svg)

Display figures show actual interpolated 20×8 midpoint samples with a fixed signed scale across time, not every computed location. The compact raw snapshots retain all independent nodes, all velocity components in cylindrical frames, temperature rise, pressure, k, omega, stencil coordinates/connectivity, periodic node mapping and mass weights at 0.1 s intervals; Cartesian full-domain reconstruction is available. The fine laminar vs SST meridional RMS difference is 0.1623% velocity and 0.2195% temperature. The angular-mean peak heated-wall rise is at z=15.24 mm, r=7.62 mm (downstream shoulder corner); local parity maxima are higher than angular averages.

## Numerical checks and limitations

Maximum sampled global volume-flux error in six new runs 0.220%; fine final RMS divergence ~4.47 s^-1 (not locally conservative). Maximum sampled algebraic heat budget residual 1.15e-11 including inlet Dirichlet reaction. Minimum sampled temperature rise −8.07e-11 K, numerical tolerance scale. Maximum checked transport/momentum relative linear residual <1e-10; direct fallback counts are recorded in finalResults.csv (not nonlinear residual convergence). Fine SST 242 cumulative floor activations per two-cell sector. Weak turbulence at Re≈508/452. Periodicity excludes incompatible circumferential modes; componentwise approximate variable stress, pressure stabilization, first-order graph-diffusive transport, outlet proximity and no independent physical energy qualification remain limitations. At h=.2 mm, nominal U=.05 m/s and alpha=1.435e-7 m²/s, core thermal cell Peclet number is ~70 (throat ~124); this supports investigating numerical advection diffusion, but does not itself prove the cause. Next priority is conservative higher-order bounded transport and a stronger pressure/continuity treatment, then repeat L3/L4 and L5 at common settings, with L4 timestep and angular sensitivity.

## Reproduce

```bash
python benchmarks/003_stepped_annulus/run.py --level 4 --angular 192 --mode laminar --dt .02
python benchmarks/003_stepped_annulus/run.py --level 4 --angular 192 --mode sst --dt .02
# repeat L3 A192 .02 and L3 A96 .01 for both modes
python -m pytest -q tests/testCompactPeriodicPrismFlow.py
```

[Final results](finalResults.csv) · [All histories](histories.csv) · [All time-wise field comparisons](comparisonResults.csv) · [Mesh quality](meshQuality.csv) · [Regional changes](regionResults.csv) · [Field samples](fieldSamples.csv) · [Peak locations](wallPeakLocations.csv) · [Worst triangle coordinates](worstTriangle.csv).
