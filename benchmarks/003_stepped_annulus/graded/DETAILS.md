> Full numerical provenance; see the [figure-led overview](README.md).

# 003 — Graded triangular / full 3D prism extension

**Latest:** [2,027,520-prism-equivalent refinement](refined/next/README.md). Six additional runs and separate angular, radial/axial and time checks.

**New refinement:** [12-run periodic 3D refinement through 366,912 prism equivalents](refined/README.md); angular convergence improves, radial/axial thermal convergence remains open.

**Status: 26 completed 1-second runs, 1,900 timesteps, preliminary; not mesh-converged.** Higher heat flux and matching geometric partitions, independently solved axisymmetric and full circumference cases. The earlier [orthogonal finite-volume study](../README.md#original-orthogonal-grid-study) is retained for comparison; the new projection backend is experimental.

![Actual meridional grid](plots/mesh-meridional.svg)
![Actual transverse mesh](plots/mesh-transverse.svg)

| Input | Value |
|---|---|
| Pin, step and outer radii | 7.62 / 10.16 / 12.70 mm |
| Length / step interval | 25.4 mm / 10.16–15.24 mm |
| Heat flux | **20,000 W/m²**, all exposed pin and both shoulders |
| Liquid | ρ=1000 kg/m³, μ=.001 Pa·s, conductivity=.6 W/(m·K), cp=4180 J/(kg·K) |
| Inlet | Developed annular profile normalized to exact circular Q=1.621464e−5 m³/s, T=293.15 K |
| Outlet | Zero nodal modified pressure; natural momentum/thermal outflow; zero incoming thermal rise |
| Walls | No slip; duct adiabatic; SST k=0, mesh-dependent omega |
| Initial | Interior at rest, inlet velocity imposed; uniform temperature |
| Models | Laminar and SST-2003m URANS closure; independent 2D and full 360° 3D degrees of freedom |

## Mesh generation

The fixed-topology helical sweep cannot span a discontinuous cross section. GradedStepMesher uses exact shoulder planes, structured radial/axial partitions, 2D triangles or Z-normal triangles swept into prisms, and removal of inactive solid cells. It uses the existing InflationZone distances (total thickness 0.35 mm, growth 1.25), common SectionMesh/PrismMesh, CellTopology, named surfaces and quality diagnostics. No generic helical inflation or automatic edge-flip/refinement pass was applied. Grading also occurs near inlet/outlet and internal radial partition. 3D circular walls are faceted; 24 divisions yield volume 1.14% below the true circular volume and heated area 0.44% below true.

| Mesh | Nodes | Cells | First layer (µm) | Min q | q01 | % below .05 | Max edge aspect |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2d_0 | 128 | 198 | 350.00 | 0.3098 | 0.3098 | 0.00 | 5.50 |
| 2d_1 | 387 | 672 | 155.56 | 0.2240 | 0.2240 | 0.00 | 7.67 |
| 2d_2 | 832 | 1512 | 91.80 | 0.1990 | 0.1990 | 0.00 | 8.65 |
| 2d_3 | 2034 | 3822 | 60.70 | 0.2581 | 0.2581 | 0.00 | 6.64 |
| 2d_4 | 5489 | 10560 | 42.65 | 0.3547 | 0.3580 | 0.00 | 4.77 |
| 2d_5 | 15368 | 30008 | 31.09 | 0.4927 | 0.4927 | 0.00 | 3.36 |
| 3d_0 | 1536 | 2376 | 350.00 | 0.0489 | 0.0489 | 6.06 | 18.78 |
| 3d_1 | 6192 | 10752 | 155.56 | 0.0243 | 0.0244 | 20.24 | 31.86 |
| 3d_2 | 19968 | 36288 | 91.80 | 0.0207 | 0.0240 | 20.11 | 36.11 |

All orientation measures are positive. The fine 2D grid improves the near-wall first height from the old 79.375 µm uniform cell width to 31.1 µm. In 3D azimuthal spacing dominates shape quality. Mesh-only tests below hold radial and axial partitions at level 2, with reflection-symmetric diagonals.

| Angular divisions | Prisms | Min q | q01 | % below .05 | Min scaled Jacobian |
|---:|---:|---:|---:|---:|---:|
| 24 | 36288 | 0.02067 | 0.02398 | 20.11 | 0.05522 |
| 48 | 72576 | 0.05196 | 0.06022 | 0.00 | 0.11041 |
| 96 | 145152 | 0.12892 | 0.14885 | 0.00 | 0.21711 |
| 192 | 290304 | 0.30566 | 0.31720 | 0.00 | 0.40653 |

![Angular sensitivity](plots/angular-quality.svg)

48/96/192-sector meshes were generated and evaluated, **not flow-solved**. The solved 24-sector mesh has too many low-shape-quality elements for a qualified reference. The angular mesh-only study shows an obvious route to improvement.

## Hand checks

| Quantity | Estimate |
|---|---:|
| Flow-area decrease / throat mean U | 43.75% / .088889 m/s |
| Reynolds upstream / throat | 508 / 451.6 |
| True heated area / power | .001580927 m² / 31.61855 W |
| Steady adiabatic bulk rise | .466507 K |
| Developed friction + sudden expansion estimate | 2.06579 Pa |

The heat input is four times the original. Constant properties and passive temperature mean increasing heat flux scales temperature rise, not velocity or normalized convergence. Steady energy balance is an asymptotic scale rather than the one-second answer; fluid heat is still accumulating. Approximate friction/expansion losses omit contraction, development and recirculation; computed pressure is about 4.3–4.7 Pa.

## 2D convergence (dt=.01 s)

| Run | Triangles | Δp (Pa) | Outlet rise (K) | Mean wall rise (K) | Peak wall rise (K) | RMS speed (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| 2d_0_laminar_0.01 | 198 | 4.97489 | 0.350806 | 8.59743 | 189.47534 | 0.065059 |
| 2d_0_sst_0.01 | 198 | 4.97702 | 0.350847 | 8.59439 | 189.47345 | 0.065058 |
| 2d_1_laminar_0.01 | 672 | 5.41534 | 0.339174 | 7.85092 | 22.88222 | 0.064463 |
| 2d_1_sst_0.01 | 672 | 5.41919 | 0.339280 | 7.84661 | 22.88171 | 0.064459 |
| 2d_2_laminar_0.01 | 1512 | 4.51509 | 0.309421 | 8.80658 | 25.38230 | 0.064585 |
| 2d_2_sst_0.01 | 1512 | 4.52092 | 0.309610 | 8.80172 | 25.38196 | 0.064578 |
| 2d_3_laminar_0.01 | 3822 | 4.34307 | 0.278873 | 9.24044 | 27.43170 | 0.064981 |
| 2d_3_sst_0.01 | 3822 | 4.34966 | 0.279158 | 9.23528 | 27.43181 | 0.064972 |
| 2d_4_laminar_0.01 | 10560 | 4.20575 | 0.241415 | 9.57683 | 27.82828 | 0.065794 |
| 2d_4_sst_0.01 | 10560 | 4.21587 | 0.241944 | 9.56922 | 27.82919 | 0.065776 |
| 2d_5_laminar_0.01 | 30008 | 4.31599 | 0.223204 | 9.58810 | 27.90472 | 0.066525 |
| 2d_5_sst_0.01 | 30008 | 4.32610 | 0.224053 | 9.57768 | 27.90562 | 0.066495 |

![2D pressure](plots/2d-mesh-pressure.svg)
![2D wall](plots/2d-mesh-wall.svg)
![2D peak](plots/2d-mesh-peak.svg)
![2D outlet](plots/2d-mesh-bulk.svg)

198-cell result has a severe spurious outlet-corner temperature peak; rejected, omitted from peak graph only. 10,560→30,008 laminar changes: mean wall 0.118%, peak 0.274%, pressure 2.55% (nonmonotonic), outlet rise 8.16%, full velocity field 5.62%, temperature rise field 7.74%. Principal wall scalar stabilizes but entire field and outlet do not. No GCI claimed.

## Full 3D convergence (dt=.02 s)

| Run | Prisms | Δp (Pa) | Outlet rise (K) | Mean wall rise (K) | Peak wall rise (K) | RMS speed (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| 3d_0_laminar_0.02 | 2376 | 7.50883 | 0.374385 | 6.30107 | 17.95947 | 0.068102 |
| 3d_0_sst_0.02 | 2376 | 7.51128 | 0.374405 | 6.29944 | 17.95937 | 0.068101 |
| 3d_1_laminar_0.02 | 10752 | 5.41951 | 0.342429 | 8.06076 | 22.29843 | 0.065955 |
| 3d_1_sst_0.02 | 10752 | 5.42252 | 0.342494 | 8.05753 | 22.30343 | 0.065952 |
| 3d_2_laminar_0.02 | 36288 | 4.70734 | 0.311941 | 8.97506 | 22.55986 | 0.065302 |
| 3d_2_sst_0.02 | 36288 | 4.71113 | 0.312045 | 8.97136 | 22.55941 | 0.065298 |

![3D pressure](plots/3d-mesh-pressure.svg)
![3D wall](plots/3d-mesh-wall.svg)
![3D outlet](plots/3d-mesh-bulk.svg)

10,752→36,288 laminar angular-mean fields change 4.58% in velocity, 14.26% in temperature; pressure changes 15.13% relative to fine. Not spatially qualified. Common 250×100 interior meridional midpoint grid with cylindrical weights, piecewise linear interpolation; 3D fields azimuthally averaged for this refinement metric. This excludes swirl from the meridional vector norm; swirl evaluated separately.

## Temporal and dimension comparison

2D levels 0–2 rerun at .02 s vs .01 s. Level 2 final field differences: .384% velocity and 1.378% thermal for both closures. Finest 2D and 3D time refinement not established. The dimensional comparison uses matching radial/axial layers and dt=.02, not the unequal finest 2D and 3D meshes.

| Matching level | Model | 2D/3D velocity RMS (%) | Temperature rise RMS (%) | Max local ΔT (K) | Max angular-mean swirl (mm/s) |
|---|---|---:|---:|---:|---:|
| 0 | laminar | 6.958 | 152.655 | 174.1859 | 7.950 |
| 0 | sst | 6.958 | 152.675 | 174.1850 | 7.949 |
| 1 | laminar | 4.068 | 12.793 | 8.8164 | 6.529 |
| 1 | sst | 4.071 | 12.805 | 8.8165 | 6.534 |
| 2 | laminar | 2.632 | 11.559 | 4.6982 | 4.992 |
| 2 | sst | 2.639 | 11.566 | 4.7001 | 4.997 |
| 1 symmetric | laminar | 4.398 | 20.946 | 8.1912 | 0.000003899 |
| 1 symmetric | sst | 4.403 | 20.975 | 8.2015 | 0.000004124 |

![Matched time comparison](plots/dimension-comparison.svg)
![Matched velocity difference](plots/dimension-velocity.svg)
![Matched temperature difference](plots/dimension-temperature.svg)

Matching at radial/axial nodes; 3D angular means; lumped cylindrical weights, finer-dimensional norm denominator. Mean swirl on a uniformly oriented triangulation is a numerical artifact. Alternating angular diagonals at 10,752 prisms eliminates mean swirl (from 6.53 mm/s to about 4e−6 mm/s), but changes the thermal field appreciably. Use reflection-symmetric diagonals for future runs. The 36,288-prism results retain original oriented diagonals so are not the final preferred reference.

## Solver model comparison / histories

![Wall history](plots/history-wall.svg)
![Peak history](plots/history-peak.svg)
![Outlet history](plots/history-bulk.svg)
![Pressure history](plots/history-pressure.svg)
![Fine 2D model velocity difference](plots/model-velocity.svg)
![Fine 2D model temperature difference](plots/model-temperature.svg)

| Fine mesh | SST−laminar RMS U (%) | RMS rise (%) | Max local velocity difference (m/s) | Max local temperature difference (K) |
|---|---:|---:|---:|---:|
| 30,008 triangles | .24876 | .32013 | .000665536 | .063921 |
| 36,288 prisms | .11381 | .08273 | .000612440 | .013903 |

Model differences use all nodal values and lumped volume weights. Display heatmaps use sampled interpolation only; not full nodal plots. The full numerical archives preserve all velocity components, temperature and pressure at 0.1 s intervals. The small closure difference is expected at low Re, and is much smaller than discretization error.

## Method and verification limitations

ProjectedFlow shares the SST coefficient implementation and element quadrature, but is a new research projection backend using lumped mass, stabilized weak pressure correction and graph diffusion for positivity-oriented transport. It uses componentwise effective-viscosity diffusion (omits full variable-viscosity transpose-gradient stress), axisymmetric hoop diffusion and strain, and first-order lagged time integration. It is not the previous locally conservative finite-volume method and not the established monolithic FE solver. No independent nonlinear residual or discrete energy qualification. Final global volume flux errors about 0.037% (2D fine) / 0.204% (3D fine); local divergence RMS remains 5.5–5.6 s⁻¹. Minimum sampled rise across runs −1.83e−8 K (iterative numerical tolerance scale). SST floor activations: 1,405 fine 2D / 54,906 fine 3D. Inlet/outlet boundary intersections and wall-distance approximation on faceted geometry require further verification. No physical turbulent reference claim.

## Reproduction and evidence

```bash
python benchmarks/003_stepped_annulus/run.py --backend graded --dimension 2 --level 5 --mode laminar --dt .01 --no-symmetric
python benchmarks/003_stepped_annulus/run.py --backend graded --dimension 3 --level 2 --mode sst --dt .02 --no-symmetric
python benchmarks/003_stepped_annulus/run.py --backend graded --dimension 3 --level 1 --mode laminar --dt .02 --symmetric
python -m pytest -q tests/testGradedStep.py
```

[Case](case.json) · [All final results](finalResults.csv) · [Selected histories](selectedHistories.csv) · [Compact numerical summary](resultsSummary.json) · [Display samples](displayFields.json).
All 26 local simulations completed, not all numerically qualified. Four integrated mesh/heat-scaling tests are included; [GitHub CI](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49175044427) passed 86 tests and six subtests plus notebook execution on the source commit. Local calculations used the same formulas with a small local facet adapter prior to integrating with common Mesh API; the complete benchmark sweep has not been re-executed on a remote checkout. Higher angular resolutions and symmetric fine-grid, full stress, bounded higher-order transport and local conservation are the next requirements.
