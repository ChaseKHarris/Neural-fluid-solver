# 011 — Helical mesh quality

**Status:** geometry, short-span cut and seeded wall-layer mesh studies executed; no CFD reference. Full-turn cut prototype rejected on wall geometry fidelity.

## Geometry

| Parameter | Value |
|---|---:|
| Pin count / diameter | 7 / 7.62 mm |
| Wire diameter / pitch | 1.5 / 101.6 mm |
| Triangular pin pitch | 10.944 mm = 1.2(7.62+1.5) |
| Duct inner diameter / length | 37 / 101.6 mm |
| Wire penetration | 0.15 mm |
| Primary / secondary junction fill | 0.5 / 0 |
| Conservative minimum fluid clearance | 1.974 mm |

This is a mesh-only benchmark. The transverse wire circle and primary tangent fill are as defined in the component geometry source. Duct size, penetration and one-turn length were chosen for the study. [Input parameters](case.json).

## Current primary study — gap-derived seeding and six-node prism sweep

The 010 and 011 cases now use exactly the same geometry. The earlier tetrahedron studies below are retained as comparative diagnostics, not the preferred swept mesh. Independent X/Y/Z section meshes are generated from geometry, not extracted from volume cells. For the primary 3D discretization, `meshSeededVolume` connects corresponding transverse triangles into six-node prisms. Linear wedge geometry; no mixed-element fallback or higher-order curvature implemented.

Core spacing is computed automatically as **minimum conservative fluid gap / fluidGapDivisor**. For this geometry it is 1.974 mm / N: N=6,10,15,20 gives 0.3290,0.1974,0.1316,0.0987 mm. Boundary circumference seeding is independent of the core spacing, subject to chord tolerance and inflation tangential limit. The normal API default is N=15; the section study baseline is N=10 and the 3D short-span sweep uses N=6 to limit cost. Baseline: 96 pin divisions, 48 wire divisions, wire bias 2, 6–10 gap subdivisions, 36.4 µm total inflation thickness, three layers, growth 1.2, central pin/wire contour, two core passes, maxSplitFraction 0.15. The following are controlled one-factor comparisons on the transverse section; the axial graph is a 1 mm 3D prism sweep. Mean-ratio shape quality for prisms uses a normalized Jacobian sampled at three transverse corners and three axial coordinates. It is not directly identical to triangle/tetrahedron quality. Exact determinant positivity throughout a planar linear wedge is also checked separately.

### Pin circumferential divisions

![Pin circumferential divisions: minimum quality, first percentile and percentage below threshold](qualityPlots/pinCircumferentialPoints.svg)

### Wire circumferential divisions

![Wire circumferential divisions: minimum quality, first percentile and percentage below threshold](qualityPlots/wireCircumferentialPoints.svg)

### Wire density bias

![Wire density bias: minimum quality, first percentile and percentage below threshold](qualityPlots/wireBias.svg)

### Core size divisor N (minimum gap / N)

![Core size divisor N (minimum gap / N): minimum quality, first percentile and percentage below threshold](qualityPlots/fluidGapDivisor.svg)

### Total inflation thickness (µm)

![Total inflation thickness (µm): minimum quality, first percentile and percentage below threshold](qualityPlots/totalThickness.svg)

### Inflation layers

![Inflation layers: minimum quality, first percentile and percentage below threshold](qualityPlots/layers.svg)

### Core refinement passes

![Core refinement passes: minimum quality, first percentile and percentage below threshold](qualityPlots/coreIterations.svg)

### Minimum gap subdivisions

![Minimum gap subdivisions: minimum quality, first percentile and percentage below threshold](qualityPlots/minimumGapCells.svg)

### Inflation growth ratio

![Inflation growth ratio: minimum quality, first percentile and percentage below threshold](qualityPlots/growth.svg)

### Axial planes (1 mm span)

![Axial planes (1 mm span): minimum quality, first percentile and percentage below threshold](qualityPlots/axialPlanes.svg)

Thicknesses 72.8 and 145.6 µm were rejected because an inflation strip folded. The nine-layer trial at fixed 36.4 µm thickness has 3.75% of triangles below q=0.05, all in inflation rather than core. The nominal refinement target of 0.2 was already satisfied in the core; 0–6 loops produce the same worst quality and element counts. The global minimum is governed by the protected inflation strip. A separate active refinement test (N=6, targetQuality=.65) exercises actual subdivisions:

| Pass | Parents before | Bisected parents | Elements after | Min core q | Core q01 |
|---:|---:|---:|---:|---:|---:|
| 1 | 15356 | 75 | 15431 | 0.27324 | 0.43500 |
| 2 | 15431 | 8 | 15439 | 0.27324 | 0.44199 |
| 3 | 15439 | 2 | 15441 | 0.27892 | 0.45842 |
| 4 | 15441 | 10 | 15451 | 0.27892 | 0.47092 |
| 5 | 15451 | 2 | 15453 | 0.27892 | 0.47572 |
| 6 | 15453 | 2 | 15455 | 0.29578 | 0.48229 |

Each parent has at most two children in a refinement pass. Disjoint edge-star bisection preserves conformity; growth is checked explicitly and maxSplitFraction=0.15 limits the fraction of parents bisected. Initial meshing and conversion into the requested element type are not refinement passes.

| Planes (1 mm) | Prisms | Minimum q | q01 | Below 0.05 (%) |
|---:|---:|---:|---:|---:|
| 3 | 33448 | 0.04321 | 0.07354 | 0.0239 |
| 5 | 66896 | 0.10727 | 0.16548 | 0.0000 |
| 9 | 133792 | 0.25508 | 0.25584 | 0.0000 |

The nine-plane case has 82,872 nodes, one connected region, positive determinant everywhere, minimum sampled scaled Jacobian 0.1533, maximum wall centroid residual 4.94 µm. Sampled gap targets met at stations 0/4/8: 30/30, 30/30, 29/29. Full-turn trial (41 planes, N=6) rejected due to inverted transverse section; no CFD qualification. The mesh writer preserves six-node cells and named quadrilateral walls; triangle end-face rows repeat the last node in the four-column surface CSV.

```bash
python benchmarks/011_helical_mesh_quality/run.py --planar --output planar-results
```

[Compact numerical evidence](planarQualitySummary.json). Four focused tests passed locally (prism Jacobian, restart, geometry sizing and capped refinement). A complete local targeted rerun exceeded the execution limit. The old plots below relate to previous method comparisons. The runner produces new parameter graphs and actual highlighted hotspots; no fabricated quality value is assigned to rejected meshes.

## Earlier cut-cell quality and adaptive refinement

Short-span study: z=0–4 mm, initial transverse and axial spacing 1 mm. The baseline uses centroid cuts; pulling uses a common vertex ordering; snap uses pulling with snapFraction=0.2; padded adds 0.5 background spacing on each transverse side. Adapt-1 through adapt-3 add one to three pre-cut background refinement passes (wallSpacing=0.4 mm, wallBand=0.7); polished adds two quality-directed core-volume iterations. The later sensitivity cases change one parameter from adapt-2. Reference volume from 9 high-accuracy transverse polygon sections (10 nm chord tolerance): 2.97414351214e-6 m³. The full-turn volume reference is 7.55432452146e-5 m³.

Quality q is normalized simplex mean ratio (1 ideal, 0 degenerate); q01 is 1st percentile, AR95 95th percentile longest/shortest edge ratio, NR95 95th percentile adjacent volume ratio. Wall residuals are the implicit-field values at wall face centroids, not exact Euclidean Hausdorff distance. Screening requires one connected region, positive volumes, min q≥0.05, q01≥0.15, relative volume error≤1%, max wall residual≤0.375 mm and RMS≤0.075 mm; these provisional choices are not CFD acceptance standards.

| Method | Tets | Min q | q01 | Median q | q<0.05 (%) | AR95 | NR95 | Volume err (%) | Wall max (mm) | Wall RMS (mm) | Screen |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| baseline | 65120 | 0.000889 | 0.00943 | 0.42651 | 5.063 | 22.52 | 89.44 | 0.5287 | 0.3656 | 0.0454 | Fail |
| pulling | 31557 | 0.000196 | 0.00575 | 0.75284 | 5.219 | 30.95 | 113.92 | 0.5287 | 0.3656 | 0.0454 | Fail |
| snap | 24971 | 0.001078 | 0.03007 | 0.75595 | 1.265 | 5.79 | 5.53 | 0.6002 | 0.3955 | 0.0494 | Fail |
| padded | 24450 | 0.100773 | 0.19118 | 0.75595 | 0.000 | 4.77 | 4.17 | 0.5274 | 0.4065 | 0.0494 | Fail |
| adapt-1 | 41053 | 0.121712 | 0.27266 | 0.76195 | 0.000 | 4.00 | 4.07 | 0.3294 | 0.3639 | 0.0343 | Pass |
| adapt-2 | 69549 | 0.126588 | 0.31380 | 0.80000 | 0.000 | 3.87 | 4.38 | 0.1703 | 0.2216 | 0.0212 | Pass |
| adapt-3 | 121467 | 0.118563 | 0.31953 | 0.75595 | 0.000 | 3.70 | 4.08 | 0.1042 | 0.2153 | 0.0143 | Pass |
| adapt-2-polished | 69583 | 0.126588 | 0.31380 | 0.80000 | 0.000 | 3.87 | 4.38 | 0.1703 | 0.2216 | 0.0212 | Pass |

### Refinement input sensitivity (two background iterations)

All cases below have zero tetrahedra below q=0.05. The wall spacing is a longest-edge target, not a cell-count guarantee. At 0.4, 1.0 and 1.2 mm the finite iteration budget produces the same mesh. The snap-030 case improves shape at some cost to geometric fidelity. Select a mesh using both sets of criteria; the adapt-2-polished mesh is exported, not a frozen CFD reference.

| Changed setting | Tets | Min q | q01 | AR95 | NR95 | Volume err (%) | Wall max (mm) | Wall RMS (mm) | Screen |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| snap-010 | 77569 | 0.05804 | 0.16587 | 5.25 | 6.90 | 0.1649 | 0.2216 | 0.0194 | Pass |
| snap-030 | 62300 | 0.23044 | 0.39958 | 3.12 | 2.99 | 0.1951 | 0.2423 | 0.0260 | Pass |
| band-035 | 58505 | 0.12659 | 0.30634 | 4.04 | 4.62 | 0.1703 | 0.2216 | 0.0212 | Pass |
| band-100 | 78659 | 0.12659 | 0.31740 | 3.80 | 4.14 | 0.1703 | 0.2216 | 0.0212 | Pass |
| wall-1000 | 69549 | 0.12659 | 0.31380 | 3.87 | 4.38 | 0.1703 | 0.2216 | 0.0212 | Pass |
| wall-1200 | 69549 | 0.12659 | 0.31380 | 3.87 | 4.38 | 0.1703 | 0.2216 | 0.0212 | Pass |
| wall-1600 | 41053 | 0.12171 | 0.27266 | 4.00 | 4.07 | 0.3294 | 0.3639 | 0.0343 | Pass |
| wall-2000 | 24450 | 0.10077 | 0.19118 | 4.77 | 4.17 | 0.5274 | 0.4065 | 0.0494 | Fail |

![Actual mesh edges near selected lowest-quality cells](hotspotComparison.svg)

Gray: sampled actual neighboring edges, red: worst cell below screening threshold, amber: worst cell in a passing element-quality case. Projections have independent scales; very small edges can visually coincide. The run script produces full-domain flagged-element plots and one actual local neighborhood per affected component for every case, not just these selected examples. The baseline has 3,297 failing cells (all 15 wall groups), pulling 1,647, snap 316 (duct only). The padded/adaptive cases have none at q<0.05. See [regional baseline hotspot atlas](baselineHotspots.svg) for actual worst-cell neighborhoods across every affected wall group.

### Full turn diagnostic

1 mm spacing, pulling, snap=0.2, padding=0.5: 628,227 tetrahedra, 146,228 nodes, one face-connected region, minimum q=0.0734722, q01=0.191518, median q=0.75575, no q<0.05, volume error 0.663%, maximum/RMS wall residual 0.70684/0.05817 mm. Fails maximum wall residual. The full CSV export did not complete; the full turn is not a restart mesh or a qualified reference. A separate diagnostic hotspot regeneration gave min q=0.0782455 (do not treat the two runs as identical).

## Fitted inflation

3 layers, first height 10 µm, growth 1.2, subsequent heights 12 and 14.4 µm, total 36.4 µm, tangential target 0.15 mm. Central pin/wire continuous contour is inflated, wall IDs are distinct. The 4 mm swept volume has 223,440 tets, min q=0.060405, q01=0.085403, max/RMS wall residual=0.005062/0.004181 mm. The section has 4,655 triangles, min q=0.029564. Intentionally anisotropic layers should not be screened on isotropic mean ratio alone. Layer overlap or section inversion is rejected; full-turn layer sweep is not qualified.

## Seed-based fitted mesh

Nominal seeds specify pin circumference count 96, wire count 48, angular density bias 2, 6–10 target gap subdivisions, 17 axial planes; see [source API](../../docs/sectionedGeometry.md#physical-mesh-seeds-and-fitted-inflation). Counts are nominal circumference densities, not exact final counts; exposed arcs and boundary recovery change them. In the nominal section, center pin has 183 physical surface nodes, its wire 47; each outer pin 133 and its wire 47. Each sampled open gap path is seeded by interpolating counts between smallest/largest probed gaps. Intervals are counted on the actual triangles, not assumed from input. Core smoothing/refinement fixes the reserved layer interface; no changes to axial coordinates after sweeping.

| Seed case | Pin/wire count | Bias | Gap targets | Core loops | Triangles | Accepted gap sites | Actual gap intervals | Min q | q01 | Median q | AR95 | NR95 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse | 48/24 | 1 | 4–6 | 0 | 5798 | 109 | 4–22 | 0.11205 | 0.13754 | 0.86603 | 12.49 | 21.65 |
| nominal | 96/48 | 2 | 6–10 | 0 | 6458 | 187 | 6–32 | 0.13754 | 0.13755 | 0.84184 | 12.48 | 20.21 |
| nominal-refined | 96/48 | 2 | 6–10 | 2 | 6458 | 187 | 6–32 | 0.13754 | 0.13755 | 0.83617 | 12.48 | 20.21 |
| dense | 144/72 | 3 | 10–16 | 2 | 7820 | 326 | 10–40 | 0.11271 | 0.13754 | 0.64053 | 10.50 | 18.51 |

30/30 initial open gap probes met targets in each case. Nominal core refinement accepted 34 then 16 interior smoothing moves, no splits, with core q01 rising from 0.21112 (after pass 1) to 0.21638 (pass 2); global section min q was unchanged. The denser case is not uniformly better in quality.

### Common axial planes (4 mm span)

Nominal seeds and two core refinement passes; no nodes between designated planes. Each plane has identical node count and topology, wall contours rotate with the helix and core points deform within that plane. The number of planes includes both ends. Smaller axial spacing reduces the excessive 3D aspect ratios around thin layers.

| Planes | dz (mm) | Tets | Min q | q01 | Median q | q<0.05 (%) | AR95 | NR95 | Wall max (mm) | Wall RMS (mm) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 77496 | 0.009774 | 0.01763 | 0.54302 | 21.214 | 106.18 | 11.09 | 0.007006 | 0.005304 |
| 9 | 0.5 | 154992 | 0.024460 | 0.04317 | 0.64497 | 4.155 | 55.52 | 11.26 | 0.005365 | 0.003918 |
| 17 | 0.25 | 309984 | 0.060405 | 0.09935 | 0.52065 | 0.000 | 31.00 | 11.32 | 0.004848 | 0.003488 |

![Axial plane comparison — actual worst element neighborhoods](axialHotspots.svg)

For 5 planes, 13,104 failing cells near the central pin and 3,336 near its wire. For 9 planes, 3,168 near the pin and 3,272 near its wire. For 17 planes, none. The 17-plane volume is the selected short-span seeded mesh; the generic cut-cell screening q01 criterion is not met, so it is not a qualified CFD mesh.

The actual downstream gap intervals were audited on first/middle/last axial planes (same results for all three axial densities):
| z (mm) | Targets met / probes | Actual interval range |
|---:|---:|---:|
| 0 | 30/30 | 6–32 |
| 2 | 29/29 | 12–31 |
| 4 | 34/34 | 12–37 |

The number of open probe paths changes with wire phase. This is sampled resolution, not an exact global mesh constraint. Increasing gap target density and circumferential points can require additional axial planes. Full-turn harmonic sweep may invert elements and is not yet validated. The ordinary post-sweep refinement function rejects layered/plane-preserving meshes; refine the core before sweep or regenerate with more planes.

## Reproduce

```bash
python -m pip install -e ".[dev]"
python benchmarks/011_helical_mesh_quality/run.py --output quality-results
python benchmarks/011_helical_mesh_quality/run.py --full --output full-results
python benchmarks/011_helical_mesh_quality/run.py --inflation --output inflation-results
python benchmarks/011_helical_mesh_quality/run.py --seeded --output seeded-results
python -m pytest -q tests/testBundleSeeds.py tests/testInflation.py tests/testInterfaceQuality.py tests/testAdaptiveMeshing.py tests/testMeshPersistence.py tests/testWireTangencyAndLattice.py tests/testComponentSurfaces.py tests/testSectionedMesh.py
```

22 targeted local geometry/meshing tests passed before the downstream audit; the two seed tests passed again with the audit. The 5/9/17-plane study reproduced exact element counts and minimum qualities; the 17-plane exported mesh reproduced exact coordinates/connectivity and retained the station audit on import. Full repository tests not run. Numeric results are rounded in this README; the workflow exports full-precision JSON metrics, geometry and selected mesh CSVs and plots. [Compact evidence](qualitySummary.json). [Geometry/mesh API](../../docs/sectionedGeometry.md).
