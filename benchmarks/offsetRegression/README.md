# Quadratic offset mesh regression — benchmarks 002 and 004

**Status:** bare fully developed laminar verification passed; wrapped pin geometry and steady laminar hydraulic screening passed for positive Jacobians and integral conservation, but temperature and transported SST are not qualified. This is not a 3D developing-flow speed comparison.

## 1. Geometry setup

![Geometry and conditions](figures/setup.jpg)

Benchmark 002: concentric stationary pin OD 7.62 mm, duct ID 16 mm, length 25.4 mm. Benchmark 004: same pin, wire OD 1.5 mm, overlap 0.1 mm, tangent bridge fill 0.7, pitch/span 50.8 mm, circular duct ID 11.22 mm. Minimum nominal wire-tip clearance 0.4 mm. The actual archived 004 section is polygonal; the new section uses analytic circles and the same tangent bridge, hence the areas/perimeters are not identical.

## 2. Boundary conditions

Both: water density 1000 kg/m³, viscosity 0.001 Pa·s, k=0.6 W/(m K), cp=4180 J/(kg K); no-slip all walls, constant inward pin heat flux, adiabatic duct and wire. The developed solver enforces mean axial speed 0.05 m/s (002) or 0.8 m/s (004); pin flux 5 or 50 kW/m² respectively. Axial pressure/temperature are affine; the reference bulk temperature is 293.15 K. Bare uses zero twist; wrapped uses the exact screw derivative. The archived 002 runs were transient with inlet temperature/velocity, whereas archived 004 includes both developing 3D and developed 2D3C. Only the developed 004 comparison is matched here.

## 3. Mesh

![Bare mesh quality](figures/bare_mesh_quality.jpg)

![Bare spatial sections](figures/bare_spatial.jpg)

![Wrapped iterations](figures/wire_mesh_quality.jpg)

![Spatial iterations](figures/wrapped_spatial.jpg)

True polygon/circle offsets are generated before core triangulation; nominal thicknesses 60,90,135 µm, cumulative 60,150,285 µm. Bias uses angular density 1+B exp(-0.5 (wrapped angular distance/0.28 rad)^2); B=2 concentrates nodes around the wire and pin-wire junction. Anchor angles at the pin/bridge corners preserve the junction. A circular duct permits one fixed mixed Q8/T6 cross-section and exact screw rotation. All shared corner and midside nodes are merged. Core uses three radial bands split into T6; bare finest uses five. Offset core is deliberately radial-first, not an unconstrained Delaunay core for this narrow single annulus. Quality is minimum sampled scaled Jacobian (dimensionless, 0–1), not mean ratio or wall y+. Exact polynomial transverse determinant bounds are positive for all reported meshes. The previous multi-pin patch builder also accepts Pin with optional Wire and bias; a full connected multi-pin core is still pending.

| Wrap candidate | Q8 | T6 | Velocity nodes | Min scaled J | Cert. det J lower (m²) |
|---|---:|---:|---:|---:|---:|
| Legacy 236 T6 | 0 | 236 | 554 | 0.426 | 3.98e-8 |
| 40 uniform | 120 | 240 | 920 | 0.00444 | 1.22e-9 |
| 40 biased | 120 | 240 | 920 | 0.19968 | 2.92e-9 |
| 64 biased | 192 | 384 | 1472 | 0.32855 | 1.73e-9 |
| Legacy 944 T6 | 0 | 944 | 2052 | 0.426 | 9.95e-9 |

Select 64 biased for follow-on mesh work; 40 biased is a cheaper exploratory variant, not a quality-equivalent replacement. A 6-element exact sweep of the 64 layout yields 19,136 nodes, 1,152 Q8×P2 cells and 2,304 T6×P2 cells; conservative positive determinant bound 7.34e-12 m³ in the native reference convention. The 40 layout uses 11,960 nodes. These are volume connectivity examples, not solved 3D cases or an axial field convergence test.

## 4. Results — 002 bare pin

![Analytical regression](figures/bare_profiles.jpg)

Independent exact developed annulus: pressure drop 0.860336112 Pa, bulk rise 0.093572554 K, wall-to-bulk temperature excess 11.152724789 K.

| Sectors | Q8/T6 | Nodes | Pressure error | Velocity nodal rel. L2 | Temperature-excess nodal rel. L2 | Peak wall excess error |
|---|---|---:|---:|---:|---:|---:|
| 24 | 72/144 | 552 | +0.01281% | 0.10205% | 0.08289% | +0.02698% |
| 40 | 120/240 | 920 | +0.01067% | 0.06602% | 0.05617% | +0.01732% |
| 64 | 192/640 | 1984 | +0.00305% | 0.01440% | 0.01588% | +0.00208% |

![Matched old/new section and analytical profiles](figures/bare_legacy_comparison.jpg)

Reconstructed *all three* old 002 transverse discretizations exactly from the annularPrisms formula, raised to T6 fields on the original straight edges and reran the same steady solver. This isolates the curved geometry and mesh from BC differences:

| Legacy radial × angular | T6 nodes | Pressure loss (Pa) | Pressure error | Bulk rise (K) | Peak wall excess (K) |
|---|---:|---:|---:|---:|---:|
| 2 × 16 | 160 | 0.892446 | +3.73% | 0.095406 | 11.222919 |
| 3 × 24 | 336 | 0.873296 | +1.51% | 0.094380 | 11.193176 |
| 4 × 28 | 504 | 0.869427 | +1.06% | 0.094165 | 11.184909 |
| New 24 | 552 | 0.860446 | +0.0128% | 0.093573 | 11.155733 |

The 552-node curved section gives materially lower analytical error than the similar-size 504-node legacy section, but runs longer (3.42 vs 2.34 s in exploratory overlapping local timings). No bare-case speedup claim.

Archived 002 fine laminar at 1 s: 0.820366 Pa, outlet bulk rise 0.088136 K, peak temperature 295.656 K. The developed solution is close in pressure/bulk scales but the developed wall excess is not comparable to the initial-temperature developing transient; the older result also had undershoot and a product-of-means bulk metric. No claims of transient thermal equivalence.

## 5. Results — 004 steady developed wrapped pin

![Measured fields](figures/wrapped_fields.jpg)

![Matched comparison](figures/wrapped_regression.jpg)

Mixed quadratic curved geometry/velocity and pressure Q4/P1, exact screw gradient, same skew convection, grad-div and streamline terms as previous helical solver. The pressure-gradient multiplier imposes flux. The original direct COLAMD factorization is used for this small mixed 2D system, not the recently optimized 3D AMG-Schur BiCGSTAB pathway (which accepts different element operators). Initial direct runs rejected; robust viscosity continuation 4e-6 → 2e-6 → 1e-6 m²/s converged at relative update <2e-4. Only final viscosity is physical. The timings below include all three stages; one OpenBLAS thread, some concurrent benchmark processes, so timings are exploratory.

| Case | Nodes | Full continuation (s) | Final stage (s) | Δp (Pa) | Bulk rise (K) | Peak pin K, quadratic weak thermal | Peak pin K, historical graph |
|---|---:|---:|---:|---:|---:|---:|---:|
| Legacy 944 T6 | 2052 | 44.89 | 11.66 | 310.865 | 0.324962 | 330.882 | 304.748 |
| New 40 biased | 920 | 19.21 | 6.10 | 288.106 | 0.327314 | 348.614 | 325.585 |
| New 64 biased | 1472 | 34.46 | 10.32 | 286.858 | 0.327296 | 348.291 | 325.451 |

Compared with old 944, 40 case uses 55.2% fewer velocity nodes and 57.2% less continuation time; 64 uses 28.3% fewer and 23.2% less time. Not an equal-accuracy result. The archived 15104 T6 laminar pressure is 268.975 Pa (64 biased higher by 6.65%). Bulk rise differs <0.8% versus old 944, primarily from geometric area/exposed perimeter and imposed flux. Flux and thermal algebraic residuals all <2e-12 for final accepted solutions. Pointwise divergence RMS remains 19.8 s⁻¹ for the 64 variant, not a local conservation guarantee.

The low-order graph has been rerun separately on Q8 subtriangles (with a thermal-only center) and the same T6 subtriangles as previously used. Its old 944 peak 304.7475 K reproduces the archived 304.7471 K. The finest archived thermal-only graph peak is 317.1049 K (241664 triangles, frozen fine velocity). New graph peak 325.45 K is 8.35 K higher and the quadratic weak thermal result is higher again; **thermal field not accepted**, no equal-accuracy speedup. Prescribed SST on new 64 converged (318.113 Pa; quadratic peak 314.185 K) but is frozen closure, not transported SST. Transported SST stopped at 75 iterations with update 0.01073, not accepted. Do not use the rejected outputs as physical results.

Developing 3D 004 old mesh: 10335 nodes / 15104 prisms; archived laminar pressure drop 1375.62 Pa, max pin 299.575 K. These values include the non-developed skewed inlet/outlet and are **not** a valid comparison to fully developed results. No 3D CFD solve with mixed elements has yet been performed. The existing 3D optimized solver needs Q8×P2/T6×P2 assembly, a conservative thermal operator and matching physical BCs before claiming speedup or moving to transient cases.

## Reproduce

Run from repository root after installing project dependencies:

```bash
python -m pytest -q tests/testCircularOffset.py
export OPENBLAS_NUM_THREADS=1
python benchmarks/offsetRegression/run.py --mode mesh
python benchmarks/offsetRegression/run.py --mode annulus
python benchmarks/offsetRegression/run.py --mode continuation
python benchmarks/offsetRegression/run.py --mode graph
python benchmarks/offsetRegression/run.py --mode closures
python benchmarks/offsetRegression/plot.py
```

The runner regenerates geometry, actual curved sections, raw JSON and nodal fields. Offline local execution used a minimal exact geometry fixture because Shapely was unavailable, plus the previously saved solver source; four unittest checks passed. Repository integration is pending CI. See [measured summaries](measured.json). Figure source PNGs and raw NPZ files are in the companion development package.

