# 009 — Three-pin triangular lattice: local cooling reference

**Active mesh-only development.** New targeted mesh candidates are being generated and inspected before any new steady CFD solve.

## 1. Geometry and boundary conditions

![Three-pin triangular lattice at three wire phases, with boundary conditions](reviewFigures/setup.svg)

| Pin / wire OD | Wire pitch / span | Inlet | Pin heat flux |
|---|---|---|---:|
| 7.62 / 1.50 mm | 50.8 / 25.4 mm | 0.8 m/s, 293.15 K | 250 kW/m² |

Addresses (1,1), (2,1), (2,2); 12.7 mm pin pitch, hexagonal duct with 1.2 mm conservative envelope clearance. Water, 5% turbulence intensity, equal 0° initial phase, right-handed wire, no slip, adiabatic wire/duct and zero outlet traction. Constant-property single-phase approximation.

## 2. Targeted mesh architecture

Nonuniform wire-following angular placement; independent pin/wire normal-offset patch blocks sharing conforming interfaces; two-sided grading in the circular annulus and gap-guided stationary core in the bundle; geometric wake guides and anisotropic metric-space quality. Physical determinant, scaled Jacobian, aspect and nonorthogonality are separately reported. Normal offsets may be relaxed, and full inter-pin gap counts are measured rather than guaranteed. Wake guides are geometric priors, not CFD results.

[New mesh-only galleries](targetedMeshReview/README.md) · [Aligned-row comparator (previous measured mesh study)](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/8244daa7c60dad936ed3dceb7891508f08666532/benchmarks/009_three_pin_cooling_reference/targetedMeshReview)

The new mesh strategy tests staggered radial rows to improve triangle angles near the wire tip and pin–wire junction. Physical and anisotropic metric-space angles are reported independently. Half-cell staggering is preferred only when the sampled quality and geometry permit it.

The bundle transition now uses constrained physical triangle optimization outside the protected inflation rows, with the original cell-count targets, axial-coherent displacement and complete swept-prism checks. The four-transition-row experiment was rejected because it produced excessive cell counts without passing the shape gates. Matched-count optimization results and all quality gates are documented in the generated gallery. The single-pin rigid sweep is unchanged. [Previous staggered mesh evidence](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/0577b0d32e2456c6024a6c638350c508bf7b1c42/benchmarks/009_three_pin_cooling_reference/targetedMeshReview).

The bundle strategy now also compares phase-dependent arc-length contour coordinates, staggered Cartesian transition strips and a globally phase-consistent triangular zipper. The coarse core uses the resulting stationary support boundaries. The raw mesh archive retains row node IDs; the gallery shows actual node paths and matched-count quality comparisons. [Previous coherent-relocation results](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/446be230c4ec526ba00d801e95cbfbb178d38992/benchmarks/009_three_pin_cooling_reference/targetedMeshReview).

<!-- targeted-mesh-review:start -->

**Measured mesh-only results (no CFD solve).**

| Level | Prisms | Min physical q | Min metric q | Min scaled J | Shape gate |
|---|---:|---:|---:|---:|---|
| L0 | 108836 | 0.05649 | 0.02835 | 0.40605 | False |
| L1 | 176384 | 0.06617 | 0.01682 | 0.38046 | False |
| L2 | 398094 | 0.03922 | 0.01177 | 0.1838 | False |
| L3 | — | — | — | — | False |

![Mesh refinement quality trends](targetedMeshReview/qualityTrends.png)

### Measured candidate L2 (shape gate: False)

![Actual transverse layers](targetedMeshReview/L2/gapPlanes.png)

![Near-wall nodes](targetedMeshReview/L2/inflationDetail.png)

![Wire-relative triangle angles](targetedMeshReview/L2/wireTriangleAngles.png)

![Matched-count stagger comparison](targetedMeshReview/L2/staggerComparison.png)

![Transition strip optimization](targetedMeshReview/L2/transitionComparison.png)

![Phase-aware topology trials](targetedMeshReview/L2/phaseRingComparison.png)

![Actual local swirl and stationary interface](targetedMeshReview/L2/localSwirl.png)

![Spatial quality metrics](targetedMeshReview/L2/metricPlanes.png)

![3D quality hotspots](targetedMeshReview/L2/hotspots3D.png)

[All levels and measured gap/inflation details](targetedMeshReview/README.md).

<!-- targeted-mesh-review:end -->

## 3. Mesh controls and spatial quality

| Level | Gap intervals requested | Pin/wire inflation rows | Pin/wire thickness |
|---|---:|---:|---|
| L0 | 4 | 2 | 120 / 50 µm |
| L1 | 6 | 3 | 120 / 50 µm |
| L2 | 8 | 4 | 120 / 50 µm |
| L3 | 10 | 5 | 120 / 50 µm |

Fixed-angular radial neighborhoods, stationary graded core with 1.5× core size factor; actual gaps audited at seven axial stations. Inflation growth 1.35; requested radial dimensions may be relaxed to preserve shape. Gap intersections and coincident node counts are distinct. New mesh acceptance uses positive Jacobian, metric quality, scaled Jacobian, skewness and physical wall residual. Conventional mean ratio remains reported, not the sole gate.

### [Open the measured mesh gallery and quality plots →](review/README.md)

The generated gallery embeds actual 2D node planes, 3D poor-quality cells with high-quality cells transparent, gap counts, radial inflation heights and quality metrics. It reports failed candidates, not just accepted ones.

## 4. Previous steady convergence

[Measured convergence plots and tables](review/README.md#steady-convergence) when available. Two consecutive increasing-resolution comparisons must pass 2% pressure and bulk rise, 5% peak wall rise, 10% near-wire/crossflow/vorticity/local wall field, and mass/energy imbalance below 10⁻⁶. No qualified mesh is implied by generating plots.

## 5. Solver results

[Measured steady velocity, vorticity and wire-relative wall maps](review/README.md). Wall-map vertical coordinate is angle from the local wire at elevation z; gray denotes unmeasured surface bins. Velocity plots use actual physical sections at several elevations. SST represents coherent URANS flow structures, not individually resolved turbulent eddies.

The transient starts from the qualified steady state by default. Strouhal 0.2, 50 steps per estimated shedding cycle, nominal maximum dt = 170.45 µs after accounting for the 10% inlet modulation; steady near-wire speed can reduce it further. No transient result until the steady gate passes.

## 6. Reproduction

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/009_three_pin_cooling_reference/run.py
```

The command above generates and plots meshes only. After reviewing the mesh-only figures, the separately invoked `runSteady.py` performs the steady convergence study (not part of this development). Then, only after steady qualification:

```bash
python -u benchmarks/009_three_pin_cooling_reference/runTransient.py
```

[Measured gallery](review/README.md) · [Physical setup and previous development record](DETAILS.md) · [Steady workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49560598916)

Mesh-only output: `targetedMeshResults`. Explicit later steady/transient drivers use `steadyTargetedResults` and `transientTargetedResults`. Earlier gap-controlled studies remain separate.


<!-- hybrid-mesh:start -->

## Hybrid hex/wedge mesh feasibility

[Measured comparison and all quality figures](hybridMeshReview/README.md)

![Actual mixed transverse mesh](hybridMeshReview/L0/hybridPlanes.png)

![3D mesh quality](hybridMeshReview/L0/hybridHotspots3D.png)

![Measured scalar assembly cost](hybridMeshReview/L0/assemblyComparison.png)

![Geometry-only curved face comparison](hybridMeshReview/L0/curvedWall.png)

<!-- hybrid-mesh:end -->

<!-- structured-mesh:start -->

## Structured sweep and curved volume research

[Measured geometry, quality and scalar solve comparison](structuredMeshReview/README.md)

![Measured structured candidate inflation85 (gate False)](structuredMeshReview/inflation85/planes.png)

![Measured independent axial field reduction](structuredMeshReview/axialFieldReduction.svg)

<!-- structured-mesh:end -->

## Advanced curved geometry and independent axial fields

[Three-pin measured development results](advancedMeshReview/README.md)

![Curved wall residual versus frozen metric quality](advancedMeshReview/curvatureQuality.svg)

![Manufactured field cost and error](advancedMeshReview/fieldTradeoff.svg)

The cubic sweep is certified positive by Bernstein determinant bounds, including the propagated projection candidates, but the unchanged anisotropic gate still fails. The independent axial P2 manufactured scalar study demonstrates reduced nodal count and factorization cost, not CFD or thermal validation. Production execution remains unchanged.

## Selective swept refinement and independent axial P3

[Measured selective mesh research and analytical convergence](selectiveMeshReview/README.md). This experimental branch retains the original geometry and frozen target metric; no production CFD changes. Simple edge bisection rejected all real L0 candidates; fixed-boundary metric optimization and matched-geometry P3 are benchmarked separately.
