# 008 — Single wrapped pin: local cooling reference

**Active mesh-only development.** New targeted mesh candidates are being generated and inspected before any new steady CFD solve.

## 1. Geometry and boundary conditions

![Single-pin circular duct at three wire phases, with boundary conditions](reviewFigures/setup.svg)

| Pin / wire OD | Wire pitch / span | Inlet | Pin heat flux |
|---|---|---|---:|
| 7.62 / 1.50 mm | 50.8 / 25.4 mm | 0.8 m/s, 293.15 K | 250 kW/m² |

Centered pin, circular duct with 0.4 mm minimum wire-tip clearance. Water, 5% turbulence intensity, equal 0° initial phase, right-handed wire, no slip, adiabatic wire/duct and zero outlet traction. Constant-property single-phase approximation.

## 2. Targeted mesh architecture

Nonuniform wire-following angular placement; independent pin/wire normal-offset patch blocks sharing conforming interfaces; two-sided grading in the circular annulus and gap-guided stationary core in the bundle; geometric wake guides and anisotropic metric-space quality. Physical determinant, scaled Jacobian, aspect and nonorthogonality are separately reported. Normal offsets may be relaxed, and full inter-pin gap counts are measured rather than guaranteed. Wake guides are geometric priors, not CFD results.

[New mesh-only galleries](targetedMeshReview/README.md) · [Aligned-row comparator (previous measured mesh study)](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/8244daa7c60dad936ed3dceb7891508f08666532/benchmarks/008_single_pin_cooling_reference/targetedMeshReview)

The new mesh strategy tests staggered radial rows to improve triangle angles near the wire tip and pin–wire junction. Physical and anisotropic metric-space angles are reported independently. Half-cell staggering is preferred only when the sampled quality and geometry permit it.

The bundle transition now uses constrained physical triangle optimization outside the protected inflation rows, with the original cell-count targets, axial-coherent displacement and complete swept-prism checks. The four-transition-row experiment was rejected because it produced excessive cell counts without passing the shape gates. Matched-count optimization results and all quality gates are documented in the generated gallery. The single-pin rigid sweep is unchanged. [Previous staggered mesh evidence](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/0577b0d32e2456c6024a6c638350c508bf7b1c42/benchmarks/008_single_pin_cooling_reference/targetedMeshReview).

The bundle strategy now also compares phase-dependent arc-length contour coordinates, staggered Cartesian transition strips and a globally phase-consistent triangular zipper. The coarse core uses the resulting stationary support boundaries. The raw mesh archive retains row node IDs; the gallery shows actual node paths and matched-count quality comparisons. [Previous coherent-relocation results](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/446be230c4ec526ba00d801e95cbfbb178d38992/benchmarks/008_single_pin_cooling_reference/targetedMeshReview).

<!-- targeted-mesh-review:start -->

**Measured mesh-only results (no CFD solve).**

| Level | Prisms | Min physical q | Min metric q | Min scaled J | Shape gate |
|---|---:|---:|---:|---:|---|
| L0 | 19968 | 0.0605 | 0.14823 | 0.29419 | True |
| L1 | 61440 | 0.03646 | 0.11169 | 0.29502 | True |
| L2 | 93568 | 0.05042 | 0.11395 | 0.25282 | True |
| L3 | 291840 | 0.05642 | 0.19624 | 0.3115 | True |

![Mesh refinement quality trends](targetedMeshReview/qualityTrends.png)

### Measured candidate L3 (shape gate: True)

![Actual transverse layers](targetedMeshReview/L3/gapPlanes.png)

![Near-wall nodes](targetedMeshReview/L3/inflationDetail.png)

![Wire-relative triangle angles](targetedMeshReview/L3/wireTriangleAngles.png)

![Matched-count stagger comparison](targetedMeshReview/L3/staggerComparison.png)

![Actual local swirl and stationary interface](targetedMeshReview/L3/localSwirl.png)

![Spatial quality metrics](targetedMeshReview/L3/metricPlanes.png)

![3D quality hotspots](targetedMeshReview/L3/hotspots3D.png)

[All levels and measured gap/inflation details](targetedMeshReview/README.md).

<!-- targeted-mesh-review:end -->

## 3. Mesh controls and spatial quality

| Level | Gap intervals requested | Pin/wire inflation rows | Pin/wire thickness |
|---|---:|---:|---|
| L0 | 4 | 2 | 120 / 50 µm |
| L1 | 6 | 3 | 120 / 50 µm |
| L2 | 8 | 4 | 120 / 50 µm |
| L3 | 10 | 5 | 120 / 50 µm |

Gap-counted annulus with a rigid screw sweep; radial rows stretch over the changing clearance and actual prism quality sets axial spacing. Inflation growth 1.35; requested radial dimensions may be relaxed to preserve shape. Gap intersections and coincident node counts are distinct. New mesh acceptance uses positive Jacobian, metric quality, scaled Jacobian, skewness and physical wall residual. Conventional mean ratio remains reported, not the sole gate.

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
python -u benchmarks/008_single_pin_cooling_reference/run.py
```

The command above generates and plots meshes only. After reviewing the mesh-only figures, the separately invoked `runSteady.py` performs the steady convergence study (not part of this development). Then, only after steady qualification:

```bash
python -u benchmarks/008_single_pin_cooling_reference/runTransient.py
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

![Measured structured candidate transition65 (gate True)](structuredMeshReview/transition65/planes.png)

![Measured independent axial field reduction](structuredMeshReview/axialFieldReduction.svg)

<!-- structured-mesh:end -->
