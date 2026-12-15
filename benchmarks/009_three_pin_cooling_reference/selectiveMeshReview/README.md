# Selective swept mesh refinement and independent axial P3

Research-only development; no production CFD or thermal qualification. Source: retained L0 three-pin archive from [workflow 49604054824](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49604054824). The frozen metric threshold remains 0.08.

## Conforming edge bisection

Every candidate is tested using the original parent's target axes and spacing at all axial slabs. Both adjacent triangles must be in the eligible local region, no exterior edge may split, and the exact axial midpoint curve retains the original physical geometry. At most one split per parent per pass. No candidate may increase the number of failed cells or decrease either parent's minimum metric quality.

Measured on GitHub Actions, [run 49624055008](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49624055008):

| Geometry | Candidate edges | Accepted | Nodes | Prisms | Failures before / after | Min metric |
|---|---:|---:|---:|---:|---:|---:|
| Linear sweep | 1404 | 0 | 63342 | 108836 | 825 / 825 | 0.028346 |
| Cubic sweep | 1965 | 0 | 63342 | 108836 | 2223 / 2223 | 0.008235 |

The operation passed the controlled curved-sweep tests (four failed cells to zero; min metric 0.447731 to 0.662082, volume unchanged). The real mesh rejects all simple bisections: the method is not selected to improve this geometry.

The workflow artifact contains the original/after quality-colored planes, transparent 3D hotspot figures and raw audited mesh data for both trials.

## Fixed-boundary local relocation

The second candidate optimizes only movable interior columns adjacent to failed triangles, excluding all core/support and exterior boundary columns. The squared log-quality deficit is differentiated against the frozen target axes; bound-constrained optimization is followed by actual metric, Bernstein and volume checks. The quality gate is unchanged. This is a linear geometry experiment, not a curved geometry qualification.

[Relaxation / P3 run 49624874958](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49624874958).

## Independent axial field convergence

Nine locally executed scalar weak-form manufactured cases on the same 25-plane cubic translated triangular geometry. Exact field sin(pi*z); end planes fixed to zero. Fine geometry quadrature is independent of the field discretization. Assembly uses five axial Gauss points per fine geometry slab; error uses eight. The measured final h-halving rates are:

| Order | L2 rate | Gradient rate |
|---|---:|---:|
| P1 | 1.976880 | 0.988575 |
| P2 | 3.001203 | 1.989454 |
| P3 | 3.993408 | 2.991797 |

| Order | Field planes | Scalar nodes | Relative L2 | Relative gradient error |
|---|---:|---:|---:|---:|
| P1 | 3 | 9 | 0.213512688 | 0.435227992 |
| P1 | 5 | 15 | 0.056249176 | 0.224329664 |
| P1 | 9 | 27 | 0.014289464 | 0.113056646 |
| P2 | 5 | 15 | 0.021894007 | 0.088603433 |
| P2 | 9 | 27 | 0.002790816 | 0.022764113 |
| P2 | 17 | 51 | 0.000348561 | 0.005732783 |
| P3 | 7 | 21 | 0.001977121 | 0.011839399 |
| P3 | 13 | 39 | 0.000125561 | 0.001514428 |
| P3 | 25 | 75 | 0.0000078835 | 0.000190383 |

All relative algebraic residuals below 1.6e-14 in these tests. This verifies axial order for an exact axial-only field, not general transverse/near-wall accuracy. Independent P3 is available only in the scalar verification operator, not the production solver.

## Reproduction

Download the source artifact from the linked workflow and extract it. Execute from repository root after installing the development dependencies.

```bash
python -m pytest -q tests/testSelectiveSweepRefinement.py tests/testFrozenMetricRelaxation.py tests/testAxialP3.py tests/testAdvancedSweep.py
python -u benchmarks/009_three_pin_cooling_reference/runSelectiveRefinement.py --archive source-three --output selective-results/linear
python -u benchmarks/009_three_pin_cooling_reference/runSelectiveRefinement.py --archive source-three --output selective-results/cubic --blend 1
python -u benchmarks/009_three_pin_cooling_reference/runSelectiveRefinement.py --archive source-three --output selective-results/relaxed --relax --passes 0 --iterations 60
python -u benchmarks/009_three_pin_cooling_reference/runAxialOrderComparison.py --archive source-three --output selective-results/axial --relaxed selective-results/relaxed/refinedSweep.npz
```

The runner writes JSON, mesh archive and quality plots. No change to the production model or solver API has been made.


## Measured protected interior-strip iteration (actual L0 mesh)

Source: archived 27-plane L0 three-pin geometry, 63,342 nodes and 108,836 prisms. The first unconstrained relaxation was measured in Actions 49624874958. Three additional protected variants were executed locally on the downloaded exact source archive. The target metric axes, spacing, threshold 0.08, topology, physical boundary nodes and stationary core are unchanged. Wall distances are nearest distances to the original polygonal transverse boundary at the geometry planes, not true analytic wall-normal heights or a y+ verification.

| Candidate | Failed cells | Minimum frozen q | Minimum scaled J | First-two-row wall-distance ratio range | Inflation 1 / 2 failures | Transition 1 / 2 failures |
|---|---:|---:|---:|---|---|---|
| Original | 825 | 0.0283463 | 0.406054 | 1 / 1 | 408 / 120 | 294 / 3 |
| Unconstrained | 114 | 0.0517813 | 0.163818 | 0.8628–3.5613 | 99 / 15 | 0 / 0 |
| Protected A | 285 | 0.0327033 | 0.381804 | 0.8655–1.2200 | 279 / 6 | 0 / 0 |
| Protected B | 249 | 0.0347047 | 0.389472 | 0.8833–1.3400 | 243 / 6 | 0 / 0 |
| Protected C (smoothed) | 327 | 0.0349839 | 0.406054 | 0.9617–1.3750 | 276 / 30 | 21 / 0 |

B reduces failures by 69.8%, retaining 95.9% of the original minimum scaled Jacobian and both transition strips pass. C retains the original minimum scaled Jacobian but leaves more failures. All candidates have positive Bernstein bounds, unchanged cell counts and conserved volume to floating-point tolerance; all fail the original frozen-metric gate. Optimizers reached iteration limits, not a certified optimum. B is the leading protected candidate for inspection only, not production acceptance.

Reproduce the trial and mesh-colored section plots using:

```bash
python -m pytest -q tests/testProtectedStripRelaxation.py
python -u benchmarks/009_three_pin_cooling_reference/runProtectedStripStudy.py --archive targeted-mesh-three.zip --output protected-strip-results
```

The output includes raw geometry, per-trial JSON, matched transverse planes at three elevations and pin-wire junction detail plots. Metric plots use a common 0–0.25 colorbar with upper saturation and red outlines for q < 0.08; physical scaled Jacobian uses 0–1. The local protected-annulus regression passed. No additional CFD calculations were executed.


## Radial-first helical strips and regenerated stationary core

Locally measured on the same 27-plane L0 archive. Experimental functions: [radial rows](../../../src/numericalResearch/meshing/helicalRadialMesh.py), [helical column search](../../../src/numericalResearch/meshing/helicalStripSearch.py), [core generation](../../../src/numericalResearch/meshing/coarseCore.py). Direct radial generation inverted cells and is rejected. Staged generation uses Protected B angular correspondence and a 25% displacement toward the new first-two-row target; the transition interface remains fixed. Six-interval case uses nominal pin/wire first distances 110/60 µm and growth 1.4. These are geometric targets, not validated physical wall-normal or y+ spacing.

| Candidate | Nodes | Prisms | Failed frozen q < 0.08 | Minimum frozen q | Minimum scaled J |
|---|---:|---:|---:|---:|---:|
| Original | 63342 | 108836 | 825 | 0.02835 | 0.40605 |
| Protected B | 63342 | 108836 | 249 | 0.03470 | 0.38947 |
| Staged 6 interval target | 63342 | 108836 | 207 | 0.03620 | 0.35846 |
| Helical column search | 63342 | 108836 | 192 | 0.03620 | 0.35521 |
| Rebuilt core 1.2 mm | 58482 | 99476 | 192 | 0.03620 | 0.32778 |

All 192 failures remain in inflation row 1. Search uses 30, 15 and 7.5 µm steps; sampled local scaled-J floor 0.35, reference wall-distance bounds 0.7–1.5. The complete linear strip sweep has positive exact quadratic determinant minimum 3.05174e-12 m³ in the equilateral reference convention. The regenerated stationary core has positive planar areas and relative area error 1.18e-15, with no missing interface edges. The new core inherits the nearest original core metric (not re-fitted); 1.2, 0.9, 0.65 and 0.45 mm lattice seeds all produced zero core metric failures. The 1.2 mm candidate is the lowest-node trial.

Gap audit: six shortest polygon-to-polygon clearance lines on each of 27 planes (162 lines), minimum clearance 1.20115 mm, 14 intersected cell intervals across that minimum gap, minimum count over all sampled lines 9, maximum interval length 1.099 mm. These are transverse line intersections, not a full orthogonal gap-resolution or wall-normal grid requirement. Composite pin/wire contact has no internal fluid gap. No positive clearance/contact topology changes have yet been benchmarked.

All trials are geometry/mesh research, not production CFD or mesh qualification. The direct generator is not robust to arbitrary concave contours; the accepted geometric candidate depends on the archived seed and original stationary support. The complete local benchmark scripts, numerical JSON and generated plots were provided separately in the development session. GitHub module versions have not yet been CI-verified.
