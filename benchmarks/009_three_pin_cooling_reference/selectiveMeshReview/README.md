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
