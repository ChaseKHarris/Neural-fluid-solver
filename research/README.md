# Research findings

Retain numerical evidence, negative results and method comparisons here, independently of the physical flow verification sequence.

| Study | Finding / scope | Evidence |
|---|---|---|
| Independent multilevel algebra, Stokes and scalar Poisson | Operator and preconditioner comparisons; not turbulent flow validation | [Numerical methods report](numericalMethods.md) |
| POD / reduced-order experiments | Reconstruction quality is not predictive accuracy; preserve held-out tests and negative results | [Numerical methods report](numericalMethods.md#3-model-reduction-and-scientific-machine-learning-exploratory-results) |
| Numerical operator consolidation | Sparse CG/GMRES, reusable LU, optional AMG, POD/SVD, timing | [Operator guide (historical)](../archive/documentation/numericalOperators.md), [notebook](notebooks/05NumericalOperators.ipynb) |
| Periodic helical prism mesh | 36 transverse and 14 full-turn cases, refinement and quality sensitivity | [Mesh research](mesh_quality/README.md), [results](mesh_quality/resultsSummary.json) |
| Cylindrical flow and heating | Fully developed radial finite-volume verification against exact profiles | [Active case 000](../benchmarks/000_single_cylindrical_channel/README.md) |

## Mesh research highlights

| Finding | Recorded evidence |
|---|---|
| Core edge optimization | Six passes: 2,938 → 2,956 triangles; core first-percentile quality 0.7023 at pass six |
| Common axial topology | Fixed angular rays eliminate accumulated full-turn harmonic deformation for supported geometry |
| Radial transition | Two transition cells outperformed three/five in the tested configuration |
| Full-turn combined candidate | 1,157,248 prisms; min quality 0.1312; q01 0.2373; no q below 0.05; exact periodic seam |
| Remaining error | Max wall-centroid residual 0.107 mm; 0.0506% volume error; not a CFD-qualified mesh |
| Inflation | Very thin radial layers can dominate isotropic shape-quality failures |

![Axial plane sensitivity](mesh_quality/plots/3D-axialPlanes.svg)

![Transverse worst-element neighborhoods](mesh_quality/plots/layerHotspots.svg)

## Reusable notebooks

[Scalar verification](notebooks/01ScalarVerification.ipynb) · [Dry beam](notebooks/02DryBeam.ipynb) · [POD](notebooks/03Pod.ipynb) · [Historical verification](notebooks/04HistoricalVerification.ipynb) · [Numerical operators](notebooks/05NumericalOperators.ipynb).

Archived data and prior case designs: [archive](../archive/README.md). New results should state the physical/numerical question, frozen inputs, code revision, errors, cost, limitations and negative outcomes; keep accepted flow references in the active benchmark folders.
