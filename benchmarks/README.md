# Benchmark gallery

Start with the geometry and boundary-condition figure, then inspect the actual mesh/quality panels, mesh or rank convergence, and solver-result figures. Each overview is figure-first; `DETAILS.md` retains the numerical tables, limitations, provenance and earlier study notes.

| ID / benchmark | Evidence | Key figures |
|---|---|---|
| [000 — Heated cylindrical pipe](000_single_cylindrical_channel/README.md) | Accepted exact radial verification | [Mesh](000_single_cylindrical_channel/reviewFigures/radialMesh.svg) · [Profiles](000_single_cylindrical_channel/profiles.svg) |
| [001 — Heated lid cavity](001_heated_lid_cavity/README.md) | 13 runs; late-transient screen passed | [Mesh](001_heated_lid_cavity/reviewFigures/meshPlanes.svg) · [Fields](001_heated_lid_cavity/plots/fields.svg) |
| [002 — Bare heated annulus](002_heated_annulus/README.md) | 7 runs; preliminary | [Mesh](002_heated_annulus/reviewFigures/meshPlanes.svg) · [Quality](002_heated_annulus/reviewFigures/quality.svg) |
| [003 — Stepped heated annulus](003_stepped_annulus/README.md) | Multiple executed solver/mesh studies; thermal convergence open | [Mesh](003_stepped_annulus/graded/plots/mesh-meridional.svg) · [Latest quality](003_stepped_annulus/graded/refined/next/plots/quality-minQ.svg) |
| [004 — Wrapped pin, 3D and helical](004_heated_wrapped_pin/README.md) | Measured steady comparisons; thermal convergence open | [Quality planes](004_heated_wrapped_pin/reviewFigures/meshPlanes.svg) · [3D poor cells](004_heated_wrapped_pin/reviewFigures/poorCells3D.svg) |
| 005 — Retired | Plan only; no executable or measured result | [Archive 900](../archive/benchmarks/900_planned_wrapped_pin_transient/README.md) |
| [006 — Coupled helical planes](006_coupled_plane_wrapped_pin/README.md) | 24 measured steady solutions | [Mesh](006_coupled_plane_wrapped_pin/figures/mappedMesh.svg) · [Axial errors](006_coupled_plane_wrapped_pin/reviewFigures/axialErrors.svg) |
| [007 — POD and solver acceleration](007_pod_wrapped_pin/README.md) | 21 steady ROM cases; five accepted; refined transient incomplete | [Rank sensitivity](007_pod_wrapped_pin/figures/rankSweep.svg) · [Solver comparison](007_pod_wrapped_pin/reviewFigures/selectedComparison.svg) |
| [008 — Single-pin cooling](008_single_pin_cooling_reference/README.md) | Mesh-only development; structured candidates pass shape gate; new CFD qualification pending | [Targeted mesh](008_single_pin_cooling_reference/targetedMeshReview/README.md) · [Hybrid](008_single_pin_cooling_reference/hybridMeshReview/README.md) · [Structured and axial fields](008_single_pin_cooling_reference/structuredMeshReview/README.md) · [Earlier CFD](008_single_pin_cooling_reference/review/README.md) |
| [009 — Three-pin cooling](009_three_pin_cooling_reference/README.md) | Mesh-only development; metric gate unresolved; scalar P2 verified, new CFD qualification pending | [Targeted mesh](009_three_pin_cooling_reference/targetedMeshReview/README.md) · [Hybrid](009_three_pin_cooling_reference/hybridMeshReview/README.md) · [Structured](009_three_pin_cooling_reference/structuredMeshReview/README.md) · [Latest cubic / P2 results](009_three_pin_cooling_reference/advancedMeshReview/README.md) · [Earlier CFD](009_three_pin_cooling_reference/review/README.md) |

The active IDs are stable because they appear in run scripts, saved checkpoints, CI jobs and historical cross-references. The retired ID is not reused. Earlier independent experiments remain under [archive](../archive/README.md) and [research](../research/README.md).

## Current experimental mesh development

[Selective swept refinement and P3 verification — draft PR #2](https://github.com/ChaseKHarris/Neural-fluid-solver/pull/2) · [Measured research report](https://github.com/ChaseKHarris/Neural-fluid-solver/blob/mesh/selective-sweep-refinement/benchmarks/009_three_pin_cooling_reference/selectiveMeshReview/README.md) · [Benchmark execution and artifacts](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49624874958). Research branch only; no production mesh or CFD qualification implied.

## Figure conventions

- Setup figures are geometry/BC diagrams, clearly distinguished from computed meshes and fields.
- Mean-ratio shape quality is normalized to 0–1 (1 best). 2D planes show all triangles; filtered 3D figures show only cells below the stated threshold. Filtering never removes cells from analysis.
- Historical structured meshes can be reconstructed exactly from recorded counts; wrapped-pin plots use the retained measured section and physical sweep. Such reconstruction is identified in each figure. Missing field archives are not replaced by invented contours.
- Mesh-quality plots, nonlinear convergence, physical conservation and spatial/temporal convergence are separate evidence. Numerical convergence is not physical validation.
- For a new study, save input/provenance, actual mesh planes and quality, refinement sensitivity (including rejected candidates), local velocity/temperature fields, conservation and computational cost. Preserve raw summaries and links to field archives.
- `node benchmarks/shared/renderArchivedFigures.mjs` regenerates the additional SVG figures from the retained JSON evidence without running CFD. Node is optional for documentation only. Active cooling studies generate their PNG/README galleries with the Python solver workflow.

[Model API](../src/numericalResearch/MODEL.md) · [Solver documentation](../src/numericalResearch/solvers/README.md) · [Meshing documentation](../src/numericalResearch/meshing/README.md)


[Quadratic offset mesh regression for 002 and 004](offsetRegression/README.md): measured bare analytical checks, biased wrapped-pin meshes and steady hydraulic/thermal sensitivity. No developing 3D qualification yet.
