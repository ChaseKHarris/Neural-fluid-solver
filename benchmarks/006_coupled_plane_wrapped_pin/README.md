# 006 — Coupled helical planes: axial discretization and modal diagnostics

**Executed:** 24 steady solves across three closures. No validated thermal reference; 257 planes is only the finest available comparator.

## 1. Geometry and boundary conditions

![Common full-pitch wrapped-pin geometry and BCs](../004_heated_wrapped_pin/figures/setup.svg)

Physical inputs match [004](../004_heated_wrapped_pin/README.md). The exact helical mapping retains independent axial coefficients and physical Cartesian velocity components; no assumption of helically invariant flow.

## 2. Mesh and axial resolution

![Actual reference transverse section and axial basis grids](figures/mappedMesh.svg)

![Quality of the common measured transverse mesh, shown in physical planes](../004_heated_wrapped_pin/reviewFigures/meshPlanes.svg)

Fixed 236 triangles / 159 nodes per transverse plane; 5–257 axial planes. 49 is a targeted nonuniform grid. Positive analytic mapped Jacobians; chordal prism mean ratio is not a shape metric for the analytically mapped element.

## 3. Axial convergence and solver cost

![Measured pressure, wall and bulk temperature and computational cost](figures/axialConvergence.svg)

![Errors against the finest 257-plane comparator](reviewFigures/axialErrors.svg)

For transported SST, 129→257 planes changes peak wall rise 26.63% and thermal field 18.36%. Pressure and bulk rise are much less sensitive. No tested reduced grid passes the complete thermal accuracy gate.

## 4. Orthogonal modal decomposition of the existing fields

![Alternate-plane projection and interpolation errors](reviewFigures/holdout.svg)

These are offline compression and interpolation measurements, not predictive ROM solves. The direct numerical Galerkin study is [007](../007_pod_wrapped_pin/README.md).

## Measured spatial fields

<!-- archived-field-gallery:start -->
[All three closure field plots and provenance](fieldGallery/README.md).

![Wire-relative wall temperature](fieldGallery/wallMaps.png)

![Transported SST velocity, axial curl and temperature](fieldGallery/k_omega_sst.png)
<!-- archived-field-gallery:end -->

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/006_coupled_plane_wrapped_pin/run.py
```

[Inputs](case.json) · [Axial results](resultsSummary.json) · [POD summary](podSummary.json) · [Detailed numerical record](DETAILS.md)


`podStudy.py` requires the stored 004 solution archives. See the detailed record for source workflows.
