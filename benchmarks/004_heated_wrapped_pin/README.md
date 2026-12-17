# 004 — Wrapped pin: developing 3D and fully developed helical verification

**Executed:** three steady developing-flow closures on one common mesh; additional fully developed 2D3C refinement. Neither establishes a thermally grid-converged developing-flow reference.

[Current quadratic-only developing-flow verification](../meshConvergence004/README.md#19-quadratic-only-steady-refinement) uses the separately specified 5 kW/m² mesh-convergence case.

## 1. Geometry and boundary conditions

![Full-pitch heated wire-wrapped pin and helical coordinate mapping](figures/setup.svg)

| Pin / wire OD | Span = pitch | Mean inlet | Pin heat flux |
|---|---:|---:|---:|
| 7.62 / 1.50 mm | 50.8 mm | 0.8 m/s | 50 kW/m² |

293.15 K water, 0.7 junction fill, 0.4 mm wire-tip clearance, asymmetric inlet; adiabatic wire/duct, no slip, zero outlet traction.

## 2. Mesh and quality

![Actual common 3D mesh](figures/common3Dmesh.svg)

![Quality-colored actual reference-section node layers](reviewFigures/meshPlanes.svg)

![Full swept mesh showing only lower-quality cells](reviewFigures/poorCells3D.svg)

15,104 prisms, 10,335 nodes, 65 stations; measured minimum prism q = 0.30852. New quality figures are reconstructed from the retained first layer and physical screw sweep. Protected offset sites are not certified wall-normal inflation layers.

## 3. Mesh refinement of the helical 2D3C formulation

![Actual nested transverse discretizations](figures/helicalMeshes.svg)

![Measured pressure, thermal and divergence refinement trends](reviewFigures/helicalConvergence.svg)

Laminar pressure change 0.63% on the last transverse pair; peak temperature continues to change. The 3,776-triangle transported SST solve did not converge. The fully developed model does not have the developing inlet conditions of the 3D case.

## 4. Solver comparison — developing 3D

![Measured laminar, prescribed SST and transported SST results on the same mesh](reviewFigures/closureComparison.svg)

Prescribed SST is a nonstandard frozen-closure comparison. All three numerical solves converged; the wall thermal resolution remains unqualified.

## Measured spatial fields

<!-- archived-field-gallery:start -->
[All three closure field plots and provenance](fieldGallery/README.md).

![Wire-relative wall temperature](fieldGallery/wallMaps.png)

![Transported SST velocity, axial curl and temperature](fieldGallery/k_omega_sst.png)
<!-- archived-field-gallery:end -->

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/004_heated_wrapped_pin/run.py
```

[3D evidence](resultsSummary.json) · [Measured helical sequence](helicalResultsSummary.json) · [Stored mesh section](referenceSection.json) · [Full 3D fields and plots, CI](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49319171793) · [Detailed numerical record](DETAILS.md)


Use `python benchmarks/004_heated_wrapped_pin/runHelical.py` for the fully developed helical comparison.


## Quadratic offset mesh regression

[Biased circumferential Q8/T6 mesh, spatial quality figures, matched developed steady comparison and rejected SST result](../offsetRegression/README.md). Hydraulic screening is promising; thermal equivalence and developing 3D speedup remain open.
