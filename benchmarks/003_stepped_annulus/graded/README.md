# 003 / A — Graded meridional and full 3D comparison

**26 completed runs; thermal convergence open.** [Main benchmark](../README.md) · [Detailed record](DETAILS.md)

## 1. Geometry and BCs

![Concentric annular constriction](../case.svg)
20 kW/m² pin and shoulder heating; 0.05 m/s inlet. Same geometry as the original orthogonal case.

## 2. Mesh and quality

![Actual meridional node layers](plots/mesh-meridional.svg)

![Actual transverse mesh](plots/mesh-transverse.svg)

![Angular quality sensitivity](plots/angular-quality.svg)

## 3. Mesh convergence

![2D pressure convergence](plots/2d-mesh-pressure.svg)

![2D wall temperature convergence](plots/2d-mesh-wall.svg)

![2D peak wall sensitivity](plots/2d-mesh-peak.svg)

![2D bulk heating](plots/2d-mesh-bulk.svg)

![2D velocity](plots/2d-mesh-velocity.svg)

![3D pressure convergence](plots/3d-mesh-pressure.svg)

![3D wall temperature](plots/3d-mesh-wall.svg)

![3D peak wall temperature](plots/3d-mesh-peak.svg)

## 4. Results

![Comparison across dimensions](plots/dimension-comparison.svg)

![Velocity field comparison](plots/dimension-velocity.svg)

![Thermal field comparison](plots/dimension-temperature.svg)

![Laminar/SST velocity difference](plots/model-velocity.svg)

![Laminar/SST thermal difference](plots/model-temperature.svg)

![Wall histories](plots/history-wall.svg)

[Inputs](case.json) · [Final results](finalResults.csv) · [Full summary](resultsSummary.json) · [Detailed record](DETAILS.md) · [Next periodic study](refined/README.md)
