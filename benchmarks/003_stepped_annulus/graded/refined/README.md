# 003 / B — Compact periodic 3D refinement

**12 completed runs, 700 timesteps; thermal convergence open.** [Main benchmark](../../README.md) · [Prior graded study](../README.md)

## 1. Geometry and mesh

![Concentric step geometry](../../case.svg)
![Actual graded meridional grid](../plots/mesh-meridional.svg)
![Measured angular quality screen](../plots/angular-quality.svg)
20 kW/m²; rotational repeat of two angular cells, Cartesian prism quadrature and three velocity components. Restricts circumferential disturbances.

## 2. Convergence

![Pressure versus angular resolution](plots/angular-pressure.svg)

![Mean wall temperature](plots/angular-wall.svg)

![Peak wall temperature](plots/angular-peak.svg)

![Bulk temperature](plots/angular-bulk.svg)

![Field sensitivity to angular/spatial/time refinement](plots/field-sensitivity.svg)

## 3. Results

![Pressure histories](plots/history-pressure.svg)

![Wall heating](plots/history-wall.svg)

![Peak wall heating](plots/history-peak.svg)

![Bulk heating](plots/history-bulk.svg)

[Measured results](finalResults.csv) · [Summary](summary.json) · [Detailed record](DETAILS.md) · [Latest extension](next/README.md)
