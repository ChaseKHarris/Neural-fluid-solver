# Nineteen-pin full-pitch mesh development

Run `examples/nineteenPinBundle.ipynb` or `python examples/checkNineteenPinMeshing.py`.
The example intentionally does not configure or run a flow solver.

## Verification status

**Shape-quality criterion passed; full boundary-layer mesh acceptance failed.**
The measured run for commit `9939fbe8af495687478bbda28c1414b056562c6e` is
[GitHub Actions run 49313887553](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49313887553).

| Metric | Verified value |
|---|---:|
| Full-pitch tetrahedra | 614886 |
| Nodes | 147086 |
| Minimum normalized tetrahedral mean ratio | 0.3085655446183051 |
| First percentile mean ratio | 0.5035064367241501 |
| Cells at or below 0.3 | 0 |
| Maximum screw-seam node mismatch (m) | 8.182674270850422e-18 |
| Maximum physical-wall centroid implicit-field residual (m) | 0.0005977585117571127 |

All signed volumes were positive, all six screw sectors stitched conformingly,
and the assembled mesh was face-connected. The last remaining sector defect
was removed by one field-projected wall-node move.

The shape-quality check does not establish geometry fidelity. The implicit
field is sampled on a background lattice; secondary bridge activation is
discontinuous in z. The wall residual is larger than the provisional inflation
first-height target, and the cut algorithm does **not** generate actual
wall-normal inflation layers. The notebook intentionally fails its final
acceptance assertion rather than representing the diagnostic mesh as validated
for CFD. Do not use it as an accepted boundary-layer mesh.

The next algorithmic requirements are geometry-event-aware boundary
reconstruction, adaptive wall resolution, and collision-aware offset layers
with protected seeds. Physical near-wall spacing also requires a specified
flow condition or first-cell-height requirement. Shape quality must be checked
again on the resulting mesh; the result above applies only to the diagnostic
cut tetrahedra.
