# 004 — normal-contour inflation and half-pitch steady refinement

**Mesh development measured; coupled reference remains unqualified.** The old radial-ray mesh retained inaccurate, skewed elements at the wire transition even under refinement. The new Q8 cross-section follows the exact tangent bridge, wire arc and pin arc with offset intersections carried along each successive contour. A graded outer-wall inflation stack is also added. A cubic Hermite transition blends near-wall normals into the radial core; this is not the previous Q8/T6 ray mesh.

![Actual measured node planes, full section and enlarged wire transition](normal_contour_mesh.jpg)

| Sectors | Inner / core / duct rows | Section nodes | First inner / duct layer µm | Minimum SJ | Inner-layer min SJ |
|---:|---:|---:|---:|---:|---:|
| 24 | 5 / 4 / 3 | 912 | 22.99 / 20.42 | 0.513 | 0.846 |
| 48 | 7 / 6 / 4 | 2,544 | 12.10 / 13.30 | 0.520 | 0.846 |
| 96 | 9 / 10 / 6 | 7,392 | 6.81 / 6.59 | 0.540 | 0.846 |
| 192 | 12 / 16 / 8 | 21,120 | 3.05 / 3.61 | 0.545 | 0.846 |

Positive Bernstein section Jacobian certificates on every candidate. The pure radial core had min SJ 0.389; the normal blend raises it above 0.51 in every section. The actual mesh plot still shows anisotropic wall elements and a localized core transition; cross-sectional scaled Jacobian does not establish 3D metric quality, wall solution resolution, or convergence. Corner aspect ratios as high as 98 are retained and explicitly measured; the inflation is intentionally anisotropic. Fine section alone has over 21,000 nodes. [Raw mesh measurements](mesh_results.json).

The first developing half-pitch trial uses 25.4 mm span but original 50.8 mm pitch, 0.8 m/s skewed inlet, 293.15 K, 5 kW/m² (matched prior 004 mesh-convergence study, **not** historical 50 kW/m²), no-slip solid walls and adiabatic wire/duct. The 10,032-node pilot utilized the initial unblended core version before the latest transition optimization. Its measured minimum volume scaled Jacobian was 0.348; the Schur–BiCGSTAB/ILU solve failed the strict momentum residual gate after 10 completed linear solves, 1,924 Krylov iterations and 213.50 seconds. No thermal field or speedup is accepted. See [rejected pilot](pilot_rejected.json) and [residual history](pilot_rejected_progress.csv). A stronger-conditioned Schur-GMRES retry uses the revised blended core; the experimental branch retains the full solver and refinement workflow. A half pitch is a new developing-flow problem, not a symmetry-equivalent full-pitch result.

Next qualification: full 3D positive volume-Jacobian gate, independently converge transverse and axial nodal spacing, strict nonlinear/linear residual and mass conservation, bounded thermal field and end heat balance, pin peak/mean temperature and **direct recovered wall-normal gradient**. Only then select reference and compare with legacy prism on the identical half-pitch problem. Old uniform triangular subdivision is not equivalent to wall-normal inflation. It must undergo the same thermal and quality checks; rejected fields must not be used for timing claims.

```bash
python benchmarks/004_heated_wrapped_pin/steadyReference/meshReview.py
```
