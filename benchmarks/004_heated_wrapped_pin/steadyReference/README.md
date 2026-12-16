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

## Further measured checks

The historical P1 prism half-pitch pilot (3,339 nodes, 9° nodal planes) converged momentum in 23 iterations, with relative update 1.59e-4 and mass imbalance 2.78e-10. **Rejected thermal result:** energy imbalance 2.69%, local minimum temperature 281.76 K (below inlet 293.15 K), and wall-normal gradient relative L2 error 100.67%. Mere algebraic convergence is not sufficient. [Raw pilot](legacy_pilot_rejected.json).

![Rejected historical linear-prism wall temperature, not reference](legacy_rejected.jpg)

Further radial size-transition experiments are in [core_grading.json](core_grading.json). At 96 sectors, adaptive core blend 0.8 reduces maximum adjacent radial corner-edge ratio 6.76→3.34 and P95 2.97→1.87, while min SJ decreases 0.540→0.507. At 24 and 48 sectors the same blend pushes the SJ below the section threshold, so it remains an opt-in experimental option, not the default in the ongoing 3D refinement matrix. The source also provides P1 triangle linearization of the normal contour (positive corner areas in all measured candidates), a separate wall-fitted linear mesh baseline distinct from the original unstructured triangles.

## Fully developed helical diagnostic

This independent 2D3C screw-invariant calculation solves momentum and energy at each section resolution. It does **not** impose the developing inlet profile and cannot establish the developing half-pitch reference. Its arbitrary thermal bulk datum is chosen so the bulk rise over 25.4 mm is consistent with the applied flux. Peak wall rise below is integrated/evaluated on pin edges, not a developing inlet-to-outlet maximum.

| Sectors | Section nodes | Nonlinear update | Pressure drop over half pitch Pa | Peak wall rise K | Recovered pin gradient relative L2 |
|---:|---:|---:|---:|---:|---:|
| 24 | 912 | 1.13e-4 | 144.239 | 5.18774 | 2.802% |
| 48 | 2,544 | 1.11e-4 | 141.015 | 5.53708 | 1.785% |
| 96 | 7,392 | 9.33e-5 | 138.718 | 5.78115 | 0.820% |

Peak rise changes 6.31% then 4.22% relative to finer fields, despite the 96-sector recovered gradient error being below 1%; these are **not** thermally converged. [Measured diagnostic rows](helical_diagnostic.json). The 192-sector diagnostic and developing 3D blended-core retries are in progress at this checkpoint.

![Measured diagnostic convergence](helical_diagnostic.jpg)

## Continuing work

[Experimental solver branch and half-pitch runner](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/research/steady-normal-contour/benchmarks/meshConvergence004) · [GitHub Actions refinement workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49703722944). The branch retains the earlier quadratic-volume solver snapshot rather than replacing later main-branch source. The updated workflow attempts finer resolutions even if coarse thermal pilots fail; the hosted-runner cap is 110,000 nodes and a capped candidate is explicitly not solved. Larger resources or a more memory-efficient preconditioner may be necessary. No selected developing reference, cross-family solution agreement, or speedup is claimed.

The separate wall-fitted linear-prism pilot (3,432 nodes, 18° spacing) passed hydraulic nonlinear update 1.83e-4 and mass balance 1.04e-10, but its volume min SJ was 0.0166 (very elongated triangular layer cells), gradient relative L2 error was 32.24%, thermal imbalance 165.34%, and temperature undershoot 2.43 K. It is rejected as both a mesh and thermal reference; do not compare its solve time against the historical mesh or promote it for CFD. [Raw diagnostic](wall_fitted_linear_pilot_rejected.json).
