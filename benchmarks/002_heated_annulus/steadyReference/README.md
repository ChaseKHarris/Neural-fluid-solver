# 002 — steady laminar bare heated annulus reference

**Accepted for the steady axisymmetric laminar thermal problem; not a validation of the 3D prism/SST/transient solver.** The original geometry and material are unchanged: pin OD 7.62 mm, duct ID 16 mm, span 25.4 mm, developed axial inlet mean 0.05 m/s, water (1000 kg/m³, 0.001 Pa·s, 0.6 W/m/K, 4180 J/kg/K), inlet 293.15 K, pin 5 kW/m², adiabatic duct, outlet zero gauge traction and zero diffusive thermal flux.

The exact developed annular momentum profile and pressure drop are used because the inlet already prescribes this solution and constant-property energy is one-way coupled. The axisymmetric energy equation is solved directly in steady state with physical axial and radial diffusion, consistent Galerkin tensor-product quadratic elements, and temperature excess. No time-stepping, artificial diffusion, prescribed temperature field or externally supplied CFD solution. This is an independent continuum anchor for later 3D verification, not a matched timing comparison.

![Actual orthogonal wall/inlet mesh and computed temperature field](mesh_and_field.jpg)

The 64×128 element mesh illustrates thermal entrance-layer resolution. Radial faces use symmetric tanh grading (stretch 2.5), axial faces use z/L=(i/nz)^2; added midside nodes are included in node counts. All meridional elements are orthogonal (scaled Jacobian 1), but deliberately anisotropic. The inlet/heat-flux corner is included in the gradient error; its incompatible Dirichlet/Neumann point creates a local singularity.

![Independent radial and axial convergence](independent_convergence.jpg)

| Radial × axial elements | Peak wall rise K | Wall gradient L2 error % | Physical heat balance error % |
|---|---:|---:|---:|
| 32 × 256 | 4.37345682 | 0.638 | 0.01585 |
| 64 × 256 | 4.37349838 | 0.436 | 0.01585 |
| 128 × 64 | 4.37388565 | 0.654 | 0.01893 |
| 128 × 128 | 4.37362424 | 0.343 | 0.01766 |
| 128 × 256 | 4.37350097 | 0.304 | 0.01585 |
| 256 × 256 | 4.37350113 | 0.217 | 0.01585 |
| 256 × 512 (confirmation) | 4.37347650 | 0.212 | 0.01332 |

Select **128×256** (131,841 quadratic nodes): first radial element 2.293 µm, first axial element 0.388 µm. Peak rise changes by 0.00056% on diagonal confirmation; mean wall rise 3.294054 K and bulk rise 0.09339656 K. Peak absolute temperature 297.523501 K. Pressure drop 0.860336 Pa and mean velocity 0.05 m/s analytically. The direct derivative at heated-wall nodes (not imposed q/k) is compared to 8333.333 K/m, using axial lumped integration weights; the selected error is 0.304%. Energy includes diffusive end loss, explaining the difference from nominal advection-only 0.093573 K. The selected minimum temperature rise is roundoff, algebraic relative residual below 1e-12 and reaction-based energy error below 1e-11. The finest calculation used 525,825 nodes.

Development acceptance thresholds selected here: two successive independent radial and axial peak/mean/bulk changes <1%, recovered wall gradient L2 error <1%, integrated physical energy imbalance <0.1%, temperature undershoot <0.001 K; the independent confirmation is substantially better. Local wall-gradient pointwise maximum is **not** qualified at the inlet singularity. No general 3D velocity mesh convergence or SST qualification claimed. All metrics and solve times are in [results.json](results.json).

Reproduce from repository root:
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/002_heated_annulus/steadyReference/run.py
python benchmarks/002_heated_annulus/steadyReference/plotConvergence.py
```

## 3D cross-verification

[Measured full Cartesian quadratic-volume benchmark](../steady3D/README.md), including original and analytically matched traction cases, energy-only element verification and the outstanding wall-gradient gate. This does not change the accepted 2D reference.
