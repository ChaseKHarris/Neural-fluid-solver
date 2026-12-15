# Three-pin advanced geometry and independent fields

Measured from the L0 phase-aware archive (workflow 49604054824) and transition65 archive (workflow 49612575720). One-thread local container timings, single runs. No production steady or transient CFD.

## Limiting mesh regions

| Region | Cells | Minimum frozen metric | Failures below 0.08 |
|---|---:|---:|---:|
| Inflation 1 | 19968 | 0.02835 | 408 |
| Inflation 2 | 19968 | 0.05039 | 120 |
| Transition 1 | 19968 | 0.04017 | 294 |
| Transition 2 | 19968 | 0.07981 | 3 |
| Core | 28964 | 0.08081 | 0 |

All 825 metric failures occur in local strips; the core needs no extra refinement.

## Continuous geometry and propagated projection

![Measured wall geometry versus quality](curvatureQuality.svg)

| Spline blend | Wall projection | RMS wall residual (µm) | Max residual (µm) | Bernstein determinant bound (m³) | Frozen metric min | Failures |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 15.466 | 115.001 | 3.110e-12 | 0.02835 | 825 |
| 0.5 | 0 | 14.005 | 95.764 | 2.937e-12 | 0.02314 | 1284 |
| 1 | 0 | 13.426 | 87.628 | 1.964e-12 | 0.00824 | 2223 |
| 0 | 0.5 | 10.365 | 87.203 | 2.981e-12 | 0.01263 | 1227 |
| 0 | 1 | 6.498 | 57.147 | 5.618e-14 | 0.00468 | 1644 |
| 0.5 | 0.5 | 9.614 | 74.246 | 2.678e-12 | 0.01038 | 1548 |
| 0.5 | 1 | 6.293 | 52.435 | 3.568e-14 | 0.00470 | 1842 |
| 1 | 0.5 | 9.212 | 63.648 | 1.416e-12 | 0.00812 | 2091 |
| 1 | 1 | 6.106 | 48.595 | 2.747e-13 | 0.00425 | 2157 |

The polynomial determinant bound is positive for every cell after local Bernstein subdivision, subject to floating point. Curved wall residual is the same implicit clearance metric as the previous review, sampled at nine points per wall face. Wall points at actual geometry planes are fixed. Projection acts at axial 1/3 and 2/3 stations and propagates through radial strips; the stationary interface is fixed. The curved candidates **do not pass the unchanged anisotropic metric gate**. They are retained for research, not selected for production.

## Independent field interpolation

![Measured scalar field tradeoff](fieldTradeoff.svg)

Manufactured field: axial sine envelope multiplied by a sum of Gaussian bumps following the three wire centerlines (width 1.2 mm, amplitude 0.8). The weak diffusion load is integrated from the analytical gradient with zero end-plane Dirichlet conditions and implied lateral flux. All cases integrate on the same 27-plane geometry at nine points per fine slab, with transverse P1 and independent axial P1/P2 fields. The near-wire error is measured within 2.25 mm of any wire centerline. Timing includes direct scalar assembly and separate SuperLU factorization/backsolve; not coupled momentum-pressure performance.

| Case | Scalar DOFs | Nonzeros | Global L2 (%) | Near-wire L2 (%) | Near-wire gradient (%) | Assembly (s) | LU factor (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| linear27 | 63342 | 1217706 | 0.762 | 1.385 | 19.45 | 1.543 | 5.932 |
| cubic27 | 63342 | 1217706 | 0.773 | 1.415 | 19.65 | 1.697 | 5.696 |
| cubic15 | 35190 | 878598 | 0.836 | 1.628 | 20.92 | 1.823 | 1.208 |
| cubic9 | 21114 | 508662 | 1.746 | 3.583 | 30.73 | 2.003 | 0.249 |
| coarsened15 | 33210 | 825930 | 0.812 | 1.597 | 20.68 | 1.767 | 1.016 |

The coarsened P2 15 trial uses 33,210 scalar DOFs (47.57% fewer than the original), but the underlying geometry does not satisfy the mesh metric gate. This is a scalar manufactured verification, not thermal or turbulent-flow accuracy evidence. Fine geometric quadrature is retained, so assembly need not become faster even though the global system is smaller.

[Complete measured data](study.json) · [Reproduction driver](../runAdvancedMesh.py)

Three focused polynomial/gradient regression checks were executed locally. The geometry-only mapping remains experimental. Full pressure/velocity, SST, thermal conservation and local wall cooling verification are outstanding.
