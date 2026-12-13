# 000 — Single cylindrical channel

**Purpose:** Fully developed laminar flow and heat transfer.

![Geometry and boundary conditions](case.svg)

**Geometry / BCs:** Circular pipe, D = 1 mm, L = 200 mm. Use a fully developed velocity and thermal inlet profile, or prescribe the analytical axial pressure gradient and bulk temperature datum. Outlet gauge pressure 0 Pa.

**Inputs:** constant-property water: ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K). Ū = 0.10 m/s; Tbulk,in = 293.15 K. q″ = 500 W/m². No slip, impermeable exterior walls; no buoyancy. Steady.

**Evaluate:** Axial velocity profile, mass flow, bulk temperature rise, wall-to-bulk temperature, Nusselt number; establish radial mesh convergence against exact solutions.

**Status:** Analytical reference available; radial finite-volume implementation added. Not an entrance-region 3D solution.

## Exact reference and execution

Fully developed laminar solution: pressure drop **640 Pa**, mass flow **7.8539816e-5 kg/s**, bulk temperature rise **0.956938 K**, wall-to-bulk temperature difference **0.190972 K**, Nu **4.363636**. The prescribed pressure gradient is not an independent prediction.

```bash
python -m numericalResearch.solvers.fullyDevelopedPipe benchmarks/000_single_cylindrical_channel/case.json benchmarks/000_single_cylindrical_channel/reference.json
```

The source module uses the maintained sparse LU API. Radial meshes: 8, 16, 32, 64 cells; analytical axial reconstruction. A local isolated check using SciPy SuperLU (same backend, not the full repository checkout) gave finest velocity/temperature relative L2 errors of 0.0106% / 0.0187%. Re-run the command in the installed repository before accepting its generated numerical reference. No temporal study is required for this exact steady problem.
