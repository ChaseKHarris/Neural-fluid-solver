> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 000 — Single cylindrical channel

**Status: existing reference accepted for the fully developed axisymmetric formulation; not a general 3D CFD validation.**

## Problem

![Problem geometry and boundary conditions](case.svg)

Steady laminar water flow, D = 1 mm, L = 200 mm, mean velocity = 0.10 m/s, bulk inlet temperature = 293.15 K, outlet gauge pressure = 0 Pa, no-slip wall and inward wall heat flux = 500 W/m². Constant properties: density 1000 kg/m³, viscosity 0.001 Pa·s, conductivity 0.6 W/(m·K), specific heat 4180 J/(kg·K). Re = 100. Fully developed momentum and thermal profiles.

**Physics:** pressure loss, radial velocity and temperature, wall temperature, heat transfer.

## Reference solution and hand calculation

**Method:** Conservative axisymmetric radial finite volumes, sparse direct LU, flow-rate constraint to predict the pressure gradient, and fully developed axial reconstruction. This is the reduced steady governing problem, not an entrance-region 3D simulation.

| Quantity | 64-cell reference | Analytical |
|---|---:|---:|
| Pressure drop (Pa) | 639.843788 | 640 |
| Mass flow (mg/s) | 78.539816 | 78.539816 |
| Bulk temperature rise (K) | 0.956938 | 0.956938 |
| Wall-to-bulk temperature (K) | 0.190938 | 0.190972 |
| Nusselt number | 4.364411 | 4.363636 |
| Outlet wall temperature (K) | 294.297876 | 294.297910 |

For fully developed flow, $u(r)=2\bar U(1-r^2/R^2)$, $\Delta p=32\mu\bar U L/D^2$, $\Delta T_b=4q''L/(\rho c_p\bar U D)$, and $Nu=48/11$ for uniform wall flux. Thus $T_w-T_b=q''D/(kNu)$.

Mass flow and bulk temperature rise are constrained by the formulation; they are consistency checks, not independent predictions.

![Numerical reference solution profiles](profiles.svg)

## Mesh quality and convergence

| Radial cells | Pressure drop (Pa) | Velocity L2 error (%) | Temperature L2 error (%) | Wall-to-bulk error (%) |
|---:|---:|---:|---:|---:|
| 8 | 630.153846 | 1.01342 | 1.17319 | 1.10126 |
| 16 | 637.509728 | 0.25710 | 0.29752 | 0.28188 |
| 32 | 639.375610 | 0.06451 | 0.07464 | 0.07088 |
| 64 | 639.843788 | 0.01614 | 0.01868 | 0.01775 |

![Mesh convergence](convergence.svg)

Radial cells are uniform, with positive annular measures and exact outer radius. This is a 1D radial discretization, so triangle/prism shape metrics are not applicable. Observed velocity/temperature orders: 1.999 / 1.999. Fine-grid GCI: pressure drop 0.0306%, wall-to-bulk temperature 0.0224%. Momentum/thermal residuals on finest mesh < 1e-12. All defined acceptance checks passed. No temporal convergence is needed for this steady formulation.

## Reproduce

```bash
python -m pip install -e .
python benchmarks/000_single_cylindrical_channel/run.py
```

The run file constructs a `Model` with a cylindrical `FluidDomain`, `RadialMesh`, material and physical boundary conditions, and invokes the [fully developed pipe solver](../../src/numericalResearch/solvers/fullyDevelopedPipe.py) on the [radial grid](../../src/numericalResearch/meshing/radialGrid.py). Frozen numerical evidence: [reference.json](reference.json). Reference v2 supersedes the earlier pressure-prescribed calculation. Use a new output folder when regenerating. The three targeted tests passed using local isolated source modules; a full repository checkout was unavailable.
