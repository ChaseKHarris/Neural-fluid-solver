# 002 — steady 3D quadratic annulus versus accepted 2D reference

**Partial verification, not a qualified 3D reference.** This is a full 360° Cartesian volume mesh and steady Navier–Stokes/energy calculation on the same heated bare annulus as [002 steady axisymmetric reference](../steadyReference/README.md). The original hydraulic outlet traction is retained for the primary comparison. No wire, turbulence closure, transient marching, symmetry reduction or external CFD solver is used.

## Geometry, physics and boundary equivalence

| Quantity | Value |
|---|---:|
| Pin OD / duct ID | 7.62 / 16 mm |
| Span | 25.4 mm |
| Mean developed annular inlet speed | 0.05 m/s |
| Inlet temperature | 293.15 K |
| Pin heat flux | 5,000 W/m² |
| Fluid density / viscosity | 1000 kg/m³ / 0.001 Pa·s |
| Conductivity / heat capacity | 0.6 W/m/K / 4180 J/kg/K |

Both walls no-slip; outer wall adiabatic; thermal outlet zero diffusive flux. Primary 3D outlet zero gauge total traction. The 2D benchmark prescribes the exact fully developed axial velocity everywhere and derives the pressure drop analytically. At a finite 3D outlet that velocity entails tangential viscous traction μ du_z/dr, whereas zero total traction does not. Therefore a separate **developed-traction** diagnostic imposes the analytically consistent tangential viscous traction, retaining zero normal gauge traction. It is not a replacement for the original boundary condition. An **exact-velocity** diagnostic bypasses the hydraulic solve and integrates the 3D scalar equation with an interpolated analytical velocity and analytical pressure; those hydraulic values are not predictions.

## Mesh and quality

![Executed curved volume mesh transverse section, inlet wall node-plane detail and solved thermal field](mesh_and_field.jpg)

The normal-contour algorithm uses the same tanh radial stretching (2.5) and quadratic axial grading as the 2D reference. Curved Q8 cross sections and quadratic three-plane extrusion form 24-node tensor-product volume elements. The center region is solid and excluded. All rows use positive quadrature Jacobians; the finest completed energy-only mesh has 76,440 nodes, 12,288 cells, first radial spacing 10.332 µm and first axial spacing 24.805 µm. Minimum section and volume scaled Jacobians 0.99999059 and 0.99999977. This quality measure indicates orthogonality, not aspect-ratio adequacy or gradient convergence. The wall and inlet corner are deliberately anisotropic; further local grading is required for direct wall-gradient recovery.

## Measured comparison

![Measured wall-temperature and axial velocity profiles and direct gradient refinement](comparison.jpg)

All reported 3D rows use a direct steady Galerkin energy solve on the full volume FE geometry. The pressure drop is inlet minus outlet area-weighted pressure, bulk temperature is velocity-weighted, and wall gradient is evaluated from the element derivatives at physical heated-wall quadrature points, not assigned q/k. Velocity L2 uses the analytical field at the physical 3D quadrature points; temperature L2 compares excess temperature to the independent interpolated 2D reference. Energy imbalance includes advective and conductive end heat flows. The 2D wall-gradient metric uses wall-node quadrature weights, so its sampling is not identical to the 3D metric. Times are observed total local elapsed seconds, not a controlled timing benchmark.

| Mode | Strong residual correction | θ×r×z | Nodes | Δp Pa | Velocity L2 % | Peak wall rise K | Bulk rise K | Temperature L2 % | Wall gradient L2 % | Physical energy error % | Minimum rise K | Elapsed s |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D accepted | — | 1×128×256 | 131,841 | 0.860336 | analytical | 4.373501 | 0.093397 | reference | 0.304 | 0.01585 | ~0 | — |
| coupled | No | 8×8×8 | 3,536 | 0.776854 | 1.318 | 4.412036 | 0.090902 | 4.859 | 4.403 | 2.329 | -0.01745 | 25.6 |
| coupled | No | 8×12×12 | 7,600 | 0.796190 | 1.019 | 4.441227 | 0.090087 | 3.774 | 2.911 | 3.086 | -0.02775 | 86.1 |
| developed-traction | No | 8×8×8 | 3,536 | 0.800682 | 1.269 | 4.441616 | 0.095863 | 2.100 | 4.399 | 2.396 | -0.03086 | 25.5 |
| developed-traction | No | 8×12×12 | 7,600 | 0.817000 | 0.973 | 4.420490 | 0.095752 | 0.863 | 2.910 | 2.344 | -0.01236 | 90.7 |
| developed-traction | Yes | 8×8×8 | 3,536 | 0.860674 | 0.264 | 4.375415 | 0.093477 | 0.996 | 4.399 | 0.017 | -0.00537 | 26.7 |
| exact-velocity | No | 8×8×8 | 3,536 | 0.860336 | 0.249 | 4.384544 | 0.093501 | 1.003 | 4.399 | 0.009 | -0.00523 | 6.1 |
| exact-velocity | No | 8×16×16 | 13,200 | 0.860336 | 0.249 | 4.377063 | 0.093447 | 0.121 | 2.180 | 0.009 | -0.00033 | 10.0 |
| exact-velocity | No | 12×16×16 | 19,800 | 0.860336 | 0.050 | 4.374896 | 0.093417 | 0.099 | 2.180 | 0.009 | -0.00034 | 16.3 |
| exact-velocity | No | 12×24×24 | 43,512 | 0.860336 | 0.050 | 4.375124 | 0.093405 | 0.039 | 1.456 | 0.019 | -0.00010 | 49.0 |
| exact-velocity | No | 12×32×32 | 76,440 | 0.860336 | 0.050 | 4.375067 | 0.093404 | 0.030 | 1.097 | 0.020 | -0.00004 | 155.7 |

## Solver finding and disposition

The original equal-order 3D stabilization was inherited from linear elements. Its momentum strong residual lacked the nonzero viscous second derivatives of quadratic interpolation. On the **same 8×8×8 mesh** with matched traction, the optional laminar correction adds −ν(Δu+∇∇·u) consistently in SUPG/PSPG: pressure moves from 0.800682 Pa (−6.93%) to 0.860674 Pa (+0.039%), physical heat error from 2.396% to 0.0167%, velocity L2 error from 1.269% to 0.264%. Nonlinear convergence and global mass balance passed in the matched cases; the corrected coarse temperature undershoot is still −0.00537 K. A Hessian check reproduces z² second derivatives to 4.1e−8 absolute and normalized partition-of-unity Hessian error 1.9e−11. The correction uses central reference-coordinate differentiation of the physical gradients transformed to Cartesian coordinates; defaults are unchanged, and this is not a turbulent or helical validation.

With analytical velocity the finest completed mesh has a peak wall-rise error 0.0358%, full-temperature L2 0.0298%, physical heat imbalance 0.0204% and recovered wall-gradient error 1.0971%. This isolates the thermal discretization from pressure and velocity errors; it does **not** verify the solved 3D momentum field on that mesh.

Development gates: hydraulic/linear residual convergence; mass imbalance <2e−6; matched-traction pressure and velocity errors <1%; peak, mean and bulk temperature changes <1% on successive independent refinement; wall gradient L2 <1%; physical energy imbalance <0.1%; minimum rise no more than 0.001 K below inlet. Original-traction pressure/velocity differences are not pure discretization error; quantify separately. No 3D reference accepted until the actual solved fields and mesh convergence satisfy the applicable gates. The original 3D treatment fails the pressure and thermal balance checks on both completed resolutions. The corrected original-traction coarse attempt has not passed: at Picard iteration 10 the relative field update was 0.273, and a later 480-iteration linear attempt gave algebraic residual 2.29e−4 against the 1e−9 target. This is an in-progress/rejected iterate, not a measured steady field. Further refinement and consistent momentum verification are necessary. Do not treat the existing 2D reference as having been replaced.

## Reproduce and inspect

The experimental quadratic solver lives on [research/steady-normal-contour](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/research/steady-normal-contour); the default branch retains the accepted 2D reference. [3D benchmark driver and plotting code](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/research/steady-normal-contour/benchmarks/002_heated_annulus/steady3D). [Independent CI refinement branch](https://github.com/ChaseKHarris/Neural-fluid-solver/tree/research/annulus3d-verification) contains the continuation matrix; the [queued CI run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49705552601) is not represented as completed measurements.

From the research branch root, install the repo and run:
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m pip install -e '.[dev,amg]'
python benchmarks/002_heated_annulus/steady3D/run.py --mode coupled --nt 8 --nr 8 --nz 8 --schemes galerkin
python benchmarks/002_heated_annulus/steady3D/run.py --mode developed-traction --nt 8 --nr 8 --nz 8 --consistent --schemes galerkin
python benchmarks/002_heated_annulus/steady3D/run.py --mode exact-velocity --nt 12 --nr 24 --nz 24 --schemes galerkin
python benchmarks/002_heated_annulus/steady3D/plot.py
```
[All measured metrics and linear/nonlinear diagnostics](results.json). Raw per-run nodal NPZ and progress CSV are generated by the driver or CI; NPZ files are not committed to main. The original 2D benchmark and transient results remain unchanged.
