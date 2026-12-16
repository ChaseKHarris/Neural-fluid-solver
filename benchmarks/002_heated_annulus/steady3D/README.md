# 002 — steady 3D quadratic annulus versus accepted 2D reference

**Qualified for the steady, laminar, matched-developed-traction 3D annulus (see Section 7). The zero-total-traction outlet variant remains unqualified.** This is a full 360° Cartesian volume mesh and steady Navier–Stokes/energy calculation on the same heated bare annulus as [002 steady axisymmetric reference](../steadyReference/README.md). The original hydraulic outlet traction is retained for the primary comparison. No wire, turbulence closure, transient marching, symmetry reduction or external CFD solver is used.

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

## 6. Mixed pressure and conservative energy qualification (continuation)

**Disposition:** the previous failed equal-order momentum solve is corrected for this annulus. Complete reference qualification also requires passing the independent mesh-refinement, physical energy and minimum-temperature gates. Do not replace the accepted 2D reference with a rejected 3D field.

### Source corrections

* Use continuous Q1/P1 × P1 pressure on corner stations with Q8/T6 × P2 velocity and geometry. Pressure prolongation uses exact reference-coordinate corner weights, including shared side and axial midsides. The continuity and gradient blocks are assembled using the pressure map; PSPG is not required on this experimental mixed-order branch. The equal-order correction with viscous strong residual remains an explicitly selectable diagnostic. The mixed-order solver uses Galerkin momentum, with optional existing grad-div stabilization; high-Reynolds-number, helical and transient applications are not validated here.
* Solve the steady excess-temperature equation using conservative divergence-form transport and physical outward face advection. Consistent SUPG includes the divergence and diffusion terms in the strong residual; its time scale uses the actual element Jacobian metric rather than the volume-equivalent length. This preserves the algebraic total-energy balance without clipping temperature. The physical recovered end-flux balance is tested separately. The normal steady solver selects this operator for quadratic volumes; nonquadratic default remains the existing SUPG.
* Independently grade the axial outlet region as well as the inlet for the zero-total-traction variant. The matched-traction comparison is the analytical continuum verification; a finite zero-total-traction outlet legitimately has a different local velocity field. Do not calibrate the physical boundary to match the 2D peak.
* Unit tests cover pressure-map constant and affine axial reproduction, positive volume, zero field and actual solved 3D developed momentum plus the public steady temperature path. The offline local tests for these five functions passed; full dependency tests are run by CI.

![Measured mixed pressure and thermal comparison](mixed_qualification.jpg)

### Latest measured results

All new hydraulic rows are solved, not prescribed analytical velocities. The rethermalized row uses the saved converged hydraulic field with the same mesh. Pressure and peak/mean/bulk rises refer to the actual 3D fields. The selected acceptance limits have not been relaxed. No wall-temperature clipping is used.

| Case | θ×r×z | Grad-div | Peak rise K | Δp Pa | Velocity L2 % | Wall gradient % | Heat imbalance % | Undershoot mK | Individual gates |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Matched, conservative Galerkin | 8×8×8 | 0 | 4.384707 | 0.861021 | 0.264 | 4.399 | 0.001 | 5.717 | Fail gradient, minimum |
| Matched, conservative SUPG | 8×12×16 | 0 | 4.380085 | 0.861015 | 0.263 | 0.638 | 0.0195 | 5.106 | Fail minimum |
| Matched, conservative SUPG (CI) | 8×16×16 | 0 | 4.375485 | 0.860992 | 0.262 | 0.581 | 0.0196 | 1.350 | Fail minimum |
| Zero traction, conservative SUPG | 8×8×8 | 0.1 | 5.5794 | 0.871046 | — | 5.405 | 0.180 | 6.0 | Fail gradient, energy, minimum |
| Zero traction, inlet-only grading, conservative SUPG (CI) | 8×12×16 | 0.1 | 5.867969 | 0.869957 | 0.458 | 0.641 | 0.0886 | 5.145 | Fail minimum |
| Zero traction, two-end grading, conservative SUPG | 8×12×16 | 0.1 | 4.500267 | 0.857673 | 0.273 | 0.691 | 0.1051 | 5.191 | Fail energy, minimum |
| Zero traction, two-end grading, conservative Galerkin | 8×12×16 | 0.1 | 4.496807 | 0.857673 | 0.273 | 0.691 | 0.0927 | 9.037 | Fail minimum |

The original traction case now converges on coarse and graded meshes with strict momentum/pressure linear residuals below 1e-9 and mass mismatch below 2e-6. The zero-traction outlet example demonstrates why a single inlet-oriented convergence sweep can give misleading peak wall temperatures. The two-end mesh reduces the peak by 23.3% relative to the same resolution and grad-div with inlet-only grading. The matched-traction 8×16×16 run is within 0.046% peak, 0.077% pressure, and 0.262% velocity L2 of the independently developed reference. The wall-gradient and recovered physical heat gates pass, but minimum temperature misses by 0.350 mK. It is not accepted until the finer tests pass.

Reproduction (new formulation):
```bash
python benchmarks/002_heated_annulus/steady3D/run.py --mixed --mode developed-traction --nt 8 --nr 16 --nz 16 --radial-grade 3.5 --axial-grade 3 --schemes conservative-supg
python benchmarks/002_heated_annulus/steady3D/run.py --mixed --mode coupled --nt 8 --nr 12 --nz 16 --radial-grade 3.5 --axial-grade 3 --outlet-grade 2 --grad-div .1 --schemes conservative-supg,conservative-galerkin
python benchmarks/002_heated_annulus/steady3D/qualification.py
```

For the original equal-order diagnostic use `--no-mixed --consistent` (or omit `--consistent` for the discarded residual). The earlier table used that original operator; the new mixed formulation is the default. [Machine-readable physical gates](qualification_gates.json) and [refinement CI run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49707107770). A completed algebraic solve or a green unit test alone is not a physical qualification.

**Continuation results:** 8×16×24 matched traction (CI) independently refined axial resolution: pressure 0.860992 Pa, peak rise 4.374542 K, wall mean 3.292116 K, bulk rise 0.09343321 K, gradient error 0.466%, energy error 0.0194%, undershoot 1.397 mK. Peak/mean/bulk changes relative to 8×16×16 are all under 0.03%. The 8×16×20 original zero traction with two-end grading gives 0.856819 Pa, 4.440567 K peak, 0.513% gradient, 0.168% physical heat imbalance and 1.390 mK undershoot; still rejected. The tighter physical flux/temperature criteria are not replaced by the algebraic energy residual. Remaining resolution checks are tracked by CI, with the exact original boundary condition retained. Full measured numerical diagnostics are in [mixed_results.json](mixed_results.json).

## 7. Selected matched-traction 3D reference — PASS

The CI job [matched-radial](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49707107770/job/153118316206) completed and passed all individual gates. The actual solved fields and diagnostic CSV are available in [matched-radial artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49707107770/artifacts/16958765255). Select the **8 × 20 × 24** curved quadratic mesh (24,304 velocity/temperature nodes; 3,840 volume cells), radial tanh grading 3.5, axial exponent 3, mixed pressure and conservative SUPG. No temperature clipping, imposed interior velocity or analytic pressure solution is used; the analytical fields are the initial guess and comparator only.

![Selected solved 3D mesh and fields, compared with the independent axisymmetric solution](selected_matched_reference.jpg)

| Metric | Accepted axisymmetric reference | Selected 3D | Requirement / status |
|---|---:|---:|---|
| Pressure drop Pa | 0.860336112 | 0.861014722 | <1% relative difference; PASS (0.0789%) |
| Velocity L2 (%) | analytical | 0.263566 | <1%; PASS |
| Peak wall rise K | 4.37350097 | 4.37819897 | <1% difference; PASS (0.1074%) |
| Mean wall rise K | 3.294054 | 3.29328391 | <1% difference; PASS |
| Bulk rise K | 0.09339656 | 0.09343331 | <1% difference; PASS |
| Recovered wall gradient L2 (%) | 0.304 | 0.40443 | <1%; PASS |
| Recovered physical heat imbalance (%) | 0.01585 | 0.01948 | <0.1%; PASS |
| Minimum rise K | roundoff | -0.000417011 | ≥ -0.001 K; PASS |
| Mass imbalance | — | 7.85e-15 | <2e-6; PASS |
| Strict momentum algebraic residual | — | 2.81e-13 | <1e-9; PASS |
| Scalar algebraic residual | — | 2.95e-13 | <1e-9; PASS |

Independent refinement demonstrates peak/mean/bulk changes below 1%: radial 8×12×16→8×16×16 (0.105%, 0.151%, 0.00028%); axial 8×16×16→8×16×24 (0.0216%, 0.0097%, 0.00040%); radial 8×16×24→8×20×24 (0.0835%, 0.0355%, 0.00011%). Coarse grids are intentionally not accepted because of the undershoot gates. The selected 3D run took 197.43 s total (182.62 s hydraulic) on the GitHub runner using cached LU/GMRES. This is not a timing comparison against 2D or linear-prism meshes.

**Qualification scope:** numerical verification of the steady laminar 3D momentum and scalar energy solver for the analytical developed annulus with matched outlet traction. The zero-total-traction variant remains a separate boundary-value problem and has not met the original heat-balance/undershoot gates; the next two-ended outlet tests are running. The wrapped-pin benchmark, SST/turbulence, transient solution, and general high-Reynolds-number stability are not qualified by this result.

A separate local **8×20×16** matched-traction solve (16,368 nodes / 2,560 cells) also passed every individual gate with the optimized direct mixed-block assembly: pressure 0.860992417 Pa, peak rise 4.37866895 K, mean 3.29358427 K, bulk 0.09343303 K, gradient 0.5622%, heat imbalance 0.01969%, minimum rise −0.000503 K. Independent axial refinement at the selected radial resolution (8×20×16→8×20×24) changes peak/mean/bulk by **0.01073%, 0.00912%, 0.00030%**, respectively. Thus both radial and axial checks directly connect to the selected fine mesh. Local Schur-GMRES/ILU on 8×20×16 did not meet the 1e−9 momentum residual criterion (480 iterations, true residual 1.58e−6); LU is the qualified linear solution path. The optimized mixed block assembly was cross-checked against the original pressure-condensation assembly on the 8×8×8 grid to roundoff.
