# Solvers

**Status:** initial research implementation of steady/transient incompressible laminar flow and SST-2003m RANS/URANS, with passive temperature transport. Focused tests passed; not a qualified CFD solver. The fully developed pipe reference remains separate and unchanged.

## Scope and architecture

| Object | Responsibility |
|---|---|
| Liquid | Constant density, dynamic viscosity, conductivity, specific heat (SI) |
| Boundary | Named velocity or traction condition; temperature or inward heat flux; wall flag; inlet turbulence |
| Laminar | No turbulent viscosity |
| SST | Two-equation SST-2003m coefficients, production limit, inlet scales |
| FlowSettings | Nonlinear iteration, relaxation, stabilization and sparse linear tolerance |
| IncompressibleSolver | Shared weak-form momentum/pressure, temperature, and closure transport; steady or backward Euler |
| FlowState / FlowResult | Mesh-associated nodal values, time and diagnostics |

The input is an existing connected SectionMesh, TetMesh or planar PrismMesh with every active node referenced and every exposed face assigned exactly once. Coordinates and physical data use SI; in 2D the velocity components follow local plane axes and fluxes are per unit depth. The solver does not create or modify mesh geometry.

| Mode | Model | Operation |
|---|---|---|
| Steady laminar | Laminar() | steady() |
| Transient laminar | Laminar() | step() / transient() |
| RANS | SST() | steady() |
| URANS | SST() | step() / transient() |

## Equations and discretization

Momentum uses the symmetric effective-viscosity stress, incompressible continuity and kinematic modified pressure in assembly. Returned pressure is in Pa; for SST it includes the isotropic Reynolds stress (p_modified = p_static + 2ρk/3). Temperature is passive, with alpha_eff = conductivity/(ρcp) + nu_t/Pr_t. No buoyancy, variable properties, compressibility or viscous heating.

SST uses the [NASA Turbulence Modeling Resource SST-2003m formulation](https://tmbwg.github.io/turbmodels/sst.html): F1/F2 blending, strain-based eddy viscosity limiter, production limited to 10 betaStar k omega in both equations, cross diffusion, and blended destruction/diffusion coefficients. Defaults: betaStar=.09, a1=.31, Pr_t=.9. Turbulence equations use positive lumped mass/reaction and a low-order symmetric graph diffusion to suppress negative off-diagonal violations; this introduces artificial diffusion. Floor activation is reported. No wall functions or transition model. Wall distance is to linear facets (quads triangulated); nodal distances are interpolated at quadrature. Wall k=0 and omega=60 nu/(.075 spacing²), with spacing estimated using nearest off-wall node. This estimate and wall resolution require independent validation.

| Numerical component | Method |
|---|---|
| Spatial | Continuous equal-order linear finite elements, SUPG/PSPG-like stabilization |
| Momentum stabilization | Retains transient, advection, pressure and forcing residual; strong viscous residual omitted (exact only for constant-viscosity affine simplex shape fields) |
| Time | First-order implicit backward Euler |
| Nonlinear coupling | Relaxed Picard; closure variables lagged, energy solved after flow (constant properties) |
| Linear systems | Existing sparse LU with independently checked algebraic residual |
| Pressure reference | Single nodal gauge for closed velocity boundaries; prescribed normal traction for outlets |
| Continuity diagnostics | Integrated outward volume flux and quadrature RMS divergence; not exactly locally conservative |

Pressure traction is on the modified pressure in SST mode; it is not a pointwise static pressure Dirichlet condition. No dedicated backflow stabilization. Provide physically consistent inlet temperature, k and omega when using SST. At shared nodes wall values override inlet values; conflicting equal-priority BCs are rejected. Omitted thermal and closure conditions are natural zero diffusive flux. A steady thermal calculation requires a prescribed temperature datum.

The nonlinear stopping criterion is a maximum normalized nodal update, not an independent nonlinear governing-equation residual. Normalization has absolute reference scales (velocity 1e-3 m/s, pressure 1 Pa, k 1e-8 m²/s², omega 1/s). Failure raises by default; do not accept a solution solely because the update converged.

## Example

~~~python
from numericalResearch.solvers import (
    Boundary, Laminar, SST, FlowSettings, IncompressibleSolver
)

# mesh is an existing 3D mesh with the named patches below.
model = SST()
k, omega = model.inlet(speed=.6, intensity=.05, lengthScale=.0005)
bc = {
    "inlet": Boundary.inlet((0., 0., .6), temperature=293.15,
                           k=k, omega=omega),
    "outlet": Boundary.outlet(0.),
    "pin-000": Boundary.noSlip(heatFlux=500.),
    "pin-000/wire": Boundary.noSlip(),
    "duct": Boundary.noSlip(),
}
# Adapt the names to mesh.surfaceNames, and prescribe a wall-compatible
# inlet profile when appropriate. All exposed faces must be assigned.
from numericalResearch.materials import Water
solver = IncompressibleSolver(mesh, bc, Water(), model,
                              FlowSettings(relaxation=.35))
rans = solver.steady()
for result in solver.transient(rans.state, dt=.001, steps=20):
    T_wall = result.field(mesh, "temperature").onSurface(mesh, "pin-000")
# To run laminar equations, replace SST() with Laminar().
~~~

The example is an interface illustration, not an executed wrapped-pin case. Do not assume the coarse research mesh is qualified for SST. For independent 2D cavity meshes use two-component velocity and Boundary.noSlip(2). Boundary values may be functions f(xyz,time) returning scalar or vector arrays.

## Source map

| File | Responsibility |
|---|---|
| incompressible.py | Solver, properties, settings, states, results |
| flowElements.py | Element and face quadrature, sparse assembly, constrained solves |
| flowBoundary.py | Named patch validation, Dirichlet/traction/heat loads, wall distances |
| turbulence.py | Laminar and SST closure coefficients |
| fullyDevelopedPipe.py | Existing reduced analytical/radial verification |
| linear.py | Sparse LU/CG/GMRES infrastructure |
| multigrid.py | Existing algebraic multigrid utilities |
| poisson.py | Existing scalar rectangular verification operator |
| __init__.py | Public imports |

## Verification

~~~bash
python -m pytest -q tests/testIncompressible.py
~~~

Ten tests passed on the isolated local source workspace (2.99 s). These are implementation checks, not a validated SST channel-flow reference.

| Test | Result / check |
|---|---|
| Couette and linear temperature | Velocity and temperature errors < 1e-6; RMS divergence 2.51e-8 s^-1 |
| Hydrostatic body-force balance | Pressure range 0–1.99999997 Pa versus 0–2 Pa; zero-velocity error < 1e-7 m/s |
| Transient conduction eigenmode | Max difference 4.76e-4 K against backward-Euler continuous-space mode |
| SST coefficients + homogeneous decay | Analytical strain limiter and backward-Euler decay; relative agreement within 1e-6 |
| Tetrahedron/prism quadrature | Exact unit-element measures, affine gradients and zero-flow constant-temperature state |
| Heated SST channel (72 triangles) | RANS converged in 34 iterations; URANS step in 27; outward net flux -2.82e-7 / -2.51e-12 m²/s; no clipping; wall extraction works |
| Prescribed heat flux | Exact linear conduction within 1e-8 K |
| Boundary validation | Incomplete assignment and incompatible closed velocity flux rejected |
| Manufactured parabolic flow | Max nodal velocity error: 0.039786, 0.010292, 0.002678 m/s on 4², 8², 16² subdivisions (two triangles each); pressure error decreases 0.27116 → 0.14019 → 0.07112 Pa |
| Nonzero 3D prism shear | 36 prisms, 48 nodes; velocity error 2.39e-8 m/s, temperature error 2.27e-13 K, RMS divergence 2.76e-8 s^-1 |

The SST channel is a smoke test, not a comparison to measured/DNS turbulent flow; RMS divergence in that steady test was 0.05865 s^-1. The manufactured parabolic-flow test confirms a decreasing discretization error, not general grid convergence. No full repository regression, no periodic flow constraints, no energy-balance certification, no time-convergence study or validation on a complex 3D geometry. Sparse direct solution and quadrature storage are not suited to the million-prism meshes without further work. Next steps: analytical laminar spatial/time convergence, heated cavity, wall-resolved SST comparison against canonical data, scalable linear solvers, then the wrapped-pin study. LES is not implemented.

## Axisymmetric finite-volume backend

`meshing/axisymmetricGrid.py` provides `AxisymmetricGrid`; `axisymmetric.py` provides `AxisymmetricSolver` for sharp concentric annular steps with exact ring volumes and no swirl. The solver reuses SST coefficients and uses conservative face-flux pressure projection with implicit first-order upwind transport. See [Benchmark 003](../../../benchmarks/003_stepped_annulus/README.md) for executed results and limitations; it is not a general 3D or validated turbulence solver. Three focused tests passed locally.

## Experimental 2D/3D projection backend

`projectedFlow.py`: `ProjectedFlow` on graded meridional triangles (cylindrical weights) or full 3D Cartesian prisms. Shared SST coefficients and shape rules, lumped stabilized pressure projection and graph transport. Componentwise effective-viscosity diffusion is preliminary; local conservation and nonlinear residual qualification remain open. See [graded stepped benchmark](../../../benchmarks/003_stepped_annulus/graded/README.md).

`periodicPrismFlow.py`: `PeriodicPrismFlow` restricts the 3D projected solver to a two-angular-cell rotationally periodic subspace for symmetric concentric geometries. It retains 3D FE operators and rotated vector components; not a general periodic or unrestricted full-circle solver. See [refined Benchmark 003](../../../benchmarks/003_stepped_annulus/graded/refined/README.md).

`compactPeriodicPrismFlow.py`: `CompactPeriodicPrismFlow` assembles only the repeating prism stencil and uses checked ILU-preconditioned BiCGSTAB/direct fallback. Same periodic physical equations and all three velocity components. See [the latest refinement study](../../../benchmarks/003_stepped_annulus/graded/refined/next/README.md).

The projected and periodic annular solvers now accept `Liquid`, turbulence intensity, turbulence length-scale fraction, turbulent Prandtl number and pressure stabilization. Compact periodic flow also accepts linear residual and ILU controls. Their default boundary convention remains the annular developed inlet, no-slip walls, heated inner wall/shoulders, adiabatic duct and zero modified outlet pressure. Temperature is represented as rise; the benchmark specifies the absolute reference. No numerical method changes intended.

## Progress reporting

`diagnostics/progress.py` provides `SolverProgress(console=True, livePlot=False, every=1, plotInterval=.5)`. The model passes it to the configured solver. Events record physical step, target physical time, dt, stage, method, iteration (null for LU), measured metric, value and wall-clock elapsed time. Picard relative field updates, algebraic residuals, GMRES preconditioned residuals, and divergence/flux metrics have distinct labels. A projection method has no nonlinear convergence loop; the monitor does not invent iteration counts. Live plotting needs a Matplotlib GUI backend; headless runs retain CSV and static SVG evidence. Use `model.results.saveProgress(output)`.


## Optional robust steady iteration and thermal transport

`FlowSettings` exposes experimental controls for strongly advective cases:
`skewConvection` replaces the Galerkin convection term by its skew-symmetric
form plus open-boundary energy flux (including backflow stabilization).
`gradDiv` penalizes discrete velocity divergence with a local
kinematic-viscosity scale; it is not additional physical viscosity.
`pseudoIterations`, `pseudoTimeStep`, and `pseudoGrowth` perform startup
numerical continuation before the actual steady residual/update criterion.
`adaptiveRelaxation` reduces relaxation following growth in the unrelaxed
field update. Defaults retain the earlier discretization.

`thermalScheme='conservativeGraph'` projects the nodal advective edge flux
onto discrete mass balance and uses a conservative first-order upwind graph
plus monotone diffusion. It reports the flux correction, discrete mass and
energy balance, and diffusion correction in `solver.thermalDiagnostics`.
For unfixed inflow/backflow it uses the mean prescribed temperature as
the inflow reference (not a separate validated backflow model). Graph
diffusion introduces numerical smearing; mesh convergence and comparison
against physical thermal reference data remain necessary.

`PrescribedSST` is a nonstandard comparison closure which evaluates the
SST viscosity limiter using initialized, prescribed k/omega fields without
transporting either variable. `SST` remains the transported SST-2003m
implementation.

## Full-order block-Schur backend

The flow solver assembles the same stabilized velocity-pressure equations.
ReusedLinearSystems (sparseSystems.py) performs boundary lifting, row
equilibration, GMRES, factor reuse, warm starts and original-system residual
checks. BlockSchurPreconditioner (blockSchur.py) owns the split and approximate
block LDU solve. It approximates S = C - D diag(A)^(-1) G; velocity uses ILU
and pressure uses ILU or an optional nonsymmetric AMG V-cycle. Scalar transport
uses ILU-GMRES. No automatic direct fallback unless explicitly enabled.

```python
from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings, SchurSettings

backend = ReusedLinearSystems(
    ReuseSettings(method="schur-gmres", restart=50, maxCycles=12,
                  schur=SchurSettings(pressureMethod="ilu")),
    velocityUnknowns=solver.fe.dim * solver.fe.n,
)
solver.linearReducer = backend
result = solver.step(solver.initial(), .001)
print(backend.diagnostics())
```

velocityUnknowns counts all velocity DOFs before boundary elimination.
The backend reports setup, preparation, Krylov time, iterations, reuse,
warm starts and maximum accepted residual by field. A failed reused
preconditioner triggers a fresh setup, then explicit failure.

The Schur setup timing is further split into approximate Schur assembly, velocity ILU setup and pressure preconditioner setup. A restarted physical trajectory seeds the momentum initial guess from its saved state; all guesses are checked by the ordinary linear solve.

## Nonlinear convergence controls

The implementation script selects the policies, rather than hard-coding
them in element assembly:

```python
from dataclasses import replace
from numericalResearch.solvers import (
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings
)

flow = replace(flow,
    anderson=AndersonSettings(enabled=True, depth=4, startIteration=3),
    inexactLinear=InexactLinearSettings(enabled=True, maximumTolerance=1e-4),
    temporalPredictor=TemporalPredictorSettings(enabled=True))
result = solver.step(state, .001, previousState=previousAcceptedState)
```

All three are disabled in the general FlowSettings defaults. The local
accelerated benchmark enables them explicitly. nonlinear.py contains
independent field layout, type-II Anderson and forcing/predictor policies;
flowIteration.py owns the flow-specific fixed-point map and safeguards;
incompressible.py retains FE assembly and the strict thermal solve.
The temporal predictor affects only the initial iterate, not the backward
Euler old-time RHS. Nonphysical predictions are rejected field by field.
Anderson uses weighted field updates, regularized least squares and
coefficient/step bounds. The next strict map evaluates a trial; growth
beyond safeguardGrowth rolls back to the ordinary relaxed update. Rejected
map evaluations count against maxIterations. The history is reset each
physical step and across pseudo-time changes. Inexact linear tolerances
are applied only by an explicitly supporting full-order backend, with
checked true residuals at the requested tolerance. With Anderson enabled,
only the startup iterations are inexact, to avoid mixing different maps
in the Anderson history. Without Anderson the forcing schedule continues
until near convergence. Final acceptance requires a strict map satisfying
the existing nonlinear tolerance; the thermal solution is always strict.
Anderson is disabled for POD until separately qualified. Per-field
updates, trial counts and strict/inexact evaluations are saved. These
controls accelerate a fixed point, not the spatial or temporal scheme.


## CPU execution and reusable assembly

```python
# Before importing numerical modules:
from numericalResearch.execution import ExecutionSettings
execution = ExecutionSettings.macOS(assemblyThreads=4, blasThreads=4)
execution.configureEnvironment()

# Then import solver/mesh/physics modules and activate for the run:
with execution.activate():
    solver = model.configureFlow(closure, flowSettings, execution=execution)
    result = solver.step(state, dt)
    print(solver.fe.assembly.diagnostics())
```

Use `ExecutionSettings.sharedMemory(assemblyThreads=16, blasThreads=1)`
on a single allocated CPU node. General default is the reference numpy
assembly. "csr" caches connectivity and uses NumPy integration, "numba"
adds race-free parallel FP64 quadrature and gathering. A fixed contribution
plan sorts local entries once, then each CSR entry sums its contributions
independently. No atomics, fast-math, dense global arrays or modification of
equations. The plan is owned by the element object, not the sparse solver.
Thread counts are limits, not CPU affinity; macOS Accelerate may not be
reported by threadpoolctl and its startup limit must precede imports.
Do not launch multiple MPI ranks: distributed assembly and GPU are not
implemented. Resource allocation validation rejects multi-rank jobs.


## Nested transported SST convergence

```python
flow = replace(flow,
    turbulenceIteration=TurbulenceIterationSettings(
        enabled=True,maxInnerIterations=10,tolerance=5e-4,relaxation=.85,
        anderson=AndersonSettings(enabled=True,depth=4)),
    temporalPredictor=TemporalPredictorSettings(enabled=True,positivityPreserving=True))
```

FlowIteration owns the outer momentum and original coupled fixed-point
verification. TurbulenceIteration owns a bounded inner iteration using the
unchanged SST transport map at frozen newly solved velocity. Its history is
reset whenever velocity changes. The original first k/omega evaluation is
retained for the outer convergence gate. Strict convergence is checked on
the input iterate using the original one-pass coupled map, not the nested
update. The returned nested state is exactly that verified input iterate;
temperature is solved subsequently at strict tolerance. Inner iteration
exhaustion does not imply outer convergence. The old-time RHS stays fixed.
Nested mode uses inner Anderson rather than outer Anderson (the truncated
inner map changes with its starting point); it is disabled during
pseudo-continuation and for POD. Inexact momentum forcing uses preceding
velocity/pressure updates while SST solves stay strict; a strict coupled
evaluation is mandatory before acceptance. Temporal and inner Anderson
positivity safeguards replace only inadmissible trial nodes with their
ordinary admissible values, restore boundary conditions, and never change
the physical transport equations. Inner iteration diagnostics report
actual evaluation counts, time, trial acceptance and limited nodes.

### Conservation-aware finalization

Set `FlowSettings(conservation=ConservationSettings(massImbalanceTolerance=1e-6))` to require global boundary flux conservation as part of nonlinear convergence. The default is opt-in for general models; benchmark 007 enables it. A precomputed patch flux functional uses the same face quadrature as the benchmark. Near convergence both the evaluated input and its strict original coupled map must pass the mass gate. A failed candidate advances to the strict map, then is independently reevaluated at strict tolerance, without advancing time. No outlet correction or tolerance relaxation is used. A nonconverged result skips the thermal solve when this policy is active. Diagnostics distinguish candidate, strict map and returned mass. Zero-flow problems use a separate absolute flux tolerance.

### Short-recurrence sparse solver

`ReuseSettings(method="schur-bicgstab")` or `"ilu-bicgstab"` selects BiCGSTAB with the same cached preconditioners, row equilibration, warm starts, and true unscaled residual acceptance as GMRES. The iteration budget is restart × maxCycles (no actual restart for BiCGSTAB). Callback counts are not comparable work units to GMRES; compare wall time and residual. No changes to the discretization. Breakdown or failure triggers a fresh preconditioner retry under the existing policy. BiCGSTAB is not a PISO or SIMPLE pressure correction method.
