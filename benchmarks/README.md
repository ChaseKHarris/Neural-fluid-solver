# Fluid and thermal verification benchmarks

All cases use single-phase, constant-property incompressible liquid. No external CFD dependency is required by the intended implementation. Existing numerical operators and mesh objects are reusable; the [initial laminar/RANS/URANS solver](../src/numericalResearch/solvers/README.md) has passed small implementation tests but must be verified separately for these benchmarks.

| ID | Problem | Physics / approach | Reference status |
|---|---|---|---|
| [000](000_single_cylindrical_channel/README.md) | Heated cylindrical pipe | Steady laminar, fully developed | Existing radial solution vs exact |
| [001](001_heated_lid_cavity/README.md) | Heated lid-driven cavity | Transient laminar and SST URANS, 2D | Executed 13 runs; defined late-transient convergence screen passed |
| [002](002_heated_annulus/README.md) | Heated pin in circular duct | Transient laminar and SST URANS | Seven preliminary runs; mesh/time convergence and thermal boundedness pending |
| [003](003_stepped_annulus/README.md) | Stepped heated annulus | Orthogonal FV, graded 2D and 3D, rotationally periodic refinement | 2,027,520-prism equivalent; thermal spatial convergence pending |
| [004](004_heated_wrapped_pin/README.md) | Heated wrapped pin | Steady laminar equations, 3D | Planned mesh-converged baseline and approximate bare-annulus comparison |
| [005](005_transient_turbulent_wrapped_pin/README.md) | Same wrapped pin | Transient turbulent, 3D | Planned reference for 006 |
| [006](006_coupled_plane_wrapped_pin/README.md) | Same wrapped pin | Transient turbulent, coupled 2D–3C planes | Planned comparison with frozen 005 |

[Mesh-only research and previous benchmark evidence](../research/README.md) is intentionally not numbered in this physical sequence.

## Reference acceptance

| Check | Required evidence |
|---|---|
| Physical inputs | Case JSON, units, wall IDs, BCs, initial conditions, solver options and code revision |
| Mesh quality | Valid cell orientation/Jacobians, connected fluid domain, wall/gap fidelity, quality minimum and q01, poor-cell maps |
| Spatial convergence | At least three systematically related meshes; pressure, velocity, temperature, wall quantities and conservation; GCI when applicable |
| Temporal convergence | At least three timesteps for transient cases; compare at common times |
| Turbulent statistics | Closure/wall treatment, resolution, averaging window, sampling uncertainty; no claim of DNS from URANS |
| Reference comparison | Exact solutions where available; approximate hand checks explicitly labeled; freeze accepted numerical reference before alternative solvers |
| Computational cost | Wall time, memory, degrees of freedom, tolerances; distinguish physical error from linear residual |

A case README includes problem diagram, parameters, analytical checks, mesh and convergence evidence, actual results and reproduction instructions as they become available. Pending cases must not contain fabricated plots or results. Reusable geometry, mesh, solver and diagnostic algorithms belong in `src`. Each active `run.py` directly constructs its geometry and mesh, sets the material and boundary conditions, invokes the solver, and chooses the postprocessing and output. Case-specific orchestration does not belong in `src`. Historical study scripts and JSON retain their original settings. Benchmark 003's primary runner is the compact periodic prism study; the original orthogonal-grid study is under `orthogonal/`.

All active benchmark execution scripts construct a `Model`, generate its mesh, assign physical conditions, configure a solver and execute the solution. The common lifecycle is documented in [MODEL.md](../src/numericalResearch/MODEL.md). Transient runners expose `LIVE_PLOT` and `CONSOLE` as editable Python settings; the saved progress records identify nonlinear update and algebraic residual metrics separately.

The executed benchmark scripts now use named physical domains. 000: fluid cylinder; 001: planar fluid rectangle; 002: fluid cylinder minus structural cylinder; 003: fluid cylinder minus union of structural pin and collar. Both orthogonal and graded/periodic implementations use this composition. Geometry and mesh regression checks are separate from CFD convergence evidence.
