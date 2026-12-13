# Physical reference benchmarks

Use reusable geometry, equation assembly, linear solvers, and diagnostics from `src/numericalResearch/`. Case folders contain only problem definitions, diagrams, inputs and accepted reference evidence when available. Existing notebooks are retained. No external CFD software or case-local solver implementations.

| Case | Physics | Status |
|---|---|---|
| [000 — Single cylindrical channel](000_single_cylindrical_channel/README.md) | Fully developed laminar flow and heat transfer | Reference accepted (fully developed radial) |
| [001 — Heated coupled channels](001_heated_coupled_channels/README.md) | Laminar crossflow and thermal transport | Specified / blocked |
| [002 — Multiple coupled channels](002_multiple_coupled_channels/README.md) | Multichannel redistribution | Proposed |
| [003 — Nonuniform wall heating](003_nonuniform_wall_heating/README.md) | Local temperature prediction | Proposed |
| [004 — Varying channel geometry](004_varying_channel_geometry/README.md) | Geometric sensitivity | Proposed |
| [005 — Turbulent cylindrical flow](005_turbulent_cylindrical_flow/README.md) | Turbulence and heat transfer | Proposed |
| [006 — Turbulent coupled channels](006_turbulent_coupled_channels/README.md) | Turbulent crossflow and mixing | Proposed |
| [007 — Transient inlet conditions](007_transient_inlet_conditions/README.md) | Temporal response | Proposed |
| [008 — Conjugate heat transfer](008_conjugate_heat_transfer/README.md) | Solid-fluid thermal coupling | Proposed |
| [009 — Transient turbulent interstitial channels](009_transient_turbulent_interstitial_channels/README.md) | Complex meshing, transient turbulent crossflow and heat transfer | Geometry verified; CFD pending |

| [010 — Helical interstitial channels](010_helical_interstitial_channels/README.md) | Section-varying geometry and meshing; transient turbulent thermal transport | Revised common 011 geometry; short prism sweep tested; full mesh pending |

| [011 — Helical mesh quality](011_helical_mesh_quality/README.md) | Cut-cell quality, wall inflation, physical seeds and planar sweep | Parameter graphs, capped refinement and six-node prism sweep verified; full-turn mesh pending |

## Reference policy

Freeze physical inputs, discretization, code commit and solver settings. Use at least three systematic mesh levels and quantify discretization uncertainty; evaluate conservation, field and scalar convergence. For transient cases also refine timestep independently; for turbulent cases quantify sampling error and closure limitations. Do not treat linear residual as physical convergence. Compare experimental solver variants with immutable accepted references, reporting error, wall time and memory. A same-code high-resolution solution provides numerical comparison, not independent physical validation. No pending case is labeled a converged reference.
