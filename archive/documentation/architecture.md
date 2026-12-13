# Architecture and conventions

Maintain geometry, equation operators, solvers, structural response and model reduction as separate modules. Keep plotting and performance measurement in notebooks. Use consistent SI units for physical inputs; nondimensional quantities and scalar unit U are labeled separately. Shape conventions: scalar field arrays (y, x); beam histories (time, node); POD (sample, feature). The structural API is a camelCase migration of the independent V0.25 dry beam module; no contact, shear deformation, thermal or fluid loads. Legacy source files retain their original names and should not be imported into the maintained package. Archive results are not evidence of validation of any new model. Independent scalar and Stokes verification cannot establish turbulent physical fidelity.

## v0.2.0 maintained algebraic tools

The generic linear API accepts explicit matrices or matrix-free LinearOperator objects. Optional AMG wraps PyAMG; historical geometric multigrid remains in the archive. SnapshotBasis separates fit, encode and decode. Diagnostics handles array-level error, timing, storage and independent process jobs. Existing scalar and structural APIs remain compatible. See [numerical operator guide](numericalOperators.md) for selection and readiness limitations.
