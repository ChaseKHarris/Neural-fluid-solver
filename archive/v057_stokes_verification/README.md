# V0.57 — Independent 3-D incompressible Stokes verification

A manufactured, steady Stokes solution in a unit cube with impermeable free-slip walls. This is an independent numerical verification case, not a turbulent CFD model. The known continuum velocity is divergence-free, all three components are nonzero, and an independent pressure field defines the manufactured forcing. A staggered Cartesian discretization uses compatible discrete gradient and divergence. The two pressure methods (unpreconditioned CG and a cosine-transform direct solve) solve the same discrete equations. Both use the same sine/cosine-transform velocity diffusion inverse. Pressure gauge is zero mean.

## Run

Python with numpy, scipy and threadpoolctl installed:

```
python verify.py
```

Outputs results.csv. Assertions check pressure residual, divergence, agreement between solvers and observed spatial convergence. Timings are medians of three warmed-up runs on one CPU thread; include pressure and velocity solve, exclude matrix assembly and manufactured forcing generation. DCT iteration count zero denotes direct diagonalization, not zero computational work. The DCT is specific to the separable cube test and is not a substitute for Fluent AMG on a general mesh.

## Published verification references (not executed)

- Ansys Fluent Theory Guide, pressure-velocity coupling: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_th/flu_th_sec_uns_solve_pv.html
- Ansys Fluent VMFL078: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/fbu_vm/Hlp_VMFL078.html — separate steady laminar cubic lid-driven cavity, Re=1000; vendor reports comparison of centerline velocity with published results. The manufactured test here is not that case.
- NASA Turbulence Modeling Resource: https://www.nasa.gov/nasa-turbulence-modeling-resource/ — separate public validation resources.

## Limitations

No nonlinear advection, turbulence closure, time evolution, heat transfer, complex geometry, machine learning, or Fluent execution. No Fluent or PyFluent installation was found. No AMG library was found; CG is a basic comparator only, not a commercial baseline. The result establishes spatial convergence and continuity in the independent Stokes test, not physical accuracy in turbulent flow.
