# 004 steady developing solver timing addendum
Measured after initial mesh/thermal regression commit f898e47288ef3ce566e764afa86e537023302061. Same 5,000 W/m² developing geometry, inlet, outlet, warm start, 16 pseudo iterations, 0.002 nonlinear tolerance, 1e-8 momentum linear tolerance, original 10,335-node/15,104-cell linear prism mesh. See benchmark README for geometry, boundary conditions and independent thermal convergence.

| Solver | Environment | Hydraulic s | Thermal s | Total s | Momentum Krylov iterations | Pressure drop Pa | Peak pin K |
|---|---|---:|---:|---:|---:|---:|---:|
| LU + cached-factor GMRES | local, NumPy assembly |79.537|1.041|80.610|2098|1375.697976|293.791933|
| Schur–BiCGSTAB / ILU | local, NumPy assembly |36.913|1.163|38.110|568|1375.697977|293.791933|
| Schur–BiCGSTAB / AMG | GitHub runner, CSR assembly |28.828|1.314|30.174|495|1375.697976|293.791933|

All 17 Picard iterations; all accepted. No direct fallbacks. Local elapsed ratio LU/Schur–BiCGSTAB/ILU is 2.12; execution overlap and workload variations limit a formal speedup claim. GitHub runner differs in hardware and assembly, so its time cannot be directly compared to local. The AMG result confirms the optimized real preconditioner reproduces the original-method steady anchor, not that quadratic mesh is faster.

![Full solver timing](steady-quadratic-solver-timing.png)

Actual workflow run: https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49670462401
Legacy AMG artifact: https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49670462401/artifacts/16941920142

The new quadratic 4- and 8-slab jobs are still in progress at this measurement checkpoint. A green GitHub workflow step indicates benchmark execution, not necessarily nonlinear or thermal acceptance; inspect result JSON. Quadratic local two- and four-slab runs were rejected. No transient solves.
