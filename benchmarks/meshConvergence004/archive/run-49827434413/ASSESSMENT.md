# Verification status

Only independently mesh-converged solutions are compared. A converged algebraic or hydraulic solve is not a mesh-converged thermo-hydraulic solution.

| Family | Transverse level | Axial nodal spacing | Nodes | Hydro steady | SUPG thermal | AFC thermal | Candidate conservative SUPG | Metric SUPG | Limited SUPG | Projected SUPG | Strong SUPG | Extremum SUPG |
|---|---:|---:|---:|---|---|---|---|---|---|---|---|---|
| legacy | 0 | 2.50° | 55204 | True | False | False | False | False | False | False | False | True |
| legacy | 0 | 20.00° | 8206 | True | False | False | False | False | False | False | False | True |
| legacy | 0 | 10.00° | 14920 | True | False | False | False | False | False | False | False | True |
| legacy | 0 | 5.00° | 28348 | True | False | False | False | False | False | False | False | True |
| legacy | 1 | 20.00° | 16676 | True | False | False | False | False | False | False | False | True |
| legacy | 1 | 10.00° | 30320 | True | False | False | False | False | False | False | False | True |
| legacy | 1 | 5.00° | 57608 | True | False | False | False | False | False | False | False | False |
| legacy | 2 | 20.00° | 31416 | False | False | False | False | False | False | False | False | False |
| legacy | 2 | 10.00° | 57120 | False | False | False | False | False | False | False | False | False |
| quadratic | 0 | 20.00° | 29050 | False | False | False | False | False | False | False | False | False |
| quadratic | 0 | 10.00° | 49966 | False | False | False | False | False | False | False | False | False |
| quadratic | 1 | 20.00° | 59900 | False | False | False | False | False | False | False | False | False |

Common assessed scheme: extremum_supg; mesh policy: wall_inlet_graded. Quadratic pressure: mixed. Strict relative momentum residual <= 1e-9.

**legacy: NOT mesh converged**

**quadratic: NOT mesh converged**

**Cross-family result and solve-time comparison withheld.**
