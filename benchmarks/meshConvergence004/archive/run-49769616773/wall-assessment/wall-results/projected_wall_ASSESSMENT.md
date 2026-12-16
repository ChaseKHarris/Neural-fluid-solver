# Verification status

Only independently mesh-converged solutions are compared. A converged algebraic or hydraulic solve is not a mesh-converged thermo-hydraulic solution.

| Family | Transverse level | Axial nodal spacing | Nodes | Hydro steady | SUPG thermal | AFC thermal | Candidate conservative SUPG | Metric SUPG | Limited SUPG | Projected SUPG |
|---|---:|---:|---:|---|---|---|---|---|---|---|
| legacy | 0 | 20.00° | 7087 | True | False | False | False | False | False | False |
| legacy | 0 | 10.00° | 13801 | True | False | False | False | False | False | False |
| legacy | 1 | 20.00° | 14402 | True | False | False | False | False | False | False |
| quadratic | 0 | 10.00° | 42994 | False | False | False | False | False | False | False |

Common assessed scheme: projected_supg; mesh policy: wall_graded. Strict relative momentum residual <= 1e-9.

**legacy: NOT mesh converged**

**quadratic: NOT mesh converged**

**Cross-family result and solve-time comparison withheld.**
