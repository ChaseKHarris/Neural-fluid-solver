# Verification status

Only independently mesh-converged solutions are compared. A converged algebraic or hydraulic solve is not a mesh-converged thermo-hydraulic solution.

| Family | Transverse level | Axial nodal spacing | Nodes | Hydro steady | SUPG thermal | AFC thermal | Candidate conservative SUPG | Metric SUPG | Limited SUPG |
|---|---:|---:|---:|---|---|---|---|---|---|
| legacy | 0 | 20.00° | 3021 | True | False | False | False | False | False |
| legacy | 0 | 10.00° | 5883 | True | False | False | False | False | False |
| legacy | 0 | 5.00° | 11607 | True | False | False | False | False | False |
| legacy | 1 | 20.00° | 10526 | True | False | False | False | False | False |
| legacy | 1 | 10.00° | 20498 | True | False | False | False | False | False |
| legacy | 1 | 5.00° | 40442 | True | False | False | False | False | False |
| legacy | 2 | 20.00° | 38988 | False | False | False | False | False | False |
| quadratic | 0 | 20.00° | 11552 | True | False | False | False | False | False |
| quadratic | 0 | 10.00° | 22496 | True | False | False | False | False | False |
| quadratic | 0 | 5.00° | 44384 | False | False | False | False | False | False |
| quadratic | 1 | 20.00° | 31616 | False | False | False | False | False | False |

Common assessed scheme: limited_supg. Strict relative momentum residual <= 1e-9.

**legacy: NOT mesh converged**

**quadratic: NOT mesh converged**

**Cross-family result and solve-time comparison withheld.**
