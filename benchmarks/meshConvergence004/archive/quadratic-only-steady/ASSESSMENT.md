# Verification status

Only independently mesh-converged solutions are compared. A converged algebraic or hydraulic solve is not a mesh-converged thermo-hydraulic solution.

| Family | Transverse level | Axial nodal spacing | Nodes | Hydro steady | SUPG thermal | AFC thermal | Candidate conservative SUPG | Metric SUPG | Limited SUPG | Projected SUPG | Strong SUPG | Extremum SUPG |
|---|---:|---:|---:|---|---|---|---|---|---|---|---|---|
| quadratic | 0 | 20.00° | 29050 | False | False | False | False | False | False | False | False | False |
| quadratic | 0 | 20.00° | 29050 | True | False | False | False | False | False | False | False | False |
| quadratic | 0 | 20.00° | 29050 | True | False | False | False | False | False | False | False | False |
| quadratic | 0 | 20.00° | 29050 | True | False | False | False | False | False | False | False | False |
| quadratic | 0 | 10.00° | 49966 | False | False | False | False | False | False | False | False | False |
| quadratic | 0 | 10.00° | 49966 | False | False | False | False | False | False | False | False | False |
| quadratic | 0 | 5.00° | 91798 | False | False | False | False | False | False | False | False | False |
| quadratic | 1 | 10.00° | 103028 | False | False | False | False | False | False | False | False | False |
| quadratic | 1 | 5.00° | 189284 | False | False | False | False | False | False | False | False | False |
| quadratic | 2 | 20.00° | 113650 | False | False | False | False | False | False | False | False | False |
| quadratic | 2 | 10.00° | 195478 | False | False | False | False | False | False | False | False | False |
| quadratic | 2 | 5.00° | 359134 | False | False | False | False | False | False | False | False | False |

Common assessed scheme: extremum_supg; mesh policy: wall_inlet_graded. Quadratic pressure: mixed. Strict relative momentum residual <= 1e-9.

**quadratic: NOT mesh converged**
