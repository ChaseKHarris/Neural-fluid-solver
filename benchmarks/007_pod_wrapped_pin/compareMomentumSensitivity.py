"""Restart/pressure-preconditioner sensitivity on one captured momentum matrix.

Use an accepted refined checkpoint for the expensive case. Equal strict
tolerances, identical RHS and equal maximum Krylov iteration budgets.
Cold solves measure setup + solve, not long-term reuse efficiency.
"""
from pathlib import Path
import runpy
from numericalResearch.solvers import ReuseSettings,SchurSettings

HERE=Path(__file__).resolve().parent
B=runpy.run_path(str(HERE/"compareMomentumSolvers.py"))
MESH=B["MESH"]
FLOW=B["FLOW"]
CHECKPOINT=None  # HERE/"localCPUTransientResults/cartesian/step000001.npz"
OUTPUT=HERE/"momentumSensitivity.json"
RESTARTS=(50,100,150)
PRESSURE_METHODS=("ilu","amg")
MAX_ITERATIONS=600

def methods(restarts=RESTARTS,pressureMethods=PRESSURE_METHODS,maxIterations=MAX_ITERATIONS):
    if any(maxIterations%r for r in restarts):
        raise ValueError("Use restart lengths that divide the common iteration budget")
    return {f"{p}-{r}":ReuseSettings(method="schur-gmres",restart=r,
                  maxCycles=maxIterations//r,warmStart=False,console=False,
                  schur=SchurSettings(pressureMethod=p))
            for p in pressureMethods for r in restarts}

def run(meshSettings=MESH,checkpoint=CHECKPOINT,output=OUTPUT):
    report=B["run"](meshSettings=meshSettings,flowSettings=FLOW,checkpoint=checkpoint,
                    methods=methods(),output=output)
    for name,row in report["methods"].items():
        print("MOMENTUM_SENSITIVITY",name,row["converged"],row["elapsedSeconds"],
              row.get("trueResidual"),row["diagnostics"]["systems"].get("momentum",{}).get("iterations"),flush=True)
    return report

if __name__=="__main__":
    run()
