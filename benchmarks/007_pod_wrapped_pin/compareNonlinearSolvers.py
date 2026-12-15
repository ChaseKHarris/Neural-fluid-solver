"""Small full-order transient benchmark: baseline versus acceleration.

Use the same wrapped-pin discretization, boundary data and Schur backend
for all policies. This is a performance and equivalence study, not a new
CFD validation. Run directly from the repository root.
"""
from dataclasses import replace
from pathlib import Path
from time import perf_counter
import json
import runpy
import numpy as np
from numericalResearch.solvers import (
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings,
    ReusedLinearSystems, ReuseSettings, SchurSettings,
)
from numericalResearch.diagnostics.progress import SolverProgress

HERE=Path(__file__).resolve().parent
B=runpy.run_path(str(HERE/"runTransient.py"))
MESH=replace(B["MESH"],transverseLevels=0,axialFactor=1)
FLOW=B["FLOW"]
DT=.001
STEPS=2
OUTPUT=HERE/"nonlinearComparison.json"
LINEAR=ReuseSettings(method="schur-gmres",restart=50,maxCycles=12,
                      schur=SchurSettings(pressureMethod="ilu"))
CASES={
    "baseline": FLOW,
    "anderson": replace(FLOW,anderson=AndersonSettings(enabled=True)),
    "combined": replace(FLOW,anderson=AndersonSettings(enabled=True),
        inexactLinear=InexactLinearSettings(enabled=True),
        temporalPredictor=TemporalPredictorSettings(enabled=True)),
}


def run(meshSettings=MESH,cases=CASES,dt=DT,steps=STEPS,
        linear=LINEAR,output=OUTPUT):
    reference=[]
    report={"dt":dt,"steps":steps,"cases":{}}
    for name,settings in cases.items():
        print("NONLINEAR_CASE",name,flush=True)
        model,solver,initial,physical=B["prepare"](meshSettings,settings)
        backend=ReusedLinearSystems(linear,velocityUnknowns=solver.fe.n*solver.fe.dim)
        solver.linearReducer=backend
        solver.progress=SolverProgress(console=False)
        state=solver.initial(**initial)
        previous=None
        rows=[]
        report["mesh"]={k:solver.fe.mesh.metrics[k] for k in ("nodes","prisms","minimumPrismQuality")}
        for i in range(steps):
            t=perf_counter()
            result=solver.step(state,dt,raiseOnFailure=False,previousState=previous)
            elapsed=perf_counter()-t
            row=B["metrics"](solver,result,physical,elapsed)
            previous,state=state,result.state
            fields=B["fields"](state)
            if name=="baseline":
                reference.append(fields)
            elif i<len(reference):
                row["fieldErrors"]=B["compare"](solver,[reference[i]],[fields],[i+1],0)[0]
                baseline=report["cases"]["baseline"]["history"][i]
                for key in ("meanStaticPressureDropPa","bulkRiseK","maxPinTemperatureK"):
                    a,b=baseline[key],row[key]
                    if key=="maxPinTemperatureK": a-=B["REFERENCE_T"]; b-=B["REFERENCE_T"]
                    row[key+"RelativeError"]=abs(b-a)/max(abs(a),1e-30)
            rows.append(row)
            print("NONLINEAR_STEP",json.dumps(dict(case=name,step=i+1,elapsed=elapsed,
                iterations=result.iterations,accepted=row["accepted"],nonlinear=row["nonlinear"],
                fieldErrors=row.get("fieldErrors"))),flush=True)
            if not row["accepted"]: break
        report["cases"][name]=dict(history=rows,linear=backend.diagnostics(),
            totalSeconds=sum(x["elapsedSeconds"] for x in rows),
            totalIterations=sum(x["iterations"] for x in rows),
            accepted=len(rows)==steps and all(x["accepted"] for x in rows))
        backend.clear()
        Path(output).write_text(json.dumps(report,indent=2,allow_nan=False))
        del solver,model,backend
    return report


if __name__=="__main__":
    run()
