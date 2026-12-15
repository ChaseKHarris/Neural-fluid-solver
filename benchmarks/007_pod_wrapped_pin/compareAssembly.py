"""Compare complete assembled momentum matrices on benchmark 007.

First-call (including any compilation/cache load), setup and warm assembly are timed separately. The same
physical state, matrix constraints and RHS are used for each CPU backend.
Optional end-to-end transient verification compares all physical fields.
"""
from numericalResearch.execution import ExecutionSettings

# Keep BLAS fixed while sweeping assembly threads, including Accelerate.
if __name__=="__main__":
    ExecutionSettings().configureEnvironment()

from pathlib import Path
from dataclasses import replace
from time import perf_counter
import gc
import json
import runpy
import numpy as np
from numericalResearch.solvers import ReuseSettings, ReusedLinearSystems, SchurSettings

HERE=Path(__file__).resolve().parent
B=runpy.run_path(str(HERE/"runTransient.py"))
CAPTURE=runpy.run_path(str(HERE/"compareMomentumSolvers.py"))["assemble"]
MESH=replace(B["MESH"],transverseLevels=0,axialFactor=1)
FLOW=B["FLOW"]
DT=.001
REPEATS=3
TRANSIENT_STEPS=2
OUTPUT=HERE/"assemblyComparison.json"
THREADS=tuple(t for t in (1,2,4,6,10) if t<=ExecutionSettings.validateAllocation())
LINEAR=ReuseSettings(method="schur-gmres",restart=50,maxCycles=12,
                      schur=SchurSettings(pressureMethod="ilu"))


def difference(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))


def run(meshSettings=MESH,flow=FLOW,dt=DT,repeats=REPEATS,
        transientSteps=TRANSIENT_STEPS,threads=THREADS,output=OUTPUT):
    cases={"numpy":ExecutionSettings(),"csr":ExecutionSettings("csr")}
    cases.update({f"numba{t}":ExecutionSettings.sharedMemory(assemblyThreads=t) for t in threads})
    report=dict(cases={},dt=dt,repeats=repeats)
    reference=None
    states=[]
    for name,execution in cases.items():
        print("ASSEMBLY_CASE",name,flush=True)
        with execution.activate():
            start=perf_counter()
            model,solver,initial,physical=B["prepare"](meshSettings,flow,execution=execution)
            setup=perf_counter()-start
            state=solver.initial(**initial)
            cold,t=CAPTURE(solver,state,dt)
            times=[]
            for _ in range(repeats):
                captured,elapsed=CAPTURE(solver,state,dt)
                times.append(elapsed)
            A,b,fixed,values,tolerance=captured
            if reference is None: reference=(A.copy(),b.copy(),fixed.copy(),values.copy())
            R,rb,rf,rv=reference
            assert np.array_equal(fixed,rf) and np.array_equal(values,rv)
            matrixError=float(np.linalg.norm((A-R).data)/max(np.linalg.norm(R.data),1e-30))
            rhsError=difference(b,rb)
            assert matrixError<1e-12 and rhsError<1e-12
            row=dict(setupSeconds=setup,firstAssemblySeconds=t,warmSeconds=times,
                     medianAssemblySeconds=float(np.median(times)),matrixRelativeError=matrixError,
                     rhsRelativeError=rhsError,execution=execution.diagnostics(),
                     assembly=solver.fe.assembly.diagnostics())
            report["mesh"]={k:solver.fe.mesh.metrics[k] for k in ("nodes","prisms")}
            del cold,captured,A,b
            # Only reference and highest-thread compiled case need full
            # trajectories; the other cases compare identical matrices.
            if transientSteps and (name=="numpy" or name==f"numba{max(threads)}"):
                backend=ReusedLinearSystems(LINEAR,velocityUnknowns=solver.fe.n*solver.fe.dim)
                solver.linearReducer=backend
                histories=[]
                for i in range(transientSteps):
                    start=perf_counter()
                    result=solver.step(state,dt)
                    elapsed=perf_counter()-start
                    state=result.state
                    metrics=B["metrics"](solver,result,physical,elapsed)
                    assert metrics["accepted"]
                    fields=B["fields"](state)
                    if name=="numpy": states.append(fields)
                    else:
                        errors=B["compare"](solver,[states[i]],[fields],[i+1],0)[0]
                        metrics["fieldErrors"]=errors
                        assert all(v<1e-6 for k,v in errors.items() if k.endswith("RelativeL2")),errors
                    histories.append(metrics)
                row["transientSeconds"]=sum(x["elapsedSeconds"] for x in histories)
                row["transientHistory"]=histories
                row["linearDiagnostics"]=backend.diagnostics()
                backend.clear()
            report["cases"][name]=row
            row["assemblySpeedup"]=report["cases"]["numpy"]["medianAssemblySeconds"]/row["medianAssemblySeconds"]
            Path(output).write_text(json.dumps(report,indent=2,allow_nan=False))
            print("ASSEMBLY_SUMMARY",json.dumps({k:row[k] for k in ("medianAssemblySeconds","firstAssemblySeconds","assemblySpeedup","matrixRelativeError","rhsRelativeError")}|{"case":name,"transientSeconds":row.get("transientSeconds")}),flush=True)
            if "transientHistory" in row:
                for i,h in enumerate(row["transientHistory"]):
                    print("ASSEMBLY_TRANSIENT",name,i+1,h["iterations"],h["accepted"],h.get("fieldErrors"),flush=True)
            del solver,model
            gc.collect()
    return report


if __name__=="__main__":
    run()
