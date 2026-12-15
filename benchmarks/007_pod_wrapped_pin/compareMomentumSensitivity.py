"""Compare restart lengths and pressure preconditioners on real Picard systems.

The reference trajectory is captured once; every configuration replays the
same sequence, in the same order, at the same strict tolerances. Factors and
accepted solutions are reused across the changing matrices. The first solve
has a cold preconditioner but the same physical initial guess for all cases.
Later solves measure warm reuse, not repeated solves of an identical matrix.
"""
from numericalResearch.execution import ExecutionSettings

THREADS = min(4, ExecutionSettings.validateAllocation())
EXECUTION = ExecutionSettings.sharedMemory(assemblyThreads=THREADS, blasThreads=THREADS)
if __name__ == "__main__":
    EXECUTION.configureEnvironment()

from dataclasses import asdict, replace
from pathlib import Path
from time import perf_counter
import gc
import json
import runpy
import numpy as np
from numericalResearch.solvers import ReuseSettings, ReusedLinearSystems, SchurSettings
from numericalResearch.diagnostics.linearReplay import LinearReplayRecorder, ReplayCaptured

HERE = Path(__file__).resolve().parent
B = runpy.run_path(str(HERE/"runTransient.py"))
LOAD = runpy.run_path(str(HERE/"compareNestedTurbulence.py"))["loadCheckpoint"]
MESH = B["MESH"]
FLOW = B["FLOW"]
DT = .001
CHECKPOINT = None  # HERE/"localCPUTransientResults/cartesian/step000001.npz"
OUTPUT = HERE/"momentumSensitivity.json"
RESTARTS = (50, 100, 150)
PRESSURE_METHODS = ("ilu", "amg")
MAX_ITERATIONS = 600
CAPTURE_COUNT = 3


def methods(restarts=RESTARTS, pressureMethods=PRESSURE_METHODS, maxIterations=MAX_ITERATIONS):
    if maxIterations < 1 or any(r < 1 or maxIterations % r for r in restarts):
        raise ValueError("Use positive restart lengths that divide the common iteration budget")
    return {f"{p}-{r}": ReuseSettings(method="schur-gmres", restart=r,
                maxCycles=maxIterations//r, warmStart=True, reuse=True,
                allowDirectFallback=False, schur=SchurSettings(pressureMethod=p))
            for p in pressureMethods for r in restarts}


def capture(meshSettings, flow, dt, checkpoint, count, execution):
    # Use the original strict Picard trajectory, without inner acceleration
    # or predictor, to generate a shared, reproducible matrix sequence.
    model, solver, initial, physical = B["prepare"](meshSettings, flow, execution=execution)
    state = solver.initial(**initial) if checkpoint is None else LOAD(checkpoint,solver)
    velocityUnknowns = solver.fe.n*solver.fe.dim
    baseline = ReusedLinearSystems(methods()["ilu-50"], velocityUnknowns=velocityUnknowns)
    recorder = LinearReplayRecorder(baseline,"momentum",count)
    solver.linearReducer = recorder
    start = perf_counter()
    try:
        solver.step(state,dt)
    except ReplayCaptured:
        pass
    finally:
        baseline.clear()
    elapsed = perf_counter()-start
    if not recorder.systems:
        raise RuntimeError("No momentum systems captured")
    report = dict(meshId=solver.meshId,time=state.time+dt,
                  captureSeconds=elapsed,requestedSystems=count,
                  capturedSystems=len(recorder.systems),
                  fullDOF=len(recorder.systems[0].rhs),
                  freeDOF=len(recorder.systems[0].rhs)-len(np.unique(recorder.systems[0].fixed)),
                  nonzeros=[int(s.matrix.nnz) for s in recorder.systems])
    return recorder.systems, recorder.initialGuess, velocityUnknowns, report


def relativeDifference(x, y):
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-30))


def replay(systems, initialGuess, velocityUnknowns, settings, reference):
    backend = ReusedLinearSystems(settings, velocityUnknowns=velocityUnknowns)
    if initialGuess is not None:
        first = systems[0]
        backend.projectInitial("momentum",initialGuess,first.fixed,first.values)
    rows, solutions = [], []
    row = dict(converged=False, settings=asdict(settings), solves=rows)
    start = perf_counter()
    try:
        for i, system in enumerate(systems):
            prior = backend.diagnostics()["systems"].get("momentum",{}).copy()
            t = perf_counter()
            x = system.solve(backend,"momentum")
            elapsed = perf_counter()-t
            now = backend.diagnostics()["systems"]["momentum"]
            metrics = dict(index=i+1,elapsedSeconds=elapsed,
                           trueResidual=system.relativeResidual(x),
                           iterations=now["iterations"]-prior.get("iterations",0),
                           setupSeconds=now["setupSeconds"]-prior.get("setupSeconds",0.),
                           krylovSeconds=now["krylovSeconds"]-prior.get("krylovSeconds",0.),
                           reusedPreconditioner=now["reusedSolves"]>prior.get("reusedSolves",0))
            if reference is not None:
                y = reference[i]
                metrics.update(relativeSolutionDifference=relativeDifference(x,y),
                    velocityRelativeDifference=relativeDifference(x[:velocityUnknowns],y[:velocityUnknowns]),
                    pressureRelativeDifference=relativeDifference(x[velocityUnknowns:],y[velocityUnknowns:]))
            else:
                metrics.update(relativeSolutionDifference=0.,velocityRelativeDifference=0.,pressureRelativeDifference=0.)
            rows.append(metrics)
            solutions.append(x)
        row["converged"] = True
    except (RuntimeError, ValueError, ImportError, MemoryError) as exc:
        row["error"] = str(exc)
    finally:
        row["elapsedSeconds"] = perf_counter()-start
        row["diagnostics"] = backend.diagnostics()
        row["coldSeconds"] = rows[0]["elapsedSeconds"] if rows else None
        row["warmSeconds"] = sum(s["elapsedSeconds"] for s in rows[1:]) if len(rows)>1 else None
        for key in ("trueResidual","relativeSolutionDifference","velocityRelativeDifference","pressureRelativeDifference"):
            row[key] = max((s[key] for s in rows),default=None)
        backend.clear()
    return row, solutions


def run(meshSettings=MESH, checkpoint=CHECKPOINT, output=OUTPUT, *,
        flow=FLOW, dt=DT, count=CAPTURE_COUNT, execution=EXECUTION, configurations=None):
    with execution.activate():
        systems, guess, split, report = capture(meshSettings,flow,dt,checkpoint,count,execution)
        report.update(execution=execution.diagnostics(), checkpoint=str(checkpoint) if checkpoint else None,
                      methods={},comparisonReference=None)
        gc.collect()
        reference = None
        for name, settings in (methods() if configurations is None else configurations).items():
            print("Comparing",name,flush=True)
            row, solutions = replay(systems,guess,split,settings,reference)
            if reference is None and row["converged"]:
                reference = solutions
                report["comparisonReference"] = name
            report["methods"][name] = row
            print("MOMENTUM_SENSITIVITY",name,row["converged"],row["elapsedSeconds"],
                  row["trueResidual"],row["diagnostics"]["systems"].get("momentum",{}).get("iterations"),
                  "cold",row["coldSeconds"],"warm",row["warmSeconds"],flush=True)
            Path(output).write_text(json.dumps(report,indent=2,allow_nan=False))
            del solutions
            gc.collect()
        return report


if __name__ == "__main__":
    run()
