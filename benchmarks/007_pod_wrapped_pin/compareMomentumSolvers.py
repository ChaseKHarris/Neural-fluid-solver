"""Compare sparse backends on an actual assembled momentum-pressure matrix.

Run from repository root:
    python -u benchmarks/007_pod_wrapped_pin/compareMomentumSolvers.py

No transient or POD training is required. Set CHECKPOINT to an accepted
full-order NPZ from a later time to benchmark the corresponding next step.
Every backend receives the same matrix, RHS, constraints and tolerance.
The measurements are cold solves; they exclude FE assembly, and do not
predict warm-start or end-to-end transient speedup.
"""
import os
THREADS = 4
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(name, str(THREADS))

from pathlib import Path
from time import perf_counter
import gc
import json
import runpy
import numpy as np
from numericalResearch.solvers import ReuseSettings, ReusedLinearSystems, SchurSettings
from numericalResearch.solvers.incompressible import FlowState

HERE = Path(__file__).resolve().parent
B = runpy.run_path(str(HERE/"runTransient.py"))
MESH = B["MESH"]
FLOW = B["FLOW"]
DT = .001
CHECKPOINT = None  # e.g. HERE/"localTransientResults/cartesian/step000001.npz"
OUTPUT = HERE/"momentumSolverComparison.json"
METHODS = {
    "monolithicILU": ReuseSettings(method="ilu-gmres", restart=50, maxCycles=12,
                                   warmStart=False, console=True),
    "blockSchurILU": ReuseSettings(method="schur-gmres", restart=50, maxCycles=12,
                                   warmStart=False, console=True),
    "blockSchurAMG": ReuseSettings(method="schur-gmres", restart=50, maxCycles=12,
                                   warmStart=False, console=True,
                                   schur=SchurSettings(pressureMethod="amg")),
}


class MomentumCaptured(Exception):
    """Stop after assembling the first momentum system, before any solve."""


class MomentumCapture:
    def __init__(self):
        self.system = None

    def projectInitial(self, field, x, fixed, values):
        x = x.copy()
        x[fixed] = values
        return x

    def solve(self, A, b, fixed, values, rtol, *, stage, field, progress=None):
        if field != "momentum":
            raise RuntimeError("Expected momentum to be assembled first")
        self.system = A, b, fixed, values, rtol
        raise MomentumCaptured


def assemble(solver, state, dt):
    capture = MomentumCapture()
    previous = solver.linearReducer
    solver.linearReducer = capture
    start = perf_counter()
    try:
        solver.step(state, dt)
    except MomentumCaptured:
        return capture.system, perf_counter()-start
    finally:
        solver.linearReducer = previous
    raise RuntimeError("Momentum system was not captured")


def run(meshSettings=MESH, flowSettings=FLOW, dt=DT, checkpoint=CHECKPOINT,
        methods=METHODS, output=OUTPUT):
    model, solver, initial, physical = B["prepare"](meshSettings, flowSettings)
    state = solver.initial(**initial)
    if checkpoint is not None:
        with np.load(checkpoint) as data:
            if not json.loads(str(data["row"])).get("accepted", False):
                raise ValueError("Choose an accepted physical checkpoint")
            state = FlowState(**{k:data[k] for k in ("velocity","pressure","temperature","k","omega")},
                              time=float(data["time"]), meshId=str(data["meshId"]))
        if state.meshId != solver.meshId:
            raise ValueError("Checkpoint mesh differs from comparison mesh")
    (A, b, fixed, values, tolerance), assemblySeconds = assemble(solver, state, dt)
    velocityUnknowns = solver.fe.n * solver.fe.dim
    free = np.ones(len(b), bool)
    free[fixed] = False
    lift = np.zeros(len(b))
    lift[fixed] = values
    scale = max(np.linalg.norm((b-A@lift)[free]), 1e-30)
    report = dict(time=state.time+dt, meshId=solver.meshId, assemblySeconds=assemblySeconds,
                  fullDOF=len(b), freeDOF=int(free.sum()), nonzeros=A.nnz, methods={})
    reference = None
    for name, settings in methods.items():
        print(f"Comparing {name}", flush=True)
        backend = ReusedLinearSystems(settings, velocityUnknowns=velocityUnknowns)
        start = perf_counter()
        row = {}
        try:
            x = backend.solve(A,b,fixed,values,tolerance,field="momentum",stage=name)
            row["trueResidual"] = float(np.linalg.norm((A@x-b)[free])/scale)
            if reference is None:
                reference = x.copy()
                report["comparisonReference"] = name
            row["relativeSolutionDifference"] = float(np.linalg.norm(x-reference)/max(np.linalg.norm(reference),1e-30))
            for field, sl in (("velocity", slice(0,velocityUnknowns)),
                              ("pressure", slice(velocityUnknowns,None))):
                row[field+"RelativeDifference"] = float(np.linalg.norm(x[sl]-reference[sl]) / max(np.linalg.norm(reference[sl]),1e-30))
            row["converged"] = True
        except (RuntimeError, ValueError, ImportError) as exc:
            row.update(converged=False,error=str(exc))
        finally:
            row["elapsedSeconds"] = perf_counter()-start
            row["diagnostics"] = backend.diagnostics()
            report["methods"][name] = row
            backend.clear()
            del backend
            gc.collect()
            Path(output).write_text(json.dumps(report,indent=2,allow_nan=False))
        print(name, row, flush=True)
    return report


if __name__ == "__main__":
    run()
