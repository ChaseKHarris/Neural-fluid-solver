"""Exercise the real local script's full-order checkpoint workflow."""
from dataclasses import replace
from pathlib import Path
import json
import runpy
import tempfile
from numericalResearch.execution import ExecutionSettings
from numericalResearch.solvers import ReusedLinearSystems

HERE=Path(__file__).resolve().parent
S=runpy.run_path(str(HERE/"runLocalTransient.py"))
execution=ExecutionSettings.sharedMemory(
    assemblyThreads=min(4,ExecutionSettings.validateAllocation()),blasThreads=1)
mesh=replace(S["MESH"],transverseLevels=0,axialFactor=1)
time=replace(S["TIME"],steps=2)
reuse=replace(S["REUSE"],console=False)


def run():
    with tempfile.TemporaryDirectory() as directory, execution.activate():
        output=Path(directory)/"cartesian"
        model,solver,initial,physical=S["B"]["prepare"](mesh,S["FLOW"],execution=execution)
        solver.linearReducer=ReusedLinearSystems(reuse,velocityUnknowns=solver.fe.dim*solver.fe.n)
        first=S["evolve"](solver,initial,physical,output,time)
        assert len(first)==2 and all(row["accepted"] for row in first)
        assert (output/"step000002.npz").exists()
        assert json.loads((output/"executionDiagnostics.json").read_text())["activeAssemblyThreads"]==execution.assemblyThreads
        assert json.loads((output/"assemblyDiagnostics.json").read_text())["backend"]=="CompiledAssembly"
        assert json.loads((output/"nonlinearDiagnostics.json").read_text())["converged"]
        # Reopen from the two saved states; no repeated physical solve.
        resumed=S["evolve"](solver,initial,physical,output,time)
        assert resumed==first
        print("LOCAL_CPU_SMOKE",len(resumed),[x["iterations"] for x in resumed],flush=True)


if __name__=="__main__":
    run()
