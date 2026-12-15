"""Restartable local execution of the two refined transient SST models.

Run from repository root with python -u benchmarks/007_pod_wrapped_pin/runLocalTransient.py.
Edit the settings below. Every completed physical step is saved atomically.
Restart with identical settings to resume. Changing settings requires a new
output directory. Full fields remain on disk; only training states are loaded
together. No CLI parser, no remote service needed.
"""
from numericalResearch.execution import ExecutionSettings

# M5 MacBook Air: 4 performance cores, 6 efficiency cores, 24 GiB.
# Benchmark 4 vs 6 vs 10 assembly threads before changing this.
EXECUTION=ExecutionSettings.macOS(assemblyThreads=4,blasThreads=4)
# For a single Azure CPU node, e.g.:
# EXECUTION=ExecutionSettings.sharedMemory(assemblyThreads=16,blasThreads=1)
# Reference path: ExecutionSettings(assemblyBackend="numpy",blasThreads=4)
if __name__=="__main__":
    EXECUTION.configureEnvironment()

from pathlib import Path
from dataclasses import asdict,replace
from time import perf_counter
import csv,json,runpy,zipfile,traceback
import numpy as np
from numericalResearch.solvers.incompressible import FlowState
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.solvers import (ReusedLinearSystems, ReuseSettings, SchurSettings,
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings,
    TurbulenceIterationSettings)
from numericalResearch.reduction.globalGalerkin import trainGlobal
from numericalResearch.solvers.stepRetry import StepRetrySettings, StepRetryError, solveAcceptedStep
from numericalResearch.diagnostics.checkpointRecovery import seedAcceptedPrefix

HERE=Path(__file__).resolve().parent
B=runpy.run_path(str(HERE/"runTransient.py"))
MESH=B["MESH"]
TIME=B["TimeSettings"](dt=.001,steps=64,outputEvery=1)
FLOW=replace(
    B["FLOW"],
    anderson=AndersonSettings(enabled=True, depth=4, startIteration=3),
    inexactLinear=InexactLinearSettings(enabled=True, maximumTolerance=1e-4),
    temporalPredictor=TemporalPredictorSettings(enabled=True,positivityPreserving=True),
    turbulenceIteration=TurbulenceIterationSettings(
        enabled=True,maxInnerIterations=10,tolerance=5e-4,relaxation=.85,
        anderson=AndersonSettings(enabled=True,depth=4,startIteration=3),
    ),
)
POD=B["POD"]
REUSE=ReuseSettings(
    method="schur-gmres",
    maxCycles=12,
    restart=50,  # compareMomentumSensitivity.py tests 50/100/150 and ILU/AMG
    warmStart=True,
    allowDirectFallback=False,
    console=True,
    schur=SchurSettings(pressureMethod="ilu"),
)
# Preserve the existing ILU reference checkpoints and independent timings.
OUTPUT=HERE/"localConservativeTransientResults"
RETRY=StepRetrySettings(enabled=True,iterationMultiplier=2)
# Export summary/plots by default, and optionally all raw checkpoint files.
EXPORT_RAW=False
LIVE_PROGRESS=True
PROGRESS_EVERY=10
SAVE_COMPATIBLE_FIELDS=True  # writes the NPZ format used by plotTransientFields.py
KEYS=("velocity","pressure","temperature","k","omega")

def atomicJson(path,obj):
    tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(obj,indent=2,allow_nan=False));tmp.replace(path)

def atomicNPZ(path,**arrays):
    tmp=path.with_suffix(".tmp.npz");np.savez_compressed(tmp,**arrays);tmp.replace(path)

def snapshot(path,s,row):
    atomicNPZ(path,**{k:getattr(s,k) for k in KEYS},time=s.time,meshId=s.meshId,row=json.dumps(row,allow_nan=False))

def loadState(path):
    with np.load(path) as d:
        return FlowState(**{k:d[k] for k in KEYS},time=float(d["time"]),meshId=str(d["meshId"])),json.loads(str(d["row"]))

def export(output,raw=EXPORT_RAW):
    path=output.parent/(output.name+("_full" if raw else "_summary")+".zip")
    with zipfile.ZipFile(path,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        for p in sorted(output.rglob("*")):
            if not p.is_file() or ".tmp" in p.name:continue
            if not raw and p.suffix==".npz":continue
            z.write(p,p.relative_to(output.parent))
    print(f"Export: {path}",flush=True)
    return path

def evolve(solver,initial,physical,folder,time=TIME,retry=RETRY):
    folder.mkdir(parents=True,exist_ok=True)
    progress=SolverProgress(console=LIVE_PROGRESS,every=PROGRESS_EVERY)
    solver.progress=progress
    initialPath=folder/"step000000.npz"
    if not initialPath.exists():snapshot(initialPath,solver.initial(**initial),{})
    files=sorted(p for p in folder.glob("step*.npz") if p.stem[4:].isdigit());history=[]
    previousState=None
    state=None
    for i,p in enumerate(files):
        if p.name!=f"step{i:06d}.npz":raise RuntimeError("Non-contiguous checkpoint sequence")
        previousState=state
        state,row=loadState(p)
        if state.meshId!=solver.meshId or not np.isclose(state.time,i*time.dt,rtol=0,atol=1e-11):
            raise RuntimeError("Checkpoint mesh or time mismatch")
        if i:
            history.append(row)
            if not row["accepted"]:
                raise RuntimeError(f"Existing step {i} failed acceptance. Inspect its diagnostics before continuing.")
    progress.step=len(history)
    print(f"{folder.name}: resuming after {len(history)} / {time.steps} steps",flush=True)
    for i in range(len(history)+1,time.steps+1):
        t=perf_counter()
        print(f"{folder.name}: solving step {i}/{time.steps}, t={i*time.dt:.6f} s",flush=True)
        try:
            try:
                res,row=solveAcceptedStep(solver,state,time.dt,previousState,
                    lambda result,elapsed:B["metrics"](solver,result,physical,elapsed),retry)
            except StepRetryError as exc:
                atomicJson(folder/"failedStep.json",dict(step=i,attempts=exc.attempts))
                raise
            row["step"]=i
            row["time"]=float(res.state.time)
            if not row["accepted"]:
                snapshot(folder/"failedStep.npz",res.state,row)
                atomicJson(folder/"failedStep.json",row)
                raise RuntimeError(f"Step {i} failed nonlinear or physical acceptance after bounded retry")
            (folder/"failedStep.npz").unlink(missing_ok=True)
            (folder/"failedStep.json").unlink(missing_ok=True)
            previousState,state=state,res.state
            snapshot(folder/f"step{i:06d}.npz",state,row)
            history.append(row);atomicJson(folder/"history.json",history)
            print("LOCAL_STEP",json.dumps({k:row[k] for k in ("step","time","elapsedSeconds","iterations","accepted","meanK","meanOmega","meanNut","maxPinTemperatureK")}),flush=True)
        finally:
            # Persist partial linear timing and iteration counts even on failure.
            atomicJson(folder/"nonlinearDiagnostics.json",solver.nonlinearDiagnostics)
            atomicJson(folder/"assemblyDiagnostics.json",solver.fe.assembly.diagnostics())
            atomicJson(folder/"executionDiagnostics.json",solver.execution.diagnostics())
            if solver.linearReducer is not None:
                atomicJson(folder/"linearDiagnostics.json", solver.linearReducer.diagnostics())
            # Append events and clear memory; persist even when a step fails.
            file=folder/"progress.csv"
            if progress.events:
                from dataclasses import asdict
                with file.open("a",newline="") as f:
                    rows=[asdict(x) for x in progress.events]
                    writer=csv.DictWriter(f,fieldnames=list(rows[0]))
                    if f.tell()==0:writer.writeheader()
                    writer.writerows(rows)
                progress.events.clear()
    atomicJson(folder/"history.json",history)
    return history

def sampled(folder,time=TIME):
    indices=sorted(set([0,*range(time.outputEvery,time.steps+1,time.outputEvery),time.steps]))
    return [(i,folder/f"step{i:06d}.npz") for i in indices if (folder/f"step{i:06d}.npz").exists()]

def compatibleFields(folder,mesh,time=TIME):
    files=sampled(folder,time);steps=[i for i,_ in files]
    # One field at a time to avoid retaining two full trajectories in memory.
    data={}
    for key in KEYS:
        vals=[]
        for _,p in files:
            with np.load(p) as d:vals.append(d[key])
        data[key]=np.stack(vals);del vals
    atomicNPZ(folder/"fields.npz",**data,steps=steps,times=np.asarray(steps)*time.dt,points=mesh.points,cells=mesh.cells)

def run(output=OUTPUT,meshSettings=MESH,time=TIME,flow=FLOW,pod=POD,reuse=REUSE,execution=EXECUTION,*,retry=RETRY,recoverySource=None):
    with execution.activate():
        return _run(output,meshSettings,time,flow,pod,reuse,execution,retry,recoverySource)


def _run(output,meshSettings,time,flow,pod,reuse,execution,retry,recoverySource):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if time.steps<2 or len(set([0,*range(time.outputEvery,time.steps+1,time.outputEvery),time.steps]))<3:
        raise ValueError("At least three saved time states required for training and holdout")
    config=dict(mesh=asdict(meshSettings),time=asdict(time),flow=asdict(flow),pod=asdict(pod),linear=asdict(reuse),execution=asdict(execution),retry=asdict(retry),recoverySource=str(Path(recoverySource).resolve()) if recoverySource is not None else None)
    # Normalize tuples to JSON lists before checking restart compatibility.
    config=json.loads(json.dumps(config))
    manifest=output/"settings.json"
    if manifest.exists() and json.loads(manifest.read_text())!=config:raise RuntimeError("Settings changed. Choose a new OUTPUT directory.")
    atomicJson(manifest,config)
    (output/"failure.txt").unlink(missing_ok=True)
    try:
        atomicJson(output/"execution.json",execution.diagnostics())
        print("EXECUTION",execution.diagnostics(),flush=True)
        model,solver,initial,physical=B["prepare"](meshSettings,flow,execution=execution)
        full=ReusedLinearSystems(reuse, velocityUnknowns=solver.fe.dim * solver.fe.n)
        solver.linearReducer=full
        mesh=solver.fe.mesh
        meshInfo={k:mesh.metrics[k] for k in ("nodes","prisms","axialStations","minimumPrismQuality","minimumJacobian","triangleMinimum","wallCentroidResidualMax")}
        atomicJson(output/"meshSummary.json",meshInfo);print("MESH",meshInfo,flush=True)
        if not (output/"mesh.npz").exists():atomicNPZ(output/"mesh.npz",points=mesh.points,cells=mesh.cells,pinNodes=mesh.surface("pin").nodeIds)
        if recoverySource is not None:
            seedAcceptedPrefix(recoverySource,output,config,solver,time,loadState,atomicJson)
        a=evolve(solver,initial,physical,output/"cartesian",time,retry)
        if len(a)!=time.steps:raise RuntimeError("Incomplete full-order reference")
        if not all(x["accepted"] for x in a):raise RuntimeError("Reference is not accepted; refusing to train POD")
        # Use only earlier snapshots, never later held-out states.
        files=sampled(output/"cartesian",time)
        ntrain=max(2,min(len(files)-1,int(len(files)*pod.trainingFraction)))
        train=[B["fields"](loadState(p)[0]) for _,p in files[:ntrain]]
        start=perf_counter();reducer=trainGlobal(solver,train,pod);offline=perf_counter()-start;del train
        atomicJson(output/"basisSummary.json",reducer.diagnostics())
        atomicJson(output/"referenceLinear.json",full.diagnostics())
        atomicJson(output/"referenceAssembly.json",solver.fe.assembly.diagnostics())
        # Release large sparse factors before solving POD.
        full.clear();solver.linearReducer=reducer
        b=evolve(solver,initial,physical,output/"pod",time,retry)
        pfiles=dict(sampled(output/"pod",time))
        errors=[]
        for i,p in files:
            if i in pfiles:
                errors+=B["compare"](solver,[B["fields"](loadState(p)[0])],[B["fields"](loadState(pfiles[i])[0])],[i],files[ntrain-1][0])
        ta=sum(x["elapsedSeconds"] for x in a);tb=sum(x["elapsedSeconds"] for x in b)
        report=dict(mesh=meshInfo,time=asdict(time),flow=asdict(flow),pod=asdict(pod),trainingLastStep=files[ntrain-1][0],
            offlineSeconds=offline,fullSeconds=ta,podSeconds=tb,speedup=ta/tb,referenceLinear=full.diagnostics(),
            execution=execution.diagnostics(),assembly=solver.fe.assembly.diagnostics(),
            reduced=reducer.diagnostics(),referenceAccepted=all(x["accepted"] for x in a),
            podAccepted=len(b)==time.steps and all(x["accepted"] for x in b),errors=errors,finalCartesian=a[-1],finalPOD=b[-1],
            timingNote="Sum of recorded step solve and metric costs, excluding setup, disk I/O and training. Resumed run diagnostics cover current process only.",
            limitations=["Single refined mesh; no independent grid or time-step convergence study.","Full-order nonlinear assembly remains in POD.","Turbulence quantities are modeled URANS fields, not resolved eddies."])
        atomicJson(output/"comparison.json",report);B["plots"](a,b,errors,output)
        if SAVE_COMPATIBLE_FIELDS:
            for name in ("cartesian","pod"):compatibleFields(output/name,mesh,time)
            runpy.run_path(str(HERE/"plotTransientFields.py"))["run"](output)
        print("COMPARISON",json.dumps({k:v for k,v in report.items() if k!="errors"}),flush=True)
        return report
    except BaseException:
        (output/"failure.txt").write_text(traceback.format_exc())
        # Partial matched-time field errors are useful even when the reduced
        # trajectory stops at a rejected or nonconverged physical step.
        try:
            if "solver" in locals() and "ntrain" in locals():
                aa=dict(sampled(output/"cartesian",time))
                bb=dict(sampled(output/"pod",time))
                partial=[]
                for i in sorted(aa.keys() & bb.keys()):
                    partial+=B["compare"](solver,[B["fields"](loadState(aa[i])[0])],[B["fields"](loadState(bb[i])[0])],[i],files[ntrain-1][0])
                atomicJson(output/"partialErrors.json",partial)
        except Exception:
            (output/"postprocessFailure.txt").write_text(traceback.format_exc())
        raise
    finally:export(output)

if __name__=="__main__":run()
