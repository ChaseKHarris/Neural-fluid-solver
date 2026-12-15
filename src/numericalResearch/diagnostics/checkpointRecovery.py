"""Explicit non-destructive import of accepted full-order checkpoints."""
from pathlib import Path
import json
import shutil
import filecmp
import numpy as np


def seedAcceptedPrefix(source,output,config,solver,time,loadState,atomicJson):
    source,output=Path(source).resolve(),Path(output).resolve()
    if source==output:
        raise ValueError("Recovery output must differ from source")
    old=json.loads((source/"settings.json").read_text())
    if old["mesh"]!=config["mesh"] or old["time"]["dt"]!=config["time"]["dt"]:
        raise ValueError("Recovery mesh or physical timestep differs")
    controls={"anderson","inexactLinear","temporalPredictor","turbulenceIteration","conservation"}
    if {k:v for k,v in old["flow"].items() if k not in controls}!={k:v for k,v in config["flow"].items() if k not in controls}:
        raise ValueError("Recovery discretization or convergence settings differ")
    dst=output/"cartesian"
    provenance=output/"recovery.json"
    if provenance.exists():
        if json.loads(provenance.read_text())["source"]!=str(source):
            raise ValueError("Recovery source changed")
        return
    paths=sorted(p for p in (source/"cartesian").glob("step*.npz") if p.stem[4:].isdigit())
    accepted=[]
    for i,p in enumerate(paths):
        if p.name!=f"step{i:06d}.npz":
            raise ValueError("Non-contiguous source checkpoints")
        if i>time.steps:
            break
        state,row=loadState(p)
        if state.meshId!=solver.meshId or not np.isclose(state.time,i*time.dt,rtol=0,atol=1e-11):
            raise ValueError("Recovery checkpoint mesh or time mismatch")
        if i and not row.get("accepted",False):
            break
        if i:
            mass=solver.massFlux.measure(state.velocity,solver.settings.conservation)
            if not mass["passed"] or not row.get("converged",False):
                raise ValueError(f"Source step {i} does not meet current mass/convergence gate")
            if not (row["massImbalanceFraction"]<1e-6 and abs(row["graphEnergyResidualW"])/row["heatInputW"]<1e-6
                    and row["minimumTemperatureK"]>=293.149999 and row["minimumK"]>=0 and row["minimumOmega"]>0):
                raise ValueError(f"Source step {i} fails original physical gate")
        accepted.append(p)
    if not accepted:
        raise ValueError("No initial checkpoint in source")
    dst.mkdir(parents=True,exist_ok=True)
    expected={p.name for p in accepted}
    if any(p.name not in expected for p in dst.glob("step*.npz") if p.stem[4:].isdigit()):
        raise ValueError("Recovery destination contains unrelated checkpoints")
    for p in accepted:
        target=dst/p.name
        if target.exists():
            if not filecmp.cmp(p,target,shallow=False):
                raise ValueError(f"Recovery destination conflict: {target.name}")
            continue
        tmp=target.with_suffix(".tmp.npz")
        shutil.copyfile(p,tmp)
        tmp.replace(target)
    atomicJson(provenance,dict(source=str(source),lastImportedStep=len(accepted)-1,
                              sourceSettings=old,note="Imported accepted prefix only; no rejected or POD state imported."))
    print(f"Imported accepted checkpoints 0 through {len(accepted)-1}",flush=True)
