"""Two-case transient comparison: refined 3D transported SST vs global POD SST.

All controls are ordinary Python dataclasses, editable in this script or
importable from the source API. No command-line parser. SI units throughout.
"""
from dataclasses import dataclass,asdict
from pathlib import Path
from time import perf_counter
import json,runpy
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numericalResearch.solvers import SST,Boundary,FlowSettings,ConservationSettings
from numericalResearch.execution import ExecutionSettings
from numericalResearch.meshing.refinedHelix import RefinedSingleHelixSettings
from numericalResearch.solvers import ReuseSettings, ReusedLinearSystems
from numericalResearch.reduction.globalGalerkin import GlobalPODSettings, trainGlobal
from numericalResearch.diagnostics.progress import SolverProgress

HERE=Path(__file__).resolve().parent
FOUR=runpy.run_path(str(HERE.parent/"004_heated_wrapped_pin"/"run.py"))
OUTPUT=HERE/"transientResults"

@dataclass(frozen=True)
class TimeSettings:
    dt: float=.001
    steps: int=64
    outputEvery: int=1
    def __post_init__(self):
        if self.dt<=0 or self.steps<2 or self.outputEvery<1:raise ValueError("Invalid time controls")

MESH=RefinedSingleHelixSettings()
TIME=TimeSettings()
FLOW=FlowSettings(tolerance=2e-3,maxIterations=60,relaxation=.85,stabilization=.5,linearTolerance=1e-8,skewConvection=True,gradDiv=.15,adaptiveRelaxation=True,thermalScheme="conservativeGraph",conservation=ConservationSettings(massImbalanceTolerance=1e-6))
POD=GlobalPODSettings()
REUSE=ReuseSettings()
REFERENCE_T=293.15

def prepare(meshSettings=MESH,flowSettings=FLOW,reducer=None,execution=ExecutionSettings()):
    model,velocity,kField,omega0,physical=FOUR["prepare"](meshSettings, SolverProgress(console=False,every=10))
    mesh=model.mesh
    bc={"inlet":Boundary.inlet(velocity,temperature=REFERENCE_T,k=kField,omega=omega0),
        "outlet":Boundary.outlet(0.),"pin":Boundary.noSlip(heatFlux=FOUR["PIN_HEAT_FLUX"]),
        "wire":Boundary.noSlip(),"duct":Boundary.noSlip()}
    if "crop" in mesh.surfaceNames:bc["crop"]=Boundary.noSlip()
    model.setBoundaries(bc)
    initial=dict(velocity=velocity,temperature=REFERENCE_T,k=kField,omega=omega0)
    solver=model.configureFlow(SST(),flowSettings,initial=initial,linearReducer=reducer,execution=execution)
    return model,solver,initial,physical

def fields(s):return {k:getattr(s,k).copy() for k in ("velocity","pressure","temperature","k","omega")}

def metrics(solver,result,physical,elapsed):
    s=result.state;f=solver.fe;row,pressure=FOUR["summarize"](solver,result,physical,"k_omega_sst",elapsed)
    nut=solver._closure(s.velocity,s.k,s.omega)["nut"]
    row.update(time=s.time,meanK=float(np.sum(f.W*f.at(s.k))/f.W.sum()),meanOmega=float(np.sum(f.W*f.at(s.omega))/f.W.sum()),maxK=float(s.k.max()),maxOmega=float(s.omega.max()),minimumTemperatureK=float(s.temperature.min()),minimumK=float(s.k.min()),minimumOmega=float(s.omega.min()),meanNut=float(np.sum(f.W*nut)/f.W.sum()))
    row["nonlinear"]=solver.nonlinearDiagnostics.copy()
    row["accepted"]=bool(result.converged and row["massImbalanceFraction"]<1e-6 and abs(row.get("graphEnergyResidualW",float("inf")))/row["heatInputW"]<1e-6 and row["minimumTemperatureK"]>=REFERENCE_T-1e-6 and row["minimumK"]>=0 and row["minimumOmega"]>0)
    return row

def evolve(solver,initial,physical,time,folder):
    folder.mkdir(parents=True,exist_ok=True)
    state=solver.initial(**initial);history=[];snapshots=[fields(state)];sampleSteps=[0]
    start=perf_counter()
    previousState=None
    for i in range(1,time.steps+1):
        t=perf_counter();res=solver.step(state,time.dt,raiseOnFailure=False,previousState=previousState);cost=perf_counter()-t
        row=metrics(solver,res,physical,cost);row["step"]=i;history.append(row)
        print("TRANSIENT_STEP",json.dumps({k:row[k] for k in ("step","time","iterations","converged","accepted","elapsedSeconds","meanK","meanOmega","meanNut","maxPinTemperatureK","bulkRiseK","massImbalanceFraction","graphEnergyResidualW")}),flush=True)
        previousState,state=state,res.state
        if i%time.outputEvery==0 or i==time.steps:
            snapshots.append(fields(state));sampleSteps.append(i)
        (folder/"history.json").write_text(json.dumps(history,indent=2))
        if not row["converged"]:break
    elapsed=sum(r["elapsedSeconds"] for r in history)
    data={k:np.stack([x[k] for x in snapshots]) for k in snapshots[0]}
    np.savez_compressed(folder/"fields.npz",**data,steps=sampleSteps,times=np.asarray(sampleSteps)*time.dt,points=solver.fe.mesh.points,cells=solver.fe.mesh.cells)
    return history,snapshots,sampleSteps,elapsed

def compare(solver,reference,pod,steps,trainingLast):
    f=solver.fe;w=f.load(f.shape,np.ones_like(f.W));w/=w.sum()
    def rel(a,b):
        ww=w[:,None] if a.ndim==2 else w
        return float(np.sqrt(np.sum(ww*(a-b)**2)/max(np.sum(ww*b*b),1e-30)))
    rows=[]
    for step,a,b in zip(steps,reference,pod):
        r=dict(step=step,heldOut=bool(step>trainingLast))
        for key in a:
            x,y=b[key],a[key]
            if key=="temperature":x=x-REFERENCE_T;y=y-REFERENCE_T
            r[key+"RelativeL2"]=rel(x,y)
        ca=solver._closure(a["velocity"],a["k"],a["omega"])["nut"];cb=solver._closure(b["velocity"],b["k"],b["omega"])["nut"]
        r["nutRelativeL2"]=float(np.sqrt(np.sum(f.W*(ca-cb)**2)/max(np.sum(f.W*ca**2),1e-30)))
        rows.append(r)
    return rows

def plots(a,b,errors,path):
    fig,axs=plt.subplots(3,2,figsize=(11,10),layout="constrained")
    for ax,key,label in zip(axs.ravel(),("meanK","meanOmega","meanNut","maxPinTemperatureK","bulkRiseK","meanStaticPressureDropPa"),("Mean k (m²/s²)","Mean omega (1/s)","Mean eddy viscosity (m²/s)","Peak pin T (K)","Bulk rise (K)","Pressure drop (Pa)")):
        for rows,name in ((a,"Cartesian SST"),(b,"POD SST")):
            ax.plot([r["time"] for r in rows],[r[key] for r in rows],label=name)
        ax.set(xlabel="Time (s)",ylabel=label);ax.legend();ax.grid(alpha=.25)
    fig.savefig(path/"histories.png",dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    for key in ("velocity","temperature","k","omega","nut"):
        ax.plot([r["step"] for r in errors],[100*r[key+"RelativeL2"] for r in errors],label=key)
    ax.set(xlabel="Time increment",ylabel="Weighted field error (%)");ax.legend();ax.grid(alpha=.25);fig.savefig(path/"errors.png",dpi=160);plt.close(fig)

def run(meshSettings=MESH,time=TIME,flowSettings=FLOW,podSettings=POD,reuseSettings=REUSE,output=OUTPUT):
    output.mkdir(parents=True,exist_ok=True)
    model,solver,initial,physical=prepare(meshSettings,flowSettings)
    full=ReusedLinearSystems(reuseSettings, velocityUnknowns=solver.fe.dim * solver.fe.n)
    solver.linearReducer=full
    mesh=solver.fe.mesh
    print("REFINED_MESH",json.dumps({k:mesh.metrics[k] for k in ("nodes","prisms","axialStations","minimumPrismQuality","minimumJacobian","triangleMinimum","wallCentroidResidualMax")}),flush=True)
    a,ref,steps,fullTime=evolve(solver,initial,physical,time,output/"cartesian")
    if len(a)!=time.steps or not all(r["accepted"] for r in a):
        raise RuntimeError("Full reference incomplete or failed numerical/physical acceptance")
    ntrain=max(2,int(len(ref)*podSettings.trainingFraction));start=perf_counter()
    reducer=trainGlobal(solver,ref[:ntrain],podSettings);offline=perf_counter()-start
    # The online trajectory starts from the same physical initial fields.
    full.clear()
    solver.linearReducer=reducer
    b,pred,podSteps,podTime=evolve(solver,initial,physical,time,output/"pod")
    errors=compare(solver,ref,pred,podSteps,steps[ntrain-1])
    report=dict(mesh={k:mesh.metrics[k] for k in ("nodes","prisms","axialStations","minimumPrismQuality","minimumJacobian","triangleMinimum","wallCentroidResidualMax")},time=asdict(time),flow=asdict(flowSettings),pod=asdict(podSettings),trainingLastStep=steps[ntrain-1],offlineSeconds=offline,fullSeconds=fullTime,podSeconds=podTime,speedup=fullTime/podTime,referenceLinear=full.diagnostics(),reduced=reducer.diagnostics(),referenceAccepted=all(r["accepted"] for r in a),podAccepted=len(b)==time.steps and all(r["accepted"] for r in b),errors=errors,finalCartesian=a[-1],finalPOD=b[-1],limitations=["Single spatial refinement relative to 004 is not proof of grid convergence; no time-step convergence study.","Fixed polygonal transverse geometry, no wall-resolved y-plus qualification.","Full-order nonlinear assembly and graph correction remain."])
    (output/"comparison.json").write_text(json.dumps(report,indent=2))
    plots(a,b,errors,output)
    print("TRANSIENT_COMPARISON",json.dumps({k:v for k,v in report.items() if k!="errors"}),flush=True)
    return report

if __name__=="__main__":run()
