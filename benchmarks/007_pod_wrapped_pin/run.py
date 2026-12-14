"""007 — actual POD-Galerkin flow solves, not snapshot reconstruction.

Run after 004 has produced all three reference fields:
    python benchmarks/007_pod_wrapped_pin/run.py
Edit FRACTIONS and CASES below to change the study. No command-line parser.
The reference fields are used only to build the transverse bases and to
measure errors, never as initial solution guesses or online forcing.
"""
from pathlib import Path
from time import perf_counter
import json
import runpy
import resource
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numericalResearch.reduction.planeGalerkin import fitPlaneBasis,PlaneGalerkin
from numericalResearch.solvers import Boundary, Laminar, PrescribedSST, SST

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"004_heated_wrapped_pin"
FOUR=runpy.run_path(str(BASE/"run.py"))
SOURCE=BASE/"results"
OUTPUT=HERE/"results"
CASES=("laminar","prescribed_sst","k_omega_sst")
FRACTIONS=(.5,.25,.125,.0625,.03125)
REFERENCE_T=293.15
REF=json.loads((BASE/"resultsSummary.json").read_text())


def prepare():
    model,velocity,kField,omega0,physical=FOUR["prepare"]()
    m=model.mesh;n=m.metrics["sectionNodeCount"];nz=m.metrics["axialStations"]
    refs={c:np.load(SOURCE/c/"fields.npz") for c in CASES}
    for c,f in refs.items():
        if not np.array_equal(f["cells"],m.cells) or not np.allclose(f["points"],m.points,rtol=0,atol=2e-14):
            raise ValueError(f"{c}: reference mesh does not match the assembled mesh")
    tri=m.cells.reshape(-1,nz-1,6)[:,0,:3];p=m.points[:n,:2];a,b,c=p[tri].transpose(1,0,2)
    u=b-a;v=c-a;area=.5*(u[:,0]*v[:,1]-u[:,1]*v[:,0])
    weights=np.bincount(tri.ravel(),weights=np.repeat(area/3,3),minlength=n)
    weights/=weights.sum()
    wall=np.isin(np.arange(n),m.surface("pin","wire","duct").nodeIds)
    return model,velocity,kField,omega0,physical,refs,weights,wall


def fit(prepared,fraction,case,thermalFraction=None,turbulenceFraction=None):
    thermalFraction=fraction if thermalFraction is None else thermalFraction
    turbulenceFraction=fraction if turbulenceFraction is None else turbulenceFraction
    model,_,_,_,_,refs,w,wall=prepared
    n=len(w);nz=model.mesh.metrics["axialStations"]
    v=np.concatenate([f["velocity"].reshape(nz,n,3).transpose(0,2,1).reshape(nz,3*n) for f in refs.values()])
    p=np.concatenate([f["modifiedPressure"].reshape(nz,n)/model.material.density for f in refs.values()])
    t=np.concatenate([f["temperature"].reshape(nz,n)-REFERENCE_T for f in refs.values()])
    bases={"velocity":fitPlaneBasis(v,np.tile(w,3),fraction,np.tile(wall,3),np.r_[np.zeros(2*n),np.ones(n)]),
        "pressure":fitPlaneBasis(p,w,fraction,constant=np.ones(n)),
        "temperature":fitPlaneBasis(t,w,thermalFraction,constant=np.ones(n))}
    if case=="k_omega_sst":
        for key in ("k","omega"):
            x=np.concatenate([refs[c][key].reshape(nz,n) for c in CASES[1:]])
            bases[key]=fitPlaneBasis(x,w,turbulenceFraction,wall,np.ones(n))
    return PlaneGalerkin(nz,n,bases)


def compare(state,pressure,ref,w,nz):
    weights=np.ones(nz);weights[[0,-1]]=.5
    weight=weights[:,None]*w[None,:]
    def error(a,b):
        a=np.asarray(a).reshape(nz,len(w),-1);b=np.asarray(b).reshape(nz,len(w),-1)
        return float(np.sqrt(np.sum(weight[...,None]*(a-b)**2)/max(np.sum(weight[...,None]*b*b),1e-30)))
    row=dict(velocityRelativeL2=error(state.velocity,ref["velocity"]),
        pressureRelativeL2=error(pressure,ref["staticPressure"]),
        temperatureRiseRelativeL2=error(state.temperature-REFERENCE_T,ref["temperature"]-REFERENCE_T))
    u=state.velocity.reshape(nz,len(w),3)[-1];v=ref["velocity"].reshape(nz,len(w),3)[-1]
    row["outletVelocityRelativeL2"]=float(np.sqrt(np.sum(w[:,None]*(u-v)**2)/np.sum(w[:,None]*v*v)))
    return row


def memory():
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)/(1024**2 if sys.platform=="darwin" else 1024)


def run(case,fraction,prepared=None,*,thermalFraction=None,turbulenceFraction=None):
    thermalFraction=fraction if thermalFraction is None else thermalFraction
    turbulenceFraction=fraction if turbulenceFraction is None else turbulenceFraction
    if not 0<thermalFraction<=1 or not 0<turbulenceFraction<=1:raise ValueError('Invalid field-specific fraction')
    if case not in CASES or fraction not in FRACTIONS:raise ValueError("Unknown study case")
    prepared=prepare() if prepared is None else prepared
    model,velocity,kField,omega0,physical,refs,w,wall=prepared;mesh=model.mesh
    label=f"fraction{fraction:g}" if thermalFraction==fraction and turbulenceFraction==fraction else f"momentum{fraction:g}_thermal{thermalFraction:g}_turbulence{turbulenceFraction:g}"
    path=OUTPUT/case/label;path.mkdir(parents=True,exist_ok=True)
    kwargs={} if case=="laminar" else dict(k=kField,omega=omega0)
    bc={"inlet":Boundary.inlet(velocity,temperature=REFERENCE_T,**kwargs),
        "outlet":Boundary.outlet(0.),"pin":Boundary.noSlip(heatFlux=FOUR["PIN_HEAT_FLUX"]),
        "wire":Boundary.noSlip(),"duct":Boundary.noSlip()}
    if "crop" in mesh.surfaceNames:
        assert not len(mesh.surface("crop").facets);bc["crop"]=Boundary.noSlip()
    model.setBoundaries(bc)
    initial=dict(velocity=velocity,temperature=REFERENCE_T,k=kField,omega=omega0)
    closure={"laminar":Laminar,"prescribed_sst":PrescribedSST,"k_omega_sst":SST}[case]()
    start=perf_counter();reducer=fit(prepared,fraction,case,thermalFraction,turbulenceFraction);offline=perf_counter()-start
    start=perf_counter();solver=model.configureFlow(closure,FOUR["FLOW_SETTINGS"],initial=initial,linearReducer=reducer)
    setup=perf_counter()-start
    start=perf_counter();result=solver.steady(solver.initial(**initial),raiseOnFailure=False);elapsed=perf_counter()-start
    row,pressure=FOUR["summarize"](solver,result,physical,case,elapsed)
    state=result.state;n=len(w);nz=mesh.metrics["axialStations"]
    ref=next(x for x in REF["cases"] if x["case"]==case)
    d=reducer.diagnostics()
    row.update(fraction=fraction,thermalFraction=thermalFraction,turbulenceFraction=turbulenceFraction,offlineBasisSeconds=offline,setupSeconds=setup,peakMemoryMiB=memory(),
        **d,**compare(state,pressure,refs[case],w,nz))
    row["pressureDropRelativeError"]=abs(row["meanStaticPressureDropPa"]-ref["meanStaticPressureDropPa"])/abs(ref["meanStaticPressureDropPa"])
    row["bulkRiseRelativeError"]=abs(row["bulkRiseK"]-ref["bulkRiseK"])/abs(ref["bulkRiseK"])
    row["peakWallRiseRelativeError"]=abs(row["maxPinTemperatureK"]-ref["maxPinTemperatureK"])/abs(ref["maxPinTemperatureK"]-REFERENCE_T)
    row["minimumTemperatureK"]=float(state.temperature.min())
    row["accepted"]=bool(result.converged and np.isfinite(state.temperature).all() and state.temperature.min()>=REFERENCE_T-1e-6
        and row["massImbalanceFraction"]<1e-6 and abs(row["graphEnergyResidualW"])/row["heatInputW"]<1e-6
        and all(x["relativeProjectedResidual"]<1e-5 for x in d["linearSystems"].values()))
    row["accuracyTargetMet"]=bool(row["accepted"] and row["pressureDropRelativeError"]<=.02 and row["velocityRelativeL2"]<=.05
        and row["bulkRiseRelativeError"]<=.05 and row["peakWallRiseRelativeError"]<=.05 and row["temperatureRiseRelativeL2"]<=.05)
    (path/"summary.json").write_text(json.dumps(row,indent=2)+"\n")
    np.savez_compressed(path/"fields.npz",points=mesh.points,cells=mesh.cells,velocity=state.velocity,staticPressure=pressure,
        modifiedPressure=state.pressure,temperature=state.temperature,k=state.k,omega=state.omega,pinNodes=mesh.surface("pin").nodeIds)
    model.results.saveProgress(path)
    FOUR["plotResults"](mesh,state,pressure,case,path)
    print("POD_RESULT",json.dumps(row),flush=True)
    return row


def study():
    prepared=prepare();rows=[]
    for case in CASES:
        for frac in FRACTIONS:
            try:rows.append(run(case,frac,prepared))
            except Exception as exc:
                rows.append(dict(case=case,fraction=frac,accepted=False,failure=str(exc)))
                print("POD_FAILURE",case,frac,str(exc),flush=True)
    OUTPUT.mkdir(exist_ok=True);(OUTPUT/"comparison.json").write_text(json.dumps(rows,indent=2)+"\n")
    return rows

if __name__=="__main__":study()
