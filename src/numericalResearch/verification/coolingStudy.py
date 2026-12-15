"""Steady mesh qualification, solver sensitivity, then transient reference.

The study never chooses a mesh by cell count alone. Only two successive
passing refinement comparisons qualify a candidate, and transient execution
is blocked if the mesh or numerical acceptance gates fail.
"""
from dataclasses import dataclass, replace, asdict
from pathlib import Path
from time import perf_counter
import json
import gc
import numpy as np
from numericalResearch import Model, Water
from numericalResearch.geometry.domainProfiles import bundleProfile
from numericalResearch.meshing import qualityDiagnostics
from numericalResearch.execution import ExecutionSettings
from numericalResearch.solvers import (Boundary, SST, FlowSettings, ConservationSettings,
    AndersonSettings, InexactLinearSettings, TemporalPredictorSettings, TurbulenceIterationSettings,
    ReuseSettings, ReusedLinearSystems, SchurSettings, StepRetrySettings, solveAcceptedStep)
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.diagnostics.cooling import coolingDiagnostics, compareCooling
from numericalResearch.diagnostics.coolingPlots import (plotVelocityProfiles,plotWallMaps,
    plotMeshSections,plotMeshConvergence,animateFrames)
from .coolingCase import meshCandidates
from numericalResearch.meshing.gapResolution import gapAudit
from numericalResearch.meshing.gapPlots import plotGapPlanes,plotPoorCells,plotGapCounts
from .meshReview import publishReview


@dataclass(frozen=True)
class ReferenceSettings:
    dt: float | None=None  # optional upper bound, not a replacement for shedding resolution
    strouhal: float=.2
    samplesPerShedding: int=50
    plotSamplesPerShedding: int=8
    initializeFromSteady: bool=True
    flowThroughTimes: float=2.
    minQuality: float=.30
    maxWallResidual: float=75e-6
    minimumComparisons: int=2
    maxLevels: int=4
    runTransient: bool=False
    compareSolvers: bool=True
    solverComparisonSteps: int=2

    def __post_init__(self):
        if (self.dt is not None and (not np.isfinite(self.dt) or self.dt<=0)) or self.flowThroughTimes<1 or self.minimumComparisons<2 or self.maxLevels<3:
            raise ValueError("Invalid reference verification settings")
        if not 0<self.minQuality<1 or self.maxWallResidual<=0 or self.solverComparisonSteps<1:
            raise ValueError("Invalid mesh/solver controls")
        if not np.isfinite(self.strouhal) or self.strouhal<=0 or self.samplesPerShedding<10 or not 1<=self.plotSamplesPerShedding<=self.samplesPerShedding:
            raise ValueError('Invalid shedding time-resolution settings')


def sheddingEstimate(case,settings,steadyRow=None):
    """Conservative planning estimate; not a predicted shedding frequency."""
    near=max((x.get("maxWireNormalSpeed",0.) for x in (steadyRow or {}).get("nearWire",{}).values()),default=0.)
    speed=max(case.meanSpeed,near)*(1+case.inletPulse)
    frequency=settings.strouhal*speed/case.wireDiameter
    limit=1/(frequency*settings.samplesPerShedding)
    if settings.dt is not None:limit=min(limit,settings.dt)
    duration=settings.flowThroughTimes*case.length/case.meanSpeed
    steps=int(np.ceil(duration/limit))
    dt=duration/steps
    return dict(strouhal=settings.strouhal,nominalFrequencyHz=settings.strouhal*case.meanSpeed/case.wireDiameter,
                steadyMaxWireNormalSpeed=near,characteristicSpeed=speed,estimatedFrequencyHz=frequency,
                periodSeconds=1/frequency,maximumDt=limit,dt=dt,steps=steps,durationSeconds=duration,
                samplesPerCycle=1/(frequency*dt),plotEvery=max(1,int(np.floor(1/(frequency*dt*settings.plotSamplesPerShedding)))))


STEADY=FlowSettings(tolerance=2e-3,maxIterations=160,relaxation=.55,
    stabilization=.5,linearTolerance=1e-8,skewConvection=True,gradDiv=.15,
    pseudoIterations=16,pseudoTimeStep=.001,pseudoGrowth=1.5,
    adaptiveRelaxation=True,thermalScheme="conservativeGraph",
    conservation=ConservationSettings(massImbalanceTolerance=1e-6),
    anderson=AndersonSettings(enabled=True,depth=4))
TRANSIENT=replace(STEADY,maxIterations=100,relaxation=.85,pseudoIterations=0,
    inexactLinear=InexactLinearSettings(enabled=True,maximumTolerance=1e-4),
    temporalPredictor=TemporalPredictorSettings(enabled=True,positivityPreserving=True),
    turbulenceIteration=TurbulenceIterationSettings(enabled=True,maxInnerIterations=10,
        tolerance=5e-4,relaxation=.85,anderson=AndersonSettings(enabled=True,depth=4)))
LINEAR=ReuseSettings(method="schur-gmres",restart=50,maxCycles=12,
    schur=SchurSettings(pressureMethod="ilu"),console=False)
FIELD_NAMES=("velocity","pressure","temperature","k","omega")


def writeJson(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(value,indent=2,allow_nan=False))
    tmp.replace(path)


def saveState(path,state):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp,**{k:getattr(state,k) for k in FIELD_NAMES},
                       time=state.time,meshId=state.meshId)
    tmp.replace(path)


def saveMesh(path,mesh):
    np.savez_compressed(path,points=mesh.points,cells=mesh.cells,
                        **{f"surface_{n}":mesh.surface(n).facets for n in mesh.surfaceNames})


def makeModel(case,meshing,execution,settings,linear,*,transient=False):
    geometry,pins,wires,descriptions=case.geometry()
    profile=bundleProfile(geometry)
    model=Model(geometry,Water(),progress=SolverProgress(console=False,every=20))
    mesh=model.generateMesh(meshing)
    quality=qualityDiagnostics(mesh)
    if mesh.faceTopology().componentCount!=1 or np.any(quality["minimumDeterminant"]<=0):
        raise RuntimeError("Disconnected or inverted mesh")
    if not np.isclose(mesh.points[:,2].max()-mesh.points[:,2].min(),case.length):
        raise RuntimeError("Mesh does not cover the requested physical span")
    if any(not len(mesh.surface(p.name).facets) for p in (*pins,*wires)):
        raise RuntimeError("Missing named physical wall")
    # Compute physical inlet area and exact linear FE flow normalization.
    face=np.asarray([np.unique(a) for a in mesh.surface("inlet").facets])
    p=mesh.points[face]
    area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
    n=int(mesh.metrics["sectionNodeCount"])
    walls=mesh.surface("duct",*(p.name for p in pins),*(w.name for w in wires)).nodeIds
    xyScale=max(np.max(np.abs(mesh.points[:,0])),1e-12)
    def shape(xyz):
        d,_=profile.clearance(np.asarray(xyz,float))
        return np.clip(d/case.inletRamp,0.,1.)*(1+case.inletSkew*xyz[:,0]/xyScale)
    raw=shape(mesh.points[:n]); raw[np.isin(np.arange(n),walls)]=0.
    sectionArea=float(area.sum()); integral=float(np.dot(area,raw[face].mean(axis=1)))
    factor=case.meanSpeed*sectionArea/integral
    period=case.length/case.meanSpeed
    def velocity(xyz,t):
        speed=factor*shape(xyz)*(1+case.inletPulse*np.sin(2*np.pi*t/period) if transient else 1.)
        return np.column_stack((np.zeros(len(speed)),np.zeros(len(speed)),speed))
    perimeter=0.
    for name in ("duct",*(p.name for p in pins),*(w.name for w in wires)):
        for a in mesh.surface(name).facets:
            ids=np.unique(a[mesh.points[a,2]==0.])
            if len(ids)==2: perimeter+=np.linalg.norm(mesh.points[ids[1]]-mesh.points[ids[0]])
    dh=4*sectionArea/perimeter
    k0,omega0=SST.inlet(case.meanSpeed,case.inletIntensity,.07*dh)
    def kField(xyz,t):
        d,_=profile.clearance(np.asarray(xyz,float))
        return k0*np.clip(d/case.inletRamp,0.,1.)**2
    bc={"inlet":Boundary.inlet(velocity,temperature=case.inletTemperature,k=kField,omega=omega0),
        "outlet":Boundary.outlet(0.),"duct":Boundary.noSlip(),
        **{p.name:Boundary.noSlip(heatFlux=case.heatFlux) for p in pins},
        **{w.name:Boundary.noSlip() for w in wires}}
    if "crop" in mesh.surfaceNames:
        if len(mesh.surface("crop").facets): raise RuntimeError("Unexpected crop surface")
        bc["crop"]=Boundary.noSlip()
    model.setBoundaries(bc)
    initial=dict(velocity=velocity,temperature=case.inletTemperature,k=kField,omega=omega0)
    solver=model.configureFlow(SST(),settings,initial=initial,execution=execution)
    solver.linearReducer=ReusedLinearSystems(linear,velocityUnknowns=solver.fe.dim*solver.fe.n)
    meta=dict(nodes=mesh.nodeCount,cells=mesh.cellCount,
        minQuality=float(quality["quality"].min()),qualityP01=float(np.quantile(quality["quality"],.01)),
        minimumJacobian=float(quality["minimumDeterminant"].min()),
        wallResidual=float(mesh.metrics["wallCentroidResidualMax"]),
        axialStations=int(mesh.metrics["axialStations"]),sectionNodes=n,
        fingerprint=mesh.fingerprint(),hydraulicDiameter=dh,
        reynolds=case.meanSpeed*dh/model.material.nu,sectionArea=sectionArea,
        volume=float(mesh.metrics["volume"]),boundaryLayerQualified=False,
        targetedMesh=bool(mesh.metrics.get("targetedMesh",False)),
        qualityTargetMet=bool(mesh.metrics.get("qualityTargetMet",False)),
        geometryRefinement=mesh.metrics.get('geometryRefinement','independent geometry sweep'),
        projectedArcMidpoints=mesh.metrics.get('projectedArcMidpoints',0),
        arcProjectionBlends=mesh.metrics.get('arcProjectionBlends',[]))
    return model,solver,initial,descriptions,meta


def assess(case,pins,solver,result,elapsed):
    row=coolingDiagnostics(solver,result,pins,pitch=case.pitch,length=case.length,
        heatFlux=case.heatFlux,referenceTemperature=case.inletTemperature)
    row["elapsedSeconds"]=float(elapsed)
    return row


def qualifies(errors):
    limits=dict(pressureDropPa=.02,massFlowKgS=.02,bulkRiseK=.02,peakWallRiseK=.05,
                crossflowRMS=.10,axialVorticityRMS=.10,localWallL2=.10,nearWire=.10)
    return errors["wallCoverage"]>=.99 and all(errors[k]<=v for k,v in limits.items())


def chooseMesh(rows,minimumComparisons=2):
    """Require successive passing refinements and choose their finest comparator.

    Conservative choice: use the finest verified member of the first passing
    sequence rather than the cheapest candidate of that sequence.
    """
    streak=0; previous=None
    for row in rows:
        if not row.get("accepted",False):
            previous=None;streak=0;continue
        if previous is not None:
            if row["mesh"]["cells"]<=previous["mesh"]["cells"]:
                streak=0
            else:
                row["changeFromPrevious"]=compareCooling(previous,row)
                streak=streak+1 if qualifies(row["changeFromPrevious"]) else 0
                if streak>=minimumComparisons:return row["level"]
        previous=row
    return None


def linearCandidates():
    return {
        "schurILU50": LINEAR,
        "schurILU100": replace(LINEAR,restart=100,maxCycles=6),
        "schurAMG100": replace(LINEAR,restart=100,maxCycles=6,
                              schur=SchurSettings(pressureMethod="amg")),
        "schurBiCGSTAB": replace(LINEAR,method="schur-bicgstab",
                                schur=SchurSettings(pressureMethod="amg",
                                    velocityDropTolerance=3e-3,velocityFillFactor=5.)),
    }


def fieldErrors(a,b,referenceTemperature):
    answer={}
    for key in FIELD_NAMES:
        x=getattr(a,key); y=getattr(b,key)
        ref=referenceTemperature if key=="temperature" else 0.
        answer[key]=float(np.linalg.norm(x-y)/max(np.linalg.norm(y-ref),1e-30))
    return answer


def trajectory(case,solver,pins,state,dt,steps,folder,*,save=True,plotEvery=0,steadyRow=None):
    folder.mkdir(parents=True,exist_ok=True)
    history=[];previous=None
    velocityLimits=wallLimits=None
    if save:saveState(folder/"step000000.npz",state)
    if plotEvery:
        velocityFolder=folder/"velocityProfiles";wallFolder=folder/"wallMaps"
        velocityFolder.mkdir(exist_ok=True);wallFolder.mkdir(exist_ok=True)
        velocityLimits=plotVelocityProfiles(solver.fe.mesh,state,velocityFolder/"step000000.png")
        if steadyRow is not None:
            wallLimits=plotWallMaps(steadyRow,wallFolder/"step000000.png")
    for i in range(1,steps+1):
        res,row=solveAcceptedStep(solver,state,dt,previous,
            lambda result,elapsed:assess(case,pins,solver,result,elapsed),
            StepRetrySettings(enabled=True))
        row.update(step=i,time=res.state.time)
        history.append(row);writeJson(folder/"history.json",history)
        writeJson(folder/"linearDiagnostics.json",solver.linearReducer.diagnostics())
        solver.progress.save(folder/f"progress{i:06d}.csv")
        solver.progress.events.clear()
        print("COOLING_STEP",i,row["accepted"],row["elapsedSeconds"],row["peakWallRiseK"],flush=True)
        if not row["accepted"]:
            if save:saveState(folder/"failedStep.npz",res.state)
            raise RuntimeError(f"Physical step {i} not accepted")
        previous,state=state,res.state
        if save:saveState(folder/f"step{i:06d}.npz",state)
        if plotEvery and (i%plotEvery==0 or i==steps):
            plotVelocityProfiles(solver.fe.mesh,state,velocityFolder/f"step{i:06d}.png",limits=velocityLimits)
            wallLimits=plotWallMaps(row,wallFolder/f"step{i:06d}.png",limits=wallLimits)
    if plotEvery:
        animateFrames(velocityFolder,folder/"velocityProfiles.gif")
        animateFrames(wallFolder,folder/"wallMaps.gif")
    return state,history


def run(case,output,settings=ReferenceSettings(),execution=ExecutionSettings(),*,candidates=None):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if (output/"study.json").exists():
        raise RuntimeError("Choose a new output directory; existing verification must not be overwritten")
    levels=tuple(meshCandidates(case) if candidates is None else candidates)[:settings.maxLevels]
    report=dict(case=asdict(case),settings=asdict(settings),execution=asdict(execution),
                steady=[],selected=None,linearComparison={},transient=None,
                steadyFlow=asdict(STEADY),nominalTimeResolution=sheddingEstimate(case,settings))
    def persist():writeJson(output/"study.json",report)
    persist()
    with execution.activate():
        # Reuse the already verified coupled Schur-GMRES reference for mesh
        # qualification. Do not change numerical method between mesh levels.
        for name,meshing in levels:
            folder=output/name;folder.mkdir(exist_ok=True)
            row=dict(level=name,meshSettings=asdict(meshing),accepted=False)
            start=perf_counter()
            try:
                model,solver,initial,pins,meta=makeModel(case,meshing,execution,STEADY,LINEAR)
                row["mesh"]=meta
                if (not meta["qualityTargetMet"] if meta["targetedMesh"] else meta["minQuality"]<settings.minQuality) or meta["wallResidual"]>settings.maxWallResidual:
                    raise RuntimeError("Mesh quality or wall-geometry gate failed")
                print("COOLING_MESH_BUILT",name,meta,flush=True)
                target=getattr(meshing,"gapTarget",None) or getattr(meshing,"minimumGapCells",4)
                row["meshResolution"]=gapAudit(model.mesh,case.geometry()[0],target)
                plotGapPlanes(model.mesh,row["meshResolution"],folder/"gapPlanes.png")
                row["qualityPlot"]=plotPoorCells(model.mesh,folder/"poorCells3D.png")
                plotGapCounts(row["meshResolution"],folder/"gapCounts.png")
                print("GAP_RESOLUTION",name,row["meshResolution"]["targetsMet"],row["meshResolution"]["probeCount"],row["meshResolution"]["minimumIntervals"],flush=True)
                saveMesh(folder/"mesh.npz",model.mesh)
                plotMeshSections(model.mesh,folder/"meshSections.png")
                t=perf_counter();res=solver.steady(solver.initial(**initial),raiseOnFailure=False)
                row.update(assess(case,pins,solver,res,perf_counter()-t))
                row["linear"]=solver.linearReducer.diagnostics()
                solver.progress.save(folder/"progress.csv")
                saveState(folder/"steady.npz",res.state)
                plotVelocityProfiles(model.mesh,res.state,folder/"velocityProfiles.png")
                plotWallMaps(row,folder/"wallMaps.png")
                solver.linearReducer.clear()
            except (RuntimeError,ValueError,MemoryError,ImportError) as exc:
                row["error"]=str(exc)
                row["accepted"]=False
            finally:
                row["totalSeconds"]=perf_counter()-start
                report["steady"].append(row)
                selected=chooseMesh(report["steady"],settings.minimumComparisons)
                report["selected"]=selected
                persist()
                plotMeshConvergence(report["steady"],output/"meshConvergence.png")
                publishReview(output,output/"review")
                print("COOLING_MESH",name,row.get("mesh"),row["accepted"],row.get("error"),
                      row.get("changeFromPrevious"),flush=True)
                print("COOLING_RESULT",name,json.dumps({k:row.get(k) for k in ("accepted","pressureDropPa","bulkRiseK","peakWallRiseK","minimumTemperatureK","crossflowRMS","axialVorticityRMS","massImbalanceFraction","energyImbalanceFraction","elapsedSeconds")}),flush=True)
                # Drop all large FE objects before preparing the next mesh.
                model=solver=res=initial=pins=None
                gc.collect()
            if selected is not None:break
        if report["selected"] is None:
            report["status"]="mesh qualification incomplete; transient blocked"
            persist();publishReview(output,output/"review")
            return report
        if not settings.runTransient:
            report["status"]="steady mesh qualified; transient disabled"
            persist();publishReview(output,output/"review");return report
        # Separate transient workflow also accepts this just-completed study.
        report["status"]="steady mesh qualified; ready for transient"
        persist()
    return runTransientReference(case,output,output/"transientReference",settings,execution,candidates=levels)


def runTransientReference(case,steadyOutput,output,settings=ReferenceSettings(),execution=ExecutionSettings(),*,candidates=None):
    """Use an already qualified steady archive; do not rerun mesh convergence."""
    steadyOutput=Path(steadyOutput);output=Path(output)
    source=json.loads((steadyOutput/"study.json").read_text())
    normalized=lambda value:json.loads(json.dumps(value))
    if source["case"]!=normalized(asdict(case)) or source.get("steadyFlow")!=normalized(asdict(STEADY)):
        raise ValueError("Steady reference physical/solver settings do not match")
    selected=source.get("selected")
    rows=[r for r in source["steady"] if r["level"]==selected and r.get("accepted")]
    if len(rows)!=1 or chooseMesh(source["steady"],source["settings"]["minimumComparisons"])!=selected:
        raise RuntimeError("No qualified steady mesh; transient blocked")
    steadyRow=rows[0]
    levels=tuple(meshCandidates(case) if candidates is None else candidates)
    if selected not in dict(levels) or normalized(asdict(dict(levels)[selected]))!=steadyRow["meshSettings"]:
        raise ValueError("Selected mesh settings changed")
    output.mkdir(parents=True,exist_ok=True)
    if (output/"study.json").exists():
        raise RuntimeError("Choose a new transient output directory")
    timing=sheddingEstimate(case,settings,steadyRow)
    dt=timing["dt"]
    report=dict(case=normalized(asdict(case)),settings=asdict(settings),steadySource=str(steadyOutput.resolve()),
                selected=selected,steadyMesh=steadyRow["mesh"],timeResolution=timing,
                initialization="steady" if settings.initializeFromSteady else "prescribed",
                linearComparison={},transient=None)
    def persist():writeJson(output/"study.json",report)
    persist()
    print("SHEDDING_TIMESTEP",timing,flush=True)
    with execution.activate():
        name=selected; meshing=dict(levels)[name]
        # Rebuild only the selected mesh and validate identity before importing
        # the accepted steady state. Each acceleration trial uses this state.
        from numericalResearch.solvers import FlowState
        with np.load(steadyOutput/name/"steady.npz") as d:
            state=FlowState(**{k:d[k] for k in FIELD_NAMES},time=float(d["time"]),meshId=str(d["meshId"]))
        reference=None;referenceRows=None;best=None
        variants=linearCandidates() if settings.compareSolvers else {"schurILU50":LINEAR}
        for label,linear in variants.items():
            model=solver=None
            try:
                model,solver,initial,pins,meta=makeModel(case,meshing,execution,TRANSIENT,linear,transient=True)
                if state.meshId!=solver.meshId:raise RuntimeError("Selected mesh fingerprint changed")
                startState=state if settings.initializeFromSteady else solver.initial(**initial)
                t=perf_counter()
                end,rows=trajectory(case,solver,pins,startState,dt,settings.solverComparisonSteps,
                                    output/"solverComparison"/label,save=False)
                seconds=perf_counter()-t
                if reference is None:
                    if label!="schurILU50":raise RuntimeError("Baseline comparison unavailable")
                    reference,referenceRows=end,rows
                errors=fieldErrors(end,reference,case.inletTemperature)
                matched=all(v<.02 for v in errors.values()) and all(
                    qualifies(compareCooling(a,b)) for a,b in zip(rows,referenceRows))
                report["linearComparison"][label]=dict(accepted=matched,elapsedSeconds=seconds,
                    errors=errors,linear=solver.linearReducer.diagnostics())
                if matched and (best is None or seconds<best[0]):best=(seconds,label)
            except (RuntimeError,ValueError,MemoryError,ImportError) as exc:
                report["linearComparison"][label]=dict(accepted=False,error=str(exc))
            finally:
                if solver is not None:solver.linearReducer.clear()
                model=solver=None;gc.collect();persist()
        if best is None:
            report["status"]="no verified linear configuration; transient blocked";persist();return report
        report["selectedLinear"]=best[1];persist()
        model,solver,initial,pins,meta=makeModel(case,meshing,execution,TRANSIENT,variants[best[1]],transient=True)
        if state.meshId!=solver.meshId:raise RuntimeError("Selected mesh fingerprint changed")
        steps=timing["steps"]
        startState=state if settings.initializeFromSteady else solver.initial(**initial)
        end,rows=trajectory(case,solver,pins,startState,dt,steps,output/"transient",
                            plotEvery=timing["plotEvery"],steadyRow=steadyRow if settings.initializeFromSteady else None)
        report["transient"]=dict(steps=steps,finalTime=end.time,
            elapsedSeconds=sum(x["elapsedSeconds"] for x in rows),accepted=all(x["accepted"] for x in rows))
        report["status"]="completed";persist()
    return report
