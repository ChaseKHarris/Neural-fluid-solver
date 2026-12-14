"""006 — steady developing flow in a helical tensor-product coordinate map.

Run directly: python benchmarks/006_coupled_plane_wrapped_pin/run.py
Same physical inputs, reference transverse mesh, closures and tolerances as
004. No fully-developed, periodic or marching assumption. Each station has
independent Cartesian velocity, pressure, thermal and SST nodal unknowns.
"""
from pathlib import Path
from time import perf_counter
import json
import runpy
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from numericalResearch import Model, Water
from numericalResearch.solvers import HelicalSection, HelicalPlaneSettings, Boundary, Laminar, PrescribedSST, SST, FlowSettings
from numericalResearch.diagnostics.progress import SolverProgress

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"004_heated_wrapped_pin"
OUTPUT=HERE/"results"
CASES=("laminar","prescribed_sst","k_omega_sst")
PLANES=(5,9,17,33,49,65,129,257)
PITCH=.0508
TARGETS=dict(pressureRelative=.02,outletVelocityRelative=.05,temperatureRiseRelative=.05,wallPeakRelative=.05)
BASELINE=json.loads((BASE/"resultsSummary.json").read_text())
FOUR=runpy.run_path(str(BASE/"run.py"))


def prepare():
    """Same reference mesh and physical inlet profile as the 3D run."""
    model,velocity,kField,omega0,physical=FOUR["prepare"]()
    section=HelicalSection.fromMesh(model.mesh)
    stored=json.loads((BASE/"referenceSection.json").read_text())
    assert np.allclose(section.points,stored["points"],rtol=0,atol=2e-14)
    assert np.array_equal(section.cells,stored["cells"])
    return model,section,velocity,kField,omega0,physical


def boundaries(mesh,velocity,kField,omega0,case):
    kwargs={} if case=="laminar" else dict(k=kField,omega=omega0)
    bc={"inlet":Boundary.inlet(velocity,temperature=FOUR["INLET_TEMPERATURE"],**kwargs),
        "outlet":Boundary.outlet(0.),"pin":Boundary.noSlip(heatFlux=FOUR["PIN_HEAT_FLUX"]),
        "wire":Boundary.noSlip(),"duct":Boundary.noSlip()}
    if "crop" in mesh.surfaceNames:
        assert not len(mesh.surface("crop").facets);bc["crop"]=Boundary.noSlip()
    return bc


def sectionMass(mesh,section,velocity,rho):
    x=section.points[section.cells];a=x[:,1]-x[:,0];b=x[:,2]-x[:,0]
    area=.5*(a[:,0]*b[:,1]-a[:,1]*b[:,0])
    v=velocity.reshape(-1,len(section.points),3)
    return rho*np.einsum("t,kt->k",area,v[:,:,2][:,section.cells].mean(axis=2))


def run(case,planes,prepared=None,output=OUTPUT):
    if case not in CASES or planes not in PLANES: raise ValueError("Invalid study case")
    ref,section,velocity,kField,omega0,physical=prepare() if prepared is None else prepared
    progress=SolverProgress(console=True,every=5)
    model=Model(ref.geometry,Water(),progress=progress)
    t=perf_counter()
    # A 49-plane candidate retains fine 65-grid spacing near the inlet
    # and the previously measured hot region (~38-41 mm). Other stations
    # retain the coarser 33-plane spacing. This is a targeted benchmark,
    # not a general-purpose a priori adaptation rule.
    fractions=tuple(sorted(set(range(0,65,2))|set(range(1,16,2))|set(range(41,56,2)))) if planes==49 else ()
    fractions=tuple(x/64 for x in fractions)
    mesh=model.generateMesh(HelicalPlaneSettings(section,planes,PITCH,stationFractions=fractions))
    meshTime=perf_counter()-t
    closure={"laminar":Laminar,"prescribed_sst":PrescribedSST,"k_omega_sst":SST}[case]()
    model.setBoundaries(boundaries(mesh,velocity,kField,omega0,case))
    initial=dict(velocity=velocity,temperature=FOUR["INLET_TEMPERATURE"],k=kField,omega=omega0)
    t=perf_counter()
    solver=model.configureFlow(closure,FOUR["FLOW_SETTINGS"],initial=initial)
    # Fix wall-distance discretization in this axial study. The same fine
    # chordal wall distances and omega BC as 004 are sampled at the nested
    # coarse planes, rather than recomputed from coarse visual chords.
    if case!="laminar":
        from numericalResearch.solvers.flowElements import FlowElements
        from numericalResearch.solvers.flowBoundary import FlowBoundaries
        fine=FlowElements(ref.mesh)
        bc=FlowBoundaries(fine,boundaries(ref.mesh,velocity,kField,omega0,case))
        d,w=bc.wallDistances(model.material.nu)
        from scipy.interpolate import interp1d
        n=len(section.points)
        zref=ref.mesh.points.reshape(65,n,3)[:,0,2]
        z=mesh.points.reshape(planes,n,3)[:,0,2]
        solver.distance=interp1d(zref,d.reshape(65,n),axis=0)(z).ravel()
        solver.wallOmega=interp1d(zref,w.reshape(65,n),axis=0)(z).ravel()
    assemblyTime=perf_counter()-t
    t=perf_counter()
    result=solver.steady(solver.initial(**initial),raiseOnFailure=False)
    elapsed=perf_counter()-t
    row,pressure=FOUR["summarize"](solver,result,physical,case,elapsed)
    state=result.state;n=len(section.points)
    mass=sectionMass(mesh,section,state.velocity,model.material.density)
    refmass=BASELINE["cases"][0]["massFlowKgS"]
    row.update(planes=planes,nodes=mesh.nodeCount,prisms=mesh.cellCount,transverseTriangles=len(section.cells),
        transverseNodes=n,nominalUnknowns=mesh.nodeCount*(7 if case=="k_omega_sst" else 5),
        axialStationsM=mesh.metrics['axialPlaneCoordinates'],axialDistribution='targeted' if planes==49 else 'uniform',
        mappedMinimumJacobian=solver.fe.minimumMappedDeterminant,visualChordalMinimumQuality=mesh.metrics["visualChordalQuality"],
        meshSeconds=meshTime,setupSeconds=assemblyTime,sectionMassKgS=mass.tolist(),
        maxSectionMassError=float(np.max(np.abs(mass-refmass))/refmass),
        reductionVs65=65/planes,peakMemoryMiB=peakMemory())
    refRow=next(r for r in BASELINE["cases"] if r["case"]==case)
    row["vs3D"]={key:float((row[key]-refRow[key])/max(abs(refRow[key]),1e-30)) for key in ("meanStaticPressureDropPa","bulkRiseK","maxSpeed","maxCrossflow","divergenceRMS")}
    row["vs3D"]["peakTemperatureRise"]=float((row["maxPinTemperatureK"]-refRow["maxPinTemperatureK"])/(refRow["maxPinTemperatureK"]-FOUR["INLET_TEMPERATURE"]))
    row["accepted"]=bool(row["converged"] and np.isfinite(state.temperature).all() and state.temperature.min()>=FOUR["INLET_TEMPERATURE"]-1e-6 and row["massImbalanceFraction"]<1e-6 and row["mappedMinimumJacobian"]>0 and row["maxPinTemperatureK"]<FOUR["INLET_TEMPERATURE"]+200)
    path=Path(output)/case/f"planes{planes}";path.mkdir(parents=True,exist_ok=True)
    (path/"summary.json").write_text(json.dumps(row,indent=2)+"\n")
    np.savez_compressed(path/"fields.npz",points=mesh.points,cells=mesh.cells,velocity=state.velocity,pressure=pressure,
        temperature=state.temperature,k=state.k,omega=state.omega,pinNodes=mesh.surface("pin").nodeIds,referencePoints=section.points,referenceCells=section.cells,referenceEdges=section.edges,referenceTags=section.tags)
    model.results.saveProgress(path)
    FOUR["plotResults"](mesh,state,pressure,case,path)
    print("PLANE_RESULT",json.dumps(row),flush=True)
    return row


def peakMemory():
    import resource,sys
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)/(1024**2 if sys.platform=="darwin" else 1024)


def compareFields(path,refPath):
    """Compare fields at identical q,z, interpolating only the axial basis."""
    from scipy.interpolate import interp1d
    f=np.load(path);r=np.load(refPath)
    n=len(f["referencePoints"]);a=len(f["points"])//n;b=len(r["points"])//n
    z=f["points"].reshape(a,n,3)[:,0,2];zr=r["points"].reshape(b,n,3)[:,0,2]
    p=f["referencePoints"];t=f["referenceCells"];x=p[t];u=x[:,1]-x[:,0];v=x[:,2]-x[:,0]
    area=.5*(u[:,0]*v[:,1]-u[:,1]*v[:,0]);mass=np.bincount(t.ravel(),weights=np.repeat(area/3,3),minlength=n)
    dz=np.diff(zr);wz=.5*(np.r_[0.,dz]+np.r_[dz,0.])
    def norm(x,w):
        return float(np.sqrt(np.sum(w*x*x)))
    weights=wz[:,None]*mass[None,:]
    out={}
    for key in ("velocity","pressure","temperature"):
        value=f[key].reshape(a,n,-1);truth=r[key].reshape(b,n,-1)
        value=interp1d(z,value,axis=0)(zr)
        if key=="temperature":value=value-293.15;truth=truth-293.15
        out[key+"RelativeL2"]=norm(value-truth,weights[...,None])/max(norm(truth,weights[...,None]),1e-30)
        if key=="velocity":
            out["outletVelocityRelative"]=norm(value[-1]-truth[-1],mass[:,None])/max(norm(truth[-1],mass[:,None]),1e-30)
    return out


def runStudy():
    prepared=prepare();rows=[]
    for case in CASES:
        for n in PLANES:
            try: rows.append(run(case,n,prepared))
            except Exception as exc:
                print("PLANE_FAILURE",case,n,str(exc),flush=True)
                rows.append(dict(case=case,planes=n,accepted=False,failure=str(exc)))
    for case in CASES:
        ref=next((r for r in reversed(rows) if r["case"]==case and r.get("accepted")),None)
        if not ref: continue
        for row in rows:
            if row["case"]!=case or not row.get("accepted"):continue
            n=row["planes"];row["referencePlanes"]=ref["planes"]
            row["vsFinestMapped"]=compareFields(OUTPUT/case/f"planes{n}"/"fields.npz",OUTPUT/case/f"planes{ref['planes']}"/"fields.npz")
            row["vsFinestMapped"].update(pressureRelative=abs(row["meanStaticPressureDropPa"]-ref["meanStaticPressureDropPa"])/abs(ref["meanStaticPressureDropPa"]),
                temperatureRiseRelative=abs(row["bulkRiseK"]-ref["bulkRiseK"])/abs(ref["bulkRiseK"]),
                wallPeakRelative=abs(row["maxPinTemperatureK"]-ref["maxPinTemperatureK"])/abs(ref["maxPinTemperatureK"]-293.15))
            row["axialTargetMet"]=bool(n!=ref["planes"] and all(row["vsFinestMapped"][k]<=v for k,v in TARGETS.items()))
    OUTPUT.mkdir(exist_ok=True);(OUTPUT/"comparison.json").write_text(json.dumps(rows,indent=2)+"\n")
    return rows


if __name__=="__main__":runStudy()
