"""004/005: three steady incompressible heated single-helix comparisons.

Run this file directly with Python. Settings are SI; no command-line parser.
All cases use the same compact, fully 3D mesh and asymmetric inlet.
The prescribed-SST case uses frozen k/omega and is not standard transported SST.
"""
from pathlib import Path
from time import perf_counter
from dataclasses import asdict
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from numericalResearch import Model, Water
from numericalResearch.geometry import FluidDomain, StructuralDomain, Cylinder, HelicalWire
from numericalResearch.geometry.domainProfiles import bundleProfile
from numericalResearch.meshing import SingleHelixMeshSettings, qualityDiagnostics
from numericalResearch.solvers import Boundary, Laminar, PrescribedSST, SST, FlowSettings
from numericalResearch.diagnostics.progress import SolverProgress

HERE=Path(__file__).resolve().parent
CASES=("laminar","prescribed_sst","k_omega_sst")
OUTPUT=HERE/"results"
PIN_DIAMETER=.00762
WIRE_DIAMETER=.0015
WIRE_OVERLAP=.0001
WIRE_FILL=.7
PITCH=.0508
TIP_CLEARANCE=.0004
DUCT_RADIUS=PIN_DIAMETER/2+WIRE_DIAMETER-WIRE_OVERLAP+TIP_CLEARANCE
MEAN_SPEED=.8
INLET_SKEW=.5
INLET_RAMP=.00020
INLET_TEMPERATURE=293.15
PIN_HEAT_FLUX=50_000.
INTENSITY=.05
LENGTH_SCALE_FRACTION=.07
MESH_SETTINGS=SingleHelixMeshSettings()
FLOW_SETTINGS=FlowSettings(tolerance=2e-3,maxIterations=100,relaxation=.55,
    stabilization=.5,linearTolerance=1e-8,skewConvection=True,gradDiv=.15,
    pseudoIterations=16,pseudoTimeStep=.001,pseudoGrowth=1.5,
    adaptiveRelaxation=True,thermalScheme='conservativeGraph')


def geometry():
    pin=StructuralDomain("pin",Cylinder(PIN_DIAMETER/2),PITCH)
    wire=StructuralDomain("wire",HelicalWire(PIN_DIAMETER/2+WIRE_DIAMETER/2-WIRE_OVERLAP,
        WIRE_DIAMETER,PITCH,pinRadius=PIN_DIAMETER/2,junctionFill=WIRE_FILL),PITCH)
    duct=FluidDomain("duct",Cylinder(DUCT_RADIUS),PITCH)
    return duct-(pin+wire)


def prepare(meshSettings=MESH_SETTINGS,progress=None):
    g=geometry(); profile=bundleProfile(g)
    model=Model(g,Water(),progress=progress if progress is not None else SolverProgress(console=True,every=5))
    mesh=model.generateMesh(meshSettings)
    q=qualityDiagnostics(mesh)
    assert q["quality"].min()>.3 and q["minimumDeterminant"].min()>0
    assert np.isclose(mesh.points[:,2].max(),PITCH)
    assert mesh.faceTopology().componentCount==1
    info={k:mesh.metrics[k] for k in ("nodes","prisms","axialStations","minimumPrismQuality",
        "qualityP01","minimumJacobian","wallCentroidResidualMax","triangleMinimum",
        "selectedSize","selectedRadialOffset","selectedGapRatio","protectedOffsetSites",
        "offsetDistanceMin","offsetDistanceMedian","offsetDistanceMax") if k in mesh.metrics}
    info["fingerprint"]=mesh.fingerprint()
    print("MESH_RESULT",json.dumps(info),flush=True)
    n=mesh.metrics["sectionNodeCount"]; slabs=mesh.metrics["axialStations"]-1
    tri=mesh.cells.reshape(-1,slabs,6)[:,0,:3]
    p=mesh.points[:n,:2]; xyz=mesh.points
    x=p[tri]; a=x[:,1]-x[:,0]; b=x[:,2]-x[:,0]; area=(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2
    sectionArea=float(area.sum())
    perimeter=0.
    for patch in ("pin","wire","duct"):
        f=mesh.surface(patch).facets
        e=f[np.all(xyz[f[:,:2],2]==0.,axis=1),:2]
        # Surface quads may have arbitrary ordering; count bottom edges by
        # selecting nodes from each face rather than assuming face ordering.
        e=[]
        for face in f[np.count_nonzero(xyz[f,2]==0.,axis=1)==2]:
            e.append(face[xyz[face,2]==0.])
        if e:
            v=xyz[np.asarray(e)]; perimeter+=float(np.linalg.norm(v[:,1]-v[:,0],axis=1).sum())
    dh=4*sectionArea/perimeter
    wallIds=mesh.surface("pin","wire","duct").nodeIds
    wallMask=np.isin(np.arange(n),wallIds)
    def shape(xyz):
        d,_=profile.clearance(np.asarray(xyz,float))
        taper=np.clip(d/INLET_RAMP,0.,1.)
        skew=1.+INLET_SKEW*xyz[:,0]/DUCT_RADIUS
        return taper*skew
    raw=shape(xyz[:n]); raw[wallMask]=0.
    factor=MEAN_SPEED*sectionArea/np.sum(area*raw[tri].mean(axis=1))
    def velocity(xyz,time):
        w=factor*shape(xyz)
        return np.column_stack((np.zeros(len(w)),np.zeros(len(w)),w))
    # Same inlet turbulence scales for the two SST-viscosity calculations.
    k0,omega0=SST.inlet(MEAN_SPEED,INTENSITY,LENGTH_SCALE_FRACTION*dh)
    def kField(xyz,time):
        d,_=profile.clearance(np.asarray(xyz,float))
        return k0*np.clip(d/INLET_RAMP,0.,1.)**2
    physical=dict(sectionArea=sectionArea,hydraulicDiameter=dh,
        reynolds=MEAN_SPEED*dh/model.material.nu,
        prescribedMeanSpeed=MEAN_SPEED,velocityScale=float(factor),
        inletK=k0,inletOmega=omega0,turbulenceIntensity=INTENSITY)
    print("CASE_INPUT",json.dumps(physical),flush=True)
    return model,velocity,kField,omega0,physical


def faceStats(solver,result,patch,temperature,pressure):
    """Integrate the actual FE face quadrature; signed flux outward."""
    fe=solver.fe; state=result.state; rho=solver.liquid.density
    ids=fe.topology.faceIds(fe.mesh.surface(patch).facets,boundaryOnly=True)
    area=flow=heat=pt=0.
    for face in ids:
        for v,N,xyz,A in fe.faceRule(face):
            da=np.linalg.norm(A); U=N@state.velocity[v]; T=N@temperature[v]
            flux=float(U@A)
            area+=da; flow+=flux; heat+=flux*T; pt+=da*(N@pressure[v])
    return dict(area=float(area),flow=float(flow),
        bulkTemperature=float(heat/flow) if abs(flow)>1e-20 else None,
        meanPressure=float(pt/area),temperatureFlux=float(heat))


def summarize(solver,result,physical,case,elapsed):
    s=result.state; mesh=solver.fe.mesh
    pressure=s.pressure if case=="laminar" else s.pressure-2*solver.liquid.density*s.k/3
    inlet=faceStats(solver,result,"inlet",s.temperature,pressure)
    outlet=faceStats(solver,result,"outlet",s.temperature,pressure)
    pin=faceStats(solver,result,"pin",s.temperature,pressure)
    heat=PIN_HEAT_FLUX*pin["area"]
    rho=solver.liquid.density; cp=solver.liquid.specificHeat
    # Reference-relative advective thermal flux avoids mass-imbalance times
    # the absolute temperature contaminating the heat-balance diagnostic.
    adv=rho*cp*(inlet["temperatureFlux"]+outlet["temperatureFlux"]
                -INLET_TEMPERATURE*(inlet["flow"]+outlet["flow"]))
    wallT=s.temperature[mesh.surface("pin").nodeIds]
    nut=solver._closure(s.velocity,s.k,s.omega)["nut"]
    row=dict(case=case,meshFingerprint=mesh.fingerprint(),converged=bool(result.converged),
        iterations=result.iterations,relativeUpdate=result.relativeUpdate,
        divergenceRMS=result.divergenceRMS,clippedTurbulenceNodes=result.clippedTurbulenceNodes,
        elapsedSeconds=elapsed,meanSpeed=-inlet["flow"]/inlet["area"],
        massFlowKgS=-rho*inlet["flow"],
        massImbalanceFraction=abs(inlet["flow"]+outlet["flow"])/abs(inlet["flow"]),
        inletBulkK=inlet["bulkTemperature"],outletBulkK=outlet["bulkTemperature"],
        bulkRiseK=outlet["bulkTemperature"]-inlet["bulkTemperature"],
        meanStaticPressureDropPa=inlet["meanPressure"]-outlet["meanPressure"],
        maxPinTemperatureK=float(wallT.max()),meanPinNodalTemperatureK=float(wallT.mean()),
        maxSpeed=float(np.linalg.norm(s.velocity,axis=1).max()),
        maxCrossflow=float(np.linalg.norm(s.velocity[:,:2],axis=1).max()),
        heatInputW=float(heat),advectiveHeatRiseW=float(adv),
        advectiveOnlyHeatMismatchFraction=float(abs(adv-heat)/heat),
        meanEddyViscosityRatio=float(np.sum(nut*solver.fe.W)/solver.fe.W.sum()/solver.liquid.nu),
        maxEddyViscosityRatio=float(nut.max()/solver.liquid.nu),
        **{k:physical[k] for k in ("hydraulicDiameter","reynolds","inletK","inletOmega")},
        **solver.thermalDiagnostics)
    return row,pressure


def plotResults(mesh,state,pressure,case,path):
    n=mesh.metrics["sectionNodeCount"]; slabs=mesh.metrics["axialStations"]-1
    tri=mesh.cells.reshape(-1,slabs,6)[:,0,:3]
    indices=np.unique(np.linspace(0,slabs,5,dtype=int))
    fig,axes=plt.subplots(3,len(indices),figsize=(3*len(indices),8),layout="constrained")
    fields=(state.velocity[:,2],np.linalg.norm(state.velocity[:,:2],axis=1),
            state.temperature-INLET_TEMPERATURE)
    labels=("Axial velocity (m/s)","Crossflow (m/s)","Temperature rise (K)")
    for j,k in enumerate(indices):
        ids=np.arange(k*n,(k+1)*n); p=mesh.points[ids]*1000
        t=mtri.Triangulation(p[:,0],p[:,1],tri)
        for i,(f,label) in enumerate(zip(fields,labels)):
            ax=axes[i,j]
            im=ax.tripcolor(t,f[ids],shading="gouraud",vmin=float(f.min()),vmax=float(f.max()))
            ax.set_aspect("equal"); ax.set_title(f"z={p[0,2]:.1f} mm")
            if j==0: ax.set_ylabel(label)
            if j==len(indices)-1: fig.colorbar(im,ax=axes[i,:],shrink=.65,label=label)
    fig.suptitle(case); fig.savefig(path/"sections.png",dpi=150); plt.close(fig)
    pin=mesh.surface("pin").nodeIds; p=mesh.points[pin]
    fig,ax=plt.subplots(figsize=(8,4))
    theta=np.rad2deg(np.arctan2(p[:,1],p[:,0]))
    im=ax.scatter(p[:,2]*1000,theta,c=state.temperature[pin]-INLET_TEMPERATURE,s=7)
    ax.set(xlabel="z (mm)",ylabel="Laboratory-frame angle (deg)",title="Pin wall temperature rise")
    fig.colorbar(im,ax=ax,label="K"); fig.savefig(path/"pin_temperature.png",dpi=150); plt.close(fig)


def run(case,prepared=None,output=OUTPUT):
    if case not in CASES: raise ValueError(case)
    model,velocity,kField,omega0,physical=prepare() if prepared is None else prepared
    mesh=model.mesh
    closure={"laminar":Laminar,"prescribed_sst":PrescribedSST,"k_omega_sst":SST}[case]()
    kwargs={} if case=="laminar" else dict(k=kField,omega=omega0)
    bc={"inlet":Boundary.inlet(velocity,temperature=INLET_TEMPERATURE,**kwargs),
        "outlet":Boundary.outlet(0.),"pin":Boundary.noSlip(heatFlux=PIN_HEAT_FLUX),
        "wire":Boundary.noSlip(),"duct":Boundary.noSlip()}
    if "crop" in mesh.surfaceNames:
        assert len(mesh.surface("crop").facets)==0
        bc["crop"]=Boundary.noSlip()
    model.setBoundaries(bc)
    initial=dict(velocity=velocity,temperature=INLET_TEMPERATURE,k=kField,omega=omega0)
    solver=model.configureFlow(closure,FLOW_SETTINGS,initial=initial)
    path=Path(output)/case; path.mkdir(parents=True,exist_ok=True)
    t=perf_counter()
    # Retain diagnostic fields even when Picard fails, never label as converged.
    result=solver.steady(solver.initial(**initial),raiseOnFailure=False)
    elapsed=perf_counter()-t
    row,pressure=summarize(solver,result,physical,case,elapsed)
    print("FLOW_RESULT",json.dumps(row),flush=True)
    (path/"summary.json").write_text(json.dumps(row,indent=2)+"\n")
    np.savez_compressed(path/"fields.npz",points=mesh.points,cells=mesh.cells,
        velocity=result.state.velocity,modifiedPressure=result.state.pressure,
        staticPressure=pressure,temperature=result.state.temperature,
        k=result.state.k,omega=result.state.omega,
        pinNodes=mesh.surface("pin").nodeIds)
    model.results.saveProgress(path)
    plotResults(mesh,result.state,pressure,case,path)
    fig=mesh.plot(layer=0,mode="quality",vmin=0.,vmax=1.); fig.savefig(path/"mesh_section.png",dpi=150); plt.close(fig)
    fig=mesh.plot(mode="quality",vmin=0.,vmax=1.,edges=False,maxFaces=50000); fig.savefig(path/"mesh_3d.png",dpi=150); plt.close(fig)
    if not np.isfinite(result.state.temperature).all() or result.state.temperature.min()<INLET_TEMPERATURE-1e-6 or result.state.temperature.max()>INLET_TEMPERATURE+200:
        raise RuntimeError(f'{case}: unbounded or physically implausible thermal result')
    if not result.converged: raise RuntimeError(f"{case}: nonconverged steady result, update={result.relativeUpdate:g}")
    return row


if __name__=="__main__":
    prepared=prepare()
    rows=[]
    for case in CASES:
        rows.append(run(case,prepared))
    OUTPUT.mkdir(parents=True,exist_ok=True)
    (OUTPUT/"comparison.json").write_text(json.dumps(rows,indent=2)+"\n")
