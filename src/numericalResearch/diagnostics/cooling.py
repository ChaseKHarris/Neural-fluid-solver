"""Mesh-independent cooling and coherent secondary-flow diagnostics.

Wall quantities are integrated into fixed (wire-relative azimuth, z) bins.
No empirical heat-transfer correlation is used. SST vorticity represents
the computed mean/URANS field, not the full turbulent vorticity.
"""
import numpy as np


def wireRelativeAngle(xyz,center,phase,pitch):
    """Counterclockwise azimuth from the wire centerline at each elevation, rad."""
    x=np.asarray(xyz)
    return (np.arctan2(x[...,1]-center[1],x[...,0]-center[0])-phase-2*np.pi*x[...,2]/pitch)%(2*np.pi)


def sectionTransport(mesh,state,referenceTemperature):
    n=int(mesh.metrics["sectionNodeCount"])
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    xyz=mesh.points.reshape(len(z),n,3)
    uz=state.velocity[:,2].reshape(len(z),n)[:,tri]
    theta=(state.temperature-referenceTemperature).reshape(len(z),n)[:,tri]
    p=xyz[:,tri,:2]
    a=p[:,:,1]-p[:,:,0]; b=p[:,:,2]-p[:,:,0]
    area=np.abs(a[...,0]*b[...,1]-a[...,1]*b[...,0])/2
    flow=np.sum(area*uz.mean(axis=2),axis=1)
    if np.any(flow<=0):
        raise RuntimeError("Nonpositive net section flow; bulk temperature undefined")
    # Exact triangle integration of the product of two linear fields.
    heat=np.sum(area*(uz.sum(axis=2)*theta.sum(axis=2)+(uz*theta).sum(axis=2))/12,axis=1)
    return z,flow,heat/flow


def coolingDiagnostics(solver,result,pins,*,pitch,length,heatFlux,referenceTemperature,
                       azimuthBins=12,axialBins=4):
    f=solver.fe; mesh=f.mesh; s=result.state
    z,flow,bulk=sectionTransport(mesh,s,referenceTemperature)
    gradient=f.grad(s.velocity)
    curl=np.stack((gradient[...,2,1]-gradient[...,1,2],
                   gradient[...,0,2]-gradient[...,2,0],
                   gradient[...,1,0]-gradient[...,0,1]),axis=-1)
    u=f.at(s.velocity)
    xyz=f.at(mesh.points)
    weight=f.W
    def rms(x,w):
        return float(np.sqrt(np.sum(w*x*x)/max(float(w.sum()),1e-30)))
    cross=np.linalg.norm(u[...,:2],axis=-1)
    wallMaps={}; near={}; totalHeat=0.; peak=0.
    for pin in pins:
        name=pin["name"]; cx,cy=pin["center"]; phase=pin["phase"]
        orbit=pin["orbit"]; diameter=pin["wireDiameter"]
        angle=phase+2*np.pi*xyz[...,2]/pitch
        radius=np.hypot(xyz[...,0]-cx-orbit*np.cos(angle),
                        xyz[...,1]-cy-orbit*np.sin(angle))
        local=weight*(radius<=2*diameter)
        if local.sum()<=0: raise RuntimeError("No near-wire quadrature points")
        tangent=np.stack((-2*np.pi*orbit/pitch*np.sin(angle),
                          2*np.pi*orbit/pitch*np.cos(angle),np.ones_like(angle)),axis=-1)
        tangent/=np.linalg.norm(tangent,axis=-1)[...,None]
        normalSpeed=np.linalg.norm(u-np.sum(u*tangent,axis=-1)[...,None]*tangent,axis=-1)
        near[name]=dict(maxWireNormalSpeed=float(normalSpeed[local>0].max()),
                        crossflowRMS=rms(cross,local),axialVorticityRMS=rms(curl[...,2],local),
                        vorticityRMS=rms(np.linalg.norm(curl,axis=-1),local),
                        volume=float(local.sum()))
        shape=(axialBins,azimuthBins)
        area=np.zeros(shape); tw=np.zeros(shape); delta=np.zeros(shape)
        faces=f.topology.faceIds(mesh.surface(name).facets,boundaryOnly=True)
        for face in faces:
            for ids,N,pos,A in f.faceRule(face):
                ang=wireRelativeAngle(pos,(cx,cy),phase,pitch)
                i=min(axialBins-1,max(0,int(pos[2]/length*axialBins)))
                j=min(azimuthBins-1,int(ang/(2*np.pi)*azimuthBins))
                w=float(np.linalg.norm(A)); value=float(N@s.temperature[ids])-referenceTemperature
                area[i,j]+=w; tw[i,j]+=w*value
                delta[i,j]+=w*(value-np.interp(pos[2],z,bulk))
        if area.sum()<=0: raise RuntimeError("No exposed pin surface")
        totalHeat+=heatFlux*area.sum()
        peak=max(peak,float(s.temperature[mesh.surface(name).nodeIds].max()-referenceTemperature))
        def averages(a):
            return [[float(a[i,j]/area[i,j]) if area[i,j]>0 else None
                     for j in range(azimuthBins)] for i in range(axialBins)]
        # h is derived from the bin-averaged wall-to-bulk temperature difference.
        h=[[heatFlux/v if v is not None and v>1e-8 else None for v in row]
           for row in averages(delta)]
        wallMaps[name]=dict(azimuthEdgesDeg=np.linspace(0.,360.,azimuthBins+1).tolist(),
                            axialEdgesM=np.linspace(0.,length,axialBins+1).tolist(),
                            area=area.tolist(),wallRise=averages(tw),
                            wallToBulk=averages(delta),heatTransferCoefficient=h)
    mass=solver.massFlux.measure(s.velocity,solver.settings.conservation)
    rho=solver.liquid.density
    pressure=s.pressure-2*rho*s.k/3 if hasattr(solver.model,"kFloor") else s.pressure
    def pressureMean(name):
        area=total=0.
        for face in f.topology.faceIds(mesh.surface(name).facets,boundaryOnly=True):
            for ids,N,_,A in f.faceRule(face):
                w=np.linalg.norm(A); area+=w;total+=w*(N@pressure[ids])
        return float(total/area)
    energy=abs(solver.thermalDiagnostics.get("graphEnergyResidualW",float("inf")))/max(abs(totalHeat),1e-30)
    accepted=(result.converged and mass["passed"] and energy<1e-6
              and np.isfinite(s.temperature).all() and s.temperature.min()>=referenceTemperature-1e-6
              and s.k.min()>=0 and s.omega.min()>0)
    return dict(accepted=bool(accepted),converged=bool(result.converged),
                iterations=result.iterations,relativeUpdate=float(result.relativeUpdate),
                massImbalanceFraction=mass["massImbalanceFraction"],
                energyImbalanceFraction=float(energy) if np.isfinite(energy) else None,
                pressureDropPa=pressureMean("inlet")-pressureMean("outlet"),
                massFlowKgS=float(rho*flow[0]),bulkRiseK=float(bulk[-1]-bulk[0]),
                peakWallRiseK=peak,heatInputW=float(totalHeat),
                minimumTemperatureK=float(s.temperature.min()),minimumK=float(s.k.min()),
                minimumOmega=float(s.omega.min()),crossflowRMS=rms(cross,weight),
                axialVorticityRMS=rms(curl[...,2],weight),nearWire=near,wallMaps=wallMaps,
                sectionZ=z.tolist(),sectionFlow=flow.tolist(),sectionBulkRise=bulk.tolist(),
                divergenceRMS=float(result.divergenceRMS),nonlinear=solver.nonlinearDiagnostics.copy())


def compareCooling(coarse,fine):
    """Errors relative to finer solution, not an assertion of grid convergence."""
    def rel(a,b):
        return abs(a-b)/max(abs(b),1e-12)
    errors={k:rel(coarse[k],fine[k]) for k in
            ("pressureDropPa","massFlowKgS","bulkRiseK","peakWallRiseK","crossflowRMS","axialVorticityRMS")}
    local=[]; coverage=[]; near=[]
    for name,b in fine["wallMaps"].items():
        a=coarse["wallMaps"][name]
        w=np.asarray(b["area"])
        for field in ("wallRise","wallToBulk"):
            x=np.asarray(a[field],float); y=np.asarray(b[field],float)
            mask=np.isfinite(x)&np.isfinite(y)&(w>0)
            coverage.append(float(w[mask].sum()/max(w.sum(),1e-30)))
            local.append(float(np.sqrt(np.sum(w[mask]*(x[mask]-y[mask])**2)/
                                max(np.sum(w[mask]*y[mask]**2),1e-30))))
        near.extend(rel(coarse["nearWire"][name][k],fine["nearWire"][name][k])
                    for k in ("crossflowRMS","axialVorticityRMS","vorticityRMS"))
    errors.update(localWallL2=max(local),wallCoverage=min(coverage),nearWire=max(near))
    return errors
