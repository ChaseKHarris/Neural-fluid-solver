"""Reusable heated-cavity benchmark runner and convergence diagnostics."""
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.special import erfc
from numericalResearch import Model
from numericalResearch.geometry import Rectangle, FluidDomain
from numericalResearch.meshing import Mesh2D
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.meshing.quality import elementQuality
from numericalResearch.materials import Water
from numericalResearch.solvers import FlowSettings, Boundary, Laminar, SST

import argparse

# Inputs: SI geometry, mesh resolution, material, solver and sampling.
CASE = {
    "status": "executed_convergence_screening",
    "geometry": {"width": 0.01, "height": 0.01, "depthConvention": "unit depth"},
    "fluid": {"density": 1000, "viscosity": 0.001, "conductivity": 0.6, "specificHeat": 4180},
    "physics": {"incompressible": True, "models": ["laminar", "SST-2003m URANS"], "transient": True, "buoyancy": False},
    "boundaryConditions": {"lidVelocity": 0.01, "lidProfile": "U0*sin(pi*x/L)^2*(1-exp(-t/rampTime))", "rampTime": 0.1, "initialTemperature": 293.15, "topTemperature": 293.15, "bottomHeatFluxIntoFluid": 500, "sideHeatFlux": 0, "otherWallsNoSlip": True, "initialVelocity": [0, 0], "pressureGauge": "one pressure datum"},
    "study": {"endTime": 10, "nonlinearTolerance": 0.000002, "maxIterations": 150, "relaxation": 1, "initialTurbulenceIntensity": 0.05, "initialTurbulenceLengthScaleFraction": 0.07, "cases": [["laminar", 12, 0.25], ["laminar", 24, 0.25], ["laminar", 48, 0.25], ["laminar", 24, 0.5], ["laminar", 24, 0.125], ["laminar", 48, 0.5], ["sst", 12, 0.25], ["sst", 24, 0.25], ["sst", 48, 0.25], ["sst", 24, 0.5], ["sst", 24, 0.125], ["sst", 48, 0.5], ["conduction", 48, 0.25]], "fieldComparisonTimes": [2.5, 5, 7.5, 10], "screeningTolerancePercent": {"fineSpatialField": 5, "fineTemporalField": 2.5, "finalScalar": 1, "energyBalance": 1}, "selectedMesh": 48, "selectedTimeStep": 0.25},
}




def runCavityCase(config: dict, mode: str, n: int, dt: float, out: Path, *, live: bool = False, console: bool = True) -> dict:
    """Set up geometry, boundaries, transient solver and outputs for one case."""
    if mode not in ('laminar','sst','conduction'):
        raise ValueError('Unknown cavity mode')
    L=config['geometry']['width']
    b=config['boundaryConditions']
    study=config['study']
    U=b['lidVelocity']
    T0=b['initialTemperature']
    Q=b['bottomHeatFluxIntoFluid']
    end=study['endTime']
    tol=study['nonlinearTolerance']
    ramp=b['rampTime']
    if L!=config['geometry']['height'] or T0!=b['topTemperature'] or dt<=0 or abs(end/dt-round(end/dt))>1e-10:
        raise ValueError('Expected square cavity, common initial/top temperature and integral time steps')
    # Geometry and discretization.
    start=perf_counter()
    liquid = Water(**config['fluid'])
    simulation = Model(FluidDomain('cavity', Rectangle(L, L)), liquid, progress=SolverProgress(console=console, livePlot=live, every=10))
    m = simulation.generateMesh(Mesh2D(cellsX=n, cellsY=n))
    model=SST() if mode=='sst' else Laminar()
    lid=0. if mode=='conduction' else U
    def top(x,t):
        return np.column_stack((lid*np.sin(np.pi*x[:,0]/L)**2*(-np.expm1(-t/ramp)),np.zeros(len(x))))
    bc={name:Boundary.noSlip(2) for name in m.surfaceNames}
    bc['top']=Boundary(velocity=top,wall=True,temperature=T0)
    bc['bottom']=Boundary.noSlip(2,heatFlux=Q)
    # Solver and physical conditions.
    simulation.setBoundaries(bc)
    settings = FlowSettings(tolerance=tol, maxIterations=study['maxIterations'], relaxation=study['relaxation'])
    k,w=SST.inlet(U,study['initialTurbulenceIntensity'],study['initialTurbulenceLengthScaleFraction']*L)
    solver = simulation.configureFlow(model, settings, initial=dict(temperature=T0, k=k, omega=w))
    f=solver.fe
    bottom=m.surface('bottom').nodeIds
    x=m.points[bottom,0]
    ix=np.argsort(x)
    bottom=bottom[ix]
    x=x[ix]
    area=f.W.sum()
    hist=[]
    snaps=[]
    q=elementQuality(m.points,m.cells)['quality']
    topfaces=m.surfaceFaceIds('top')
    maxit=0
    maxerr=0.
    maxclip=0
    maxflux=0.
    topenergy=0.
    # Integrate the model or solve each refinement level.
    for j in range(round(end/dt)):
        r = simulation.step(dt)
        state=r.state
        maxit=max(maxit,r.iterations)
        maxerr=max(maxerr,r.relativeUpdate)
        maxclip=max(maxclip,r.clippedTurbulenceNodes)
        maxflux=max(maxflux,abs(r.netVolumeFlux))
        theta=state.temperature-T0
        avg=np.sum(f.W*f.at(theta))/area
        urms=np.sqrt(np.sum(f.W*np.sum(f.at(state.velocity)**2,axis=-1))/area)
        bot=float(np.trapezoid(theta[bottom],x)/L)
        # Approximate physical top heat flux from owner-element molecular temperature gradient.
        grad=f.grad(state.temperature).mean(axis=1)
        heatout=sum(-liquid.conductivity*grad[f.topology.owner[face],1]*L/n for face in topfaces)
        topenergy+=dt*heatout
        nut=solver._closure(state.velocity,state.k,state.omega)['nut']
        rec=dict(t=state.time,bottomMean=bot,bottomMax=float(theta[bottom].max()),bottomMin=float(theta[bottom].min()),meanT=float(avg),urms=float(urms),centerU=float(state.velocity[(n//2)*(n+1)+n//2,0]),div=float(r.divergenceRMS),kMean=float(np.sum(f.W*f.at(state.k))/area) if mode=='sst' else 0.,nutMax=float(nut.max()),energyError=float((liquid.density*liquid.specificHeat*area*avg+topenergy-Q*L*state.time)/(Q*L*state.time)),iterations=r.iterations,update=r.relativeUpdate)
        hist.append(rec)
        if any(abs(state.time-t)<1e-8 for t in study['fieldComparisonTimes']) or j==round(end/dt)-1:
            snaps.append((state.time,state.velocity.copy(),theta.copy(),state.pressure.copy(),state.k.copy(),state.omega.copy()))
    name=f'{mode}_{n}_{dt:g}'
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    summary=dict(mode=mode,n=n,dt=dt,steps=len(hist),nodes=m.nodeCount,cells=m.cellCount,minQ=float(q.min()),q01=float(np.quantile(q,.01)),maxIterations=maxit,maxUpdate=maxerr,maxClip=maxclip,maxFlux=maxflux,seconds=perf_counter()-start,history=hist)
    # Postprocess and persist numerical evidence.
    (out/(name+'.json')).write_text(json.dumps(summary,indent=2)+'\n')
    np.savez_compressed(out/(name+'.npz'),points=m.points,triangles=m.cells,times=[s[0] for s in snaps],velocity=[s[1] for s in snaps],temperatureRise=[s[2] for s in snaps],pressure=[s[3] for s in snaps],k=[s[4] for s in snaps],omega=[s[5] for s in snaps])
    simulation.results.saveProgress(out, prefix=name + '-')
    print(name,summary['seconds'],hist[-1],flush=True)
    return summary


def sampleTriangles(field: np.ndarray, n: int, xy: np.ndarray) -> np.ndarray:
    """Exact piecewise-linear evaluation on this structured triangular mesh; xy in [0,1]."""
    q=np.clip(xy*n,0,n)
    i=np.minimum(q[...,0].astype(int),n-1)
    j=np.minimum(q[...,1].astype(int),n-1)
    a=q[...,0]-i
    b=q[...,1]-j
    f=field.reshape((n+1,n+1)+field.shape[1:])
    expand=(...,)+(None,)*(f.ndim-2)
    a,b=a[expand],b[expand]
    return np.where(a>=b,(1-a)*f[j,i]+(a-b)*f[j,i+1]+b*f[j+1,i+1],(1-b)*f[j,i]+a*f[j+1,i+1]+(b-a)*f[j+1,i])


def compareCavityFields(A: dict, B: dict, n: int, m: int) -> list[dict]:
    """Relative RMS changes on a common 96x96 midpoint grid, at common times.
    Temperature denominator is rise above initial T, not absolute T.
    Remove the spatial-mean pressure gauge before comparing.
    """
    x,y=np.meshgrid((np.arange(96)+.5)/96,(np.arange(96)+.5)/96)
    xy=np.stack((x,y),-1)
    diffs=[]
    for j,t in enumerate(B['times']):
        i=np.argmin(abs(A['times']-t))
        if abs(A['times'][i]-t)>1e-8:
            raise ValueError('Unmatched snapshot time')
        metrics={}
        for k in ('velocity','temperatureRise','pressure'):
            u,v=sampleTriangles(A[k][i],n,xy),sampleTriangles(B[k][j],m,xy)
            if k=='pressure':
                u-=u.mean()
                v-=v.mean()
            metrics[k]=float(100*np.linalg.norm(u-v)/max(np.linalg.norm(v),1e-20))
        diffs.append(dict(t=float(t),**metrics))
    return diffs


def summarizeCavityStudy(config: dict, out: Path) -> dict:
    """Summarize completed cases and generate figures from numerical data."""
    import matplotlib.pyplot as plt
    out=Path(out)
    data={}
    for mode,n,dt in config['study']['cases']:
        name=f'{mode}_{n}_{dt:g}'
        p=out/(name+'.json')
        if p.exists():
            data[name]=json.loads(p.read_text())
    if not data:
        raise ValueError('No completed cases')
    arrays={name:np.load(out/(name+'.npz')) for name in data}
    L=config['geometry']['width']
    U=config['boundaryConditions']['lidVelocity']
    Q=config['boundaryConditions']['bottomHeatFluxIntoFluid']
    end=config['study']['endTime']
    liquid=Water(**config['fluid'])
    y=np.linspace(0,L,10000)
    analytical=dict(wallRise=float(2*Q/liquid.conductivity*np.sqrt(liquid.alpha*end/np.pi)),meanRise=Q*end/(liquid.density*liquid.specificHeat*L),stokesRMS=float(U*np.sqrt(3/8*np.trapezoid(erfc(y/(2*np.sqrt(liquid.nu*end)))**2,y)/L)))
    pairs=[]
    for mode in ('laminar','sst'):
        for study,a,b in [('space',f'{mode}_12_0.25',f'{mode}_24_0.25'),('space',f'{mode}_24_0.25',f'{mode}_48_0.25'),('time24',f'{mode}_24_0.5',f'{mode}_24_0.25'),('time24',f'{mode}_24_0.25',f'{mode}_24_0.125'),('time48',f'{mode}_48_0.5',f'{mode}_48_0.25')]:
            if a in data and b in data:
                pairs.append(dict(study=study,coarse=a,fine=b,changes=compareCavityFields(arrays[a],arrays[b],data[a]['n'],data[b]['n'])))
    if 'laminar_48_0.25' in data and 'sst_48_0.25' in data:
        pairs.append(dict(study='model',coarse='laminar_48_0.25',fine='sst_48_0.25',changes=compareCavityFields(arrays['laminar_48_0.25'],arrays['sst_48_0.25'],48,48)))
    summary=dict(analytical=analytical,cases={k:{**{i:v for i,v in s.items() if i!='history'},'final':s['history'][-1],'snapshots':[r for r in s['history'] if any(abs(r['t']-t)<1e-8 for t in config['study']['fieldComparisonTimes'])]} for k,s in data.items()},comparisons=pairs)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    for study in ('space','time24','time48'):
        fig,ax=plt.subplots(figsize=(7,4))
        for mode in ('laminar','sst'):
            subset=[p for p in pairs if p['study']==study and p['coarse'].startswith(mode)]
            for field,marker in [('velocity','o'),('temperatureRise','s'),('pressure','^')]:
                ax.plot(range(1,len(subset)+1),[p['changes'][-1][field] for p in subset],marker=marker,label=f'{mode} {field}')
        ax.set(xlabel='Successive refinement pair',ylabel='Final relative RMS change (%)',title=study)
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
        fig.tight_layout()
        fig.savefig(out/f'{study}.svg')
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4))
    for name in ('laminar_48_0.25','sst_48_0.25','conduction_48_0.25'):
        if name in data:
            h=data[name]['history']
            ax.plot([0]+[r['t'] for r in h],[0]+[r['bottomMean'] for r in h],label=name)
    t=np.linspace(0,end,101)
    ax.plot(t,2*Q/liquid.conductivity*np.sqrt(liquid.alpha*t/np.pi),'k--',label='Zero-lid hand calculation')
    ax.set(xlabel='Time (s)',ylabel='Mean bottom-wall rise (K)')
    ax.legend()
    ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(out/'wallHistory.svg')
    plt.close(fig)
    for name in ('laminar_48_0.25','sst_48_0.25'):
        if name not in arrays:
            continue
        a=arrays[name]
        p=a['points']*1000
        n=data[name]['n']
        u=a['velocity'][-1]
        T=a['temperatureRise'][-1]
        fig,axes=plt.subplots(1,2,figsize=(10,4.5))
        for ax,v,label in zip(axes,(np.linalg.norm(u,axis=1)*1000,T),('Speed (mm/s)','Temperature rise (K)')):
            im=ax.tricontourf(p[:,0],p[:,1],a['triangles'],v,levels=21)
            fig.colorbar(im,ax=ax,label=label)
            ax.set_aspect('equal')
            ax.set(xlabel='x (mm)',ylabel='y (mm)')
        ids=np.arange(len(p)).reshape(n+1,n+1)[::4,::4].ravel()
        axes[0].quiver(p[ids,0],p[ids,1],u[ids,0],u[ids,1],color='white')
        fig.suptitle(f'{name}: t={a["times"][-1]:g} s')
        fig.tight_layout()
        fig.savefig(out/(name+'-fields.png'),dpi=160)
        plt.close(fig)
    for a in arrays.values():
        a.close()
    return summary


def runCavityStudy(config: dict, output: Path, selection: list[str] | None = None, *, live: bool = False, console: bool = True) -> dict:
    """Execute selected refinement cases and summarize saved results."""
    for mode,n,dt in config['study']['cases']:
        name=f'{mode}_{n}_{dt:g}'
        if selection is not None and name not in selection:
            continue
        runCavityCase(config,mode,n,dt,output,live=live,console=console)
    return summarizeCavityStudy(config,output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('cavity-results'))
    parser.add_argument('--case', action='append')
    parser.add_argument('--summarize', action='store_true')
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    if args.summarize:
        summarizeCavityStudy(CASE, args.output)
    else:
        runCavityStudy(CASE, args.output, args.case, live=args.live, console=not args.quiet)
