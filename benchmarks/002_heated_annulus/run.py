"""Preliminary transient annulus study. Reproduces the published case inputs.

Use the shared mesh and solver APIs; this is not a qualified reference.
"""
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from numericalResearch import Model
from numericalResearch.geometry import Cylinder, FluidDomain, StructuralDomain
from numericalResearch.meshing import Mesh3D
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.meshing.quality import elementQuality, prismQuality
from numericalResearch.materials import Water
from numericalResearch.solvers import FlowSettings, Boundary, Laminar, SST

import argparse

# Inputs: SI geometry, mesh resolution, material, solver and sampling.
CASE = {
    "status": "preliminary_not_mesh_converged",
    "innerDiameter": 0.00762,
    "outerDiameter": 0.016,
    "length": 0.0254,
    "meanVelocity": 0.05,
    "density": 1000,
    "viscosity": 0.001,
    "conductivity": 0.6,
    "specificHeat": 4180,
    "inletTemperature": 293.15,
    "heatFlux": 5000,
    "endTime": 1,
    "sampleTimes": [0.25, 0.5, 0.75, 1],
    "turbulenceIntensity": 0.05,
    "turbulenceLengthScaleFraction": 0.07,
    "meshes": {"coarse": {"nr": 2, "nt": 16, "nz": 4}, "medium": {"nr": 3, "nt": 24, "nz": 6}, "fine": {"nr": 4, "nt": 28, "nz": 7}},
    "settings": {"tolerance": 0.0001, "maxIterations": 25, "relaxation": 0.7, "linearTolerance": 1e-7},
    "completedCases": ["laminar_coarse_0.25", "laminar_medium_0.25", "laminar_fine_0.25", "laminar_medium_0.5", "sst_coarse_0.25", "sst_medium_0.25", "sst_medium_0.5"],
    "incompleteCases": ["sst_fine_0.25"],
    "boundaryConditions": {"inlet": "fully developed exact axial velocity (not renormalized on discrete inlet), fixed temperature", "outlet": "zero normal modified-pressure traction", "inner": "no slip, prescribed inward heat flux", "outer": "no slip, adiabatic"},
    "initial": "exact laminar axial velocity, linear pressure, uniform inlet temperature; SST initialized from inlet scales",
}




def runAnnulusCase(cfg: dict, name: str, out: Path, *, live: bool = False, console: bool = True) -> dict:
    """Build mesh, configure flow and heat, integrate and save fields."""
    mode,level,dt=name.split('_')
    dt=float(dt)
    if mode not in ('laminar','sst'):
        raise ValueError('Unknown model')
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    spec = cfg['meshes'][level]
    # Geometry and discretization.
    a = cfg['innerDiameter'] / 2
    b = cfg['outerDiameter'] / 2
    L = cfg['length']
    envelope = FluidDomain("outer", Cylinder(b), L)
    pin = StructuralDomain("inner", Cylinder(a), L)
    geometry = envelope - pin
    U = cfg['meanVelocity']
    T0 = cfg['inletTemperature']
    liquid = Water(density=cfg['density'], viscosity=cfg['viscosity'],
                   conductivity=cfg['conductivity'], specificHeat=cfg['specificHeat'])
    simulation = Model(geometry, liquid, progress=SolverProgress(console=console, livePlot=live, every=10))
    m = simulation.generateMesh(Mesh3D(radialCells=spec['nr'], angularCells=spec['nt'], axialCells=spec['nz']))
    sec, z = m.sectionMesh, m.axialStations
    log=np.log(b/a)
    G=8*liquid.viscosity*U/(a*a+b*b-(b*b-a*a)/log)
    def velocity(x,t):
        r=np.linalg.norm(x[:,:2],axis=1)
        u=G/(4*liquid.viscosity)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/log)
        return np.column_stack((np.zeros_like(u),np.zeros_like(u),u))
    bc={'inlet':Boundary.inlet(velocity,temperature=T0),'outlet':Boundary.outlet(0.),'inner':Boundary.noSlip(3,heatFlux=cfg['heatFlux']),'outer':Boundary.noSlip(3)}
    model=Laminar()
    initial={}
    if mode=='sst':
        model=SST()
        k,w=model.inlet(U,cfg['turbulenceIntensity'],cfg['turbulenceLengthScaleFraction']*2*(b-a))
        bc['inlet']=Boundary.inlet(velocity,temperature=T0,k=k,omega=w)
        initial=dict(k=k,omega=w)
    # Solver and physical conditions.
    simulation.setBoundaries(bc)
    solver = simulation.configureFlow(model, FlowSettings(**cfg['settings']),
        initial=dict(velocity=velocity, pressure=lambda x,t:G*(L-x[:,2]), temperature=T0, **initial))
    tri=sec.triangles
    n=sec.nodeCount
    area=elementQuality(sec.points,tri)['measure']
    q=prismQuality(m.points,m.cells)
    ids=m.surface('inner').nodeIds
    history=[]
    snaps=[]
    begin=perf_counter()
    steps=round(cfg['endTime']/dt)
    if abs(steps*dt-cfg['endTime'])>1e-10:
        raise ValueError('Timestep must divide end time')
    # Integrate the model or solve each refinement level.
    for j in range(steps):
        result = simulation.step(dt)
        state=result.state
        u=state.velocity[-n:,2][tri].mean(axis=1)
        T=state.temperature[-n:][tri].mean(axis=1)
        flux=area@u
        # Preserve original product-of-means metric for reproducibility.
        rec=dict(time=state.time,bulkVelocityOutlet=float(flux/area.sum()),bulkTemperatureRiseOutlet=float((area*u)@T/flux-T0),meanInnerWallRise=float(state.temperature[ids].mean()-T0),maxInnerWallTemperature=float(state.temperature[ids].max()),pressureDropMean=float(state.pressure[:n].mean()-state.pressure[-n:].mean()),divergenceRMS=result.divergenceRMS,netFlux=result.netVolumeFlux,iterations=result.iterations,update=result.relativeUpdate,clippedTurbulenceNodes=result.clippedTurbulenceNodes,rmsUz=float(np.sqrt(np.mean(state.velocity[:,2]**2))),minimumTemperatureRise=float(state.temperature.min()-T0))
        history.append(rec)
        snaps.append((state.time,state.velocity.copy(),state.temperature.copy(),state.pressure.copy(),state.k.copy(),state.omega.copy()))
    data=dict(case=name,model=mode,mesh=level,dt=dt,nodes=m.nodeCount,prisms=m.cellCount,minimumPrismQuality=float(q['quality'].min()),qualityP01=float(np.quantile(q['quality'],.01)),minimumScaledJacobian=float(q['scaledJacobian'].min()),history=history,final=history[-1],runSeconds=perf_counter()-begin)
    # Postprocess and persist numerical evidence.
    (out/(name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
    np.savez_compressed(out/(name+'.npz'),section_points=sec.points,section_triangles=tri,zcoords=z,times=[r[0] for r in snaps],velocity=[r[1] for r in snaps],temperature=[r[2] for r in snaps],pressure=[r[3] for r in snaps],k=[r[4] for r in snaps],omega=[r[5] for r in snaps])
    simulation.results.saveProgress(out, prefix=name + '-')
    return data


def plotAnnulusDifferences(out: Path, level: str = 'medium', dt: float = .25) -> None:
    """Fixed scales across times; all axial layers in original NPZ snapshots."""
    import matplotlib.pyplot as plt
    out=Path(out)
    with np.load(out/f'laminar_{level}_{dt:g}.npz') as a, np.load(out/f'sst_{level}_{dt:g}.npz') as b:
        for key in ('section_points','section_triangles','zcoords','times'):
            if not np.array_equal(a[key],b[key]):
                raise ValueError('Meshes or times differ')
        xy=a['section_points']*1000
        tri=a['section_triangles']
        z=a['zcoords']
        n=len(xy)
        fields={'axialVelocity':b['velocity'][...,2]-a['velocity'][...,2],'temperature':b['temperature']-a['temperature']}
        for field,v in fields.items():
            scale=max(float(np.abs(v).max()),1e-15)
            levels=np.linspace(-scale,scale,21)
            for i,t in enumerate(a['times']):
                fig,axes=plt.subplots(1,len(z),figsize=(2.6*len(z),3),layout='constrained')
                for j,ax in enumerate(axes):
                    im=ax.tricontourf(xy[:,0],xy[:,1],tri,v[i,j*n:(j+1)*n],levels=levels,cmap='coolwarm')
                    ax.set_aspect('equal')
                    ax.set_title(f'z={z[j]*1000:.2f} mm')
                fig.colorbar(im,ax=axes.tolist())
                fig.suptitle(f'SST minus laminar: {field}; t={t:g} s')
                fig.savefig(out/f'{field}-difference-{i:03d}.png',dpi=130)
                plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('annulus-results'))
    parser.add_argument('--case', action='append')
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    for name in args.case or CASE['completedCases']:
        print(name, runAnnulusCase(CASE, name, args.output, live=args.live, console=not args.quiet)['final'], flush=True)
    if all((args.output / f'{m}_medium_0.25.npz').exists() for m in ('laminar', 'sst')):
        plotAnnulusDifferences(args.output)
