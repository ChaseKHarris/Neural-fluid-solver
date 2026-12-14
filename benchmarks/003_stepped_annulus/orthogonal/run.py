"""Execute and archive the axisymmetric stepped-annulus benchmark."""
import json,time
from pathlib import Path
import numpy as np
from numericalResearch import Model, DevelopedInlet, ProjectionSettings, Water
from numericalResearch.geometry import Cylinder, FluidDomain, StructuralDomain, AxisPlane
from numericalResearch.meshing import Mesh2D
from numericalResearch.solvers import Boundary, Laminar, SST
from numericalResearch.diagnostics.progress import SolverProgress

import argparse

# Inputs: SI geometry, mesh resolution, material, solver and sampling.
CASE = {
    "status": "executed_preliminary_thermal_convergence_pending",
    "geometry": {"a": 0.00762, "b": 0.0127, "step": 0.01016, "length": 0.0254, "z0": 0.01016, "z1": 0.01524},
    "liquid": {"speed": 0.05, "heat": 5000, "rho": 1000, "mu": 0.001, "conductivity": 0.6, "cp": 4180, "T0": 293.15},
    "models": ["laminar", "sst"],
    "initial": "rest, uniform temperature; SST initialized from 5% inlet intensity and 0.07Dh length scale",
    "boundaryConditions": "Developed annulus profile normalized to exact Q, p* = 0 at outlet, no slip, inner wall and both shoulders heated, adiabatic duct",
    "study": {"endTime": 1, "spatialRadialCells": [8, 16, 32, 64], "axialCellsPerRadialCell": 5, "spatialTimeStep": 0.01, "timeRadialCells": 16, "timeSteps": [0.02, 0.01, 0.005], "additionalTimeRadialCells": 32, "additionalTimeStep": 0.005},
}


def runSteppedCase(cfg: dict, mode: str, n: int, dt: float, out: Path, *, live: bool = False, console: bool = True) -> dict:
    """Execute the historical orthogonal finite-volume case."""
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    end=cfg['study']['endTime']
    # Geometry and discretization.
    g = cfg['geometry']
    envelope = FluidDomain('outer', Cylinder(g['b']), g['length'])
    pin = StructuralDomain('pin', Cylinder(g['a']), g['length'], surfaceName='heated')
    collar = StructuralDomain('collar', Cylinder(g['step']), g['z1']-g['z0'], z0=g['z0'], surfaceName='heated')
    geometry = envelope - (pin + collar)
    props = cfg['liquid']
    liquid = Water(props['rho'], props['mu'], props['conductivity'], props['cp'])
    model = Model(geometry, liquid, progress=SolverProgress(console=console, livePlot=live))
    m = model.generateMesh(Mesh2D(plane=AxisPlane('y', 0.), radialCells=n, axialCells=cfg['study']['axialCellsPerRadialCell']*n))

    # Physical conditions and the orthogonal finite-volume projection solver.
    model.setBoundaries({
        'inlet': DevelopedInlet(props['speed'], props['T0']),
        'outlet': Boundary.outlet(0.),
        'heated': Boundary.noSlip(2, heatFlux=props['heat']),
        'outer': Boundary.noSlip(2),
    })
    s = model.configureProjection(SST() if mode == 'sst' else Laminar(), ProjectionSettings(dt=dt))
    hist=[]
    snap=[]
    begin=time.time()
    if abs(round(end/dt)*dt-end)>1e-10 or dt<=0:
        raise ValueError('Time step must divide duration')
    # Integrate the model or solve each refinement level.
    for j in range(round(end/dt)):
        model.step()
        if not np.isfinite(s.u).all() or np.max(abs(s.u))>10:
            raise RuntimeError('Unstable')
        if abs(s.t*4-round(s.t*4))<1e-8 or j==round(end/dt)-1:
            hist.append(s.metrics())
            snap.append((s.u.copy(),s.T.copy(),s.p.copy(),s.k.copy(),s.w.copy(),s.nut.copy()))
    name=f'{mode}_{n}_{dt:g}'
    data=dict(mode=mode,nr=n,nz=m.nz,dt=dt,cells=m.n,history=hist,seconds=time.time()-begin,heatedArea=m.A[m.hot].sum(),inletFlow=s.Q)
    # Postprocess and persist numerical evidence.
    (out/(name+'.json')).write_text(json.dumps(data,indent=2))
    np.savez_compressed(out/(name+'.npz'),r=m.r,z=m.z,mask=m.mask,rf=m.rf,zf=m.zf,V=m.V,times=[h['t'] for h in hist],u=[x[0] for x in snap],T=[x[1] for x in snap],p=[x[2] for x in snap],k=[x[3] for x in snap],omega=[x[4] for x in snap],nut=[x[5] for x in snap])
    model.results.saveProgress(out, prefix=name + '-')
    return data

def plotSteppedDifferences(out: Path, n: int = 64, dt: float = .01) -> None:
    """All computed cell values, common signed scale across four times."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    out=Path(out)
    with np.load(out/f'laminar_{n}_{dt:g}.npz') as a,np.load(out/f'sst_{n}_{dt:g}.npz') as b:
        for key in ('rf','zf','mask','times'):
            if not np.array_equal(a[key],b[key]):
                raise ValueError('Incompatible meshes or times')
        for key,v,unit in [('velocity',(b['u']-a['u'])[:,:,0]*1000,'Axial velocity difference (mm/s)'),('temperature',b['T']-a['T'],'Temperature difference (K)')]:
            lim=max(float(np.abs(v).max()),1e-15)
            for i,t in enumerate(a['times']):
                field=np.full(a['mask'].shape,np.nan)
                field[a['mask']]=v[i]
                fig,ax=plt.subplots(figsize=(8,3.4))
                im=ax.pcolormesh(a['zf']*1000,a['rf']*1000,field,cmap='RdBu_r',norm=TwoSlopeNorm(0,-lim,lim),shading='flat')
                ax.set(xlabel='Axial z (mm)',ylabel='Radius r (mm)',title=f'SST minus laminar, t={t:.2f} s')
                ax.set_aspect('equal')
                fig.colorbar(im,ax=ax,label=unit)
                fig.tight_layout()
                fig.savefig(out/f'{key}-difference-{i}.png',dpi=150)
                plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('stepped-results'))
    parser.add_argument('--case', action='append')
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    for mode in CASE['models']:
        for n, dt in [(8, .01), (16, .01), (32, .01), (64, .01), (16, .02), (16, .005), (32, .005)]:
            if args.case is None or f'{mode}_{n}_{dt:g}' in args.case:
                print(runSteppedCase(CASE, mode, n, dt, args.output, live=args.live, console=not args.quiet)['history'][-1], flush=True)
    if all((args.output / f'{m}_64_0.01.npz').exists() for m in ('laminar', 'sst')):
        plotSteppedDifferences(args.output)
