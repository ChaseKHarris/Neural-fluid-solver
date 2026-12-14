"""Reusable reference/experimental orchestration and plots for heated pipe cases."""
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy import __version__ as scipyVersion
from numericalResearch.solvers.fullyDevelopedPipe import pipeExact, pipeExactProfiles, PipeSettings, reconstructPipeFields
from numericalResearch.diagnostics.convergence import observedOrder, relativeError
from numericalResearch import Model, DevelopedInlet, Water
from numericalResearch.geometry import Cylinder, FluidDomain
from numericalResearch.meshing.radialGrid import RadialGrid, RadialMesh
from numericalResearch.solvers import Boundary
from numericalResearch.diagnostics.progress import SolverProgress

import argparse

# Inputs: SI geometry, mesh resolution, material, solver and sampling.
CASE = {
    "inputs": {"diameter": 0.001, "length": 0.2, "meanVelocity": 0.1, "density": 1000, "viscosity": 0.001, "conductivity": 0.6, "specificHeat": 4180, "heatFlux": 500, "inletBulkTemperature": 293.15},
    "radialCells": [8, 16, 32, 64],
}


SCALARS = ('pressureDrop','massFlow','bulkTemperatureRise','wallToBulkTemperature','nusselt')
FIELDS = ('r','velocity','temperatureRelativeBulk')
REFERENCE_SETTINGS = dict(method='lu',tolerance=1e-9)


def solvePipe(inputs: dict, cells: int, method: str = "lu", tolerance: float = 1e-9,
              *, progress: SolverProgress | None = None) -> dict:
    """Construct the reduced pipe model using explicit geometry, mesh and BCs."""
    geometry = FluidDomain("wall", Cylinder(inputs["diameter"] / 2), inputs["length"])
    liquid = Water(density=inputs["density"], viscosity=inputs["viscosity"],
                   conductivity=inputs["conductivity"], specificHeat=inputs["specificHeat"])
    model = Model(geometry, liquid, progress=progress or SolverProgress(console=False))
    model.generateMesh(RadialMesh(cells))
    model.setBoundaries({
        "inlet": DevelopedInlet(inputs["meanVelocity"], inputs["inletBulkTemperature"]),
        "outlet": Boundary.outlet(0.),
        "wall": Boundary.noSlip(3, heatFlux=inputs["heatFlux"]),
    })
    model.configurePipe(PipeSettings(method=method, tolerance=tolerance))
    return model.steady()


def generateReference(config: dict, *, progress: SolverProgress | None = None) -> dict:
    """Run at least three systematically refined meshes; fail acceptance on bad evidence."""
    # Geometry and discretization.
    inputs = dict(config['inputs'])
    ns = config['radialCells']
    if len(ns)<3 or any(b!=2*a for a,b in zip(ns,ns[1:])):
        raise ValueError('Require at least three factor-of-two refinement levels')
    # Solver and physical conditions.
    exact = pipeExact(**inputs)
    # Integrate the model or solve each refinement level.
    runs = [solvePipe(inputs, n, **REFERENCE_SETTINGS, progress=progress) for n in ns]
    fine = runs[-1]
    coarse = runs[-2]
    # Postprocess and persist numerical evidence.
    summary = [{k:v for k,v in row.items() if k not in FIELDS} for row in runs]
    errors = {k:abs(fine[k]/exact[k]-1) for k in SCALARS}
    orders = {k:observedOrder(coarse[k],fine[k],2) for k in ('velocityL2Error','temperatureL2Error')}
    gci = {}
    for k in ('pressureDrop','wallToBulkTemperature','nusselt'):
        d1 = runs[-3][k]-coarse[k]
        d2 = coarse[k]-fine[k]
        p = observedOrder(abs(d1),abs(d2),2) if d1*d2>0 else None
        gci[k] = dict(order=p, relativeGCI=(1.25*abs(d2/fine[k])/(2**p-1) if p is not None and p>0 else None))
    checks = dict(scalars=all(v<=.005 for v in errors.values()), fields=all(fine[k]<=.001 for k in orders),
                  order=all(1.8<=v<=2.2 for v in orders.values()), monotonic=all(b[k]<a[k] for k in orders for a,b in zip(runs,runs[1:])),
                  gci=all(v['relativeGCI'] is not None and v['relativeGCI']<=.005 for v in gci.values()),
                  residuals=all(max(row['momentumResidual'],row['thermalResidual'])<1e-8 for row in runs),
                  balance=all(max(row['massFlowConstraintError'],row['energyBalanceError'])<1e-10 for row in runs))
    return dict(status='verified_radial_against_exact' if all(checks.values()) else 'not_verified',
                schemaVersion=2, inputs=inputs, settings=REFERENCE_SETTINGS.copy(), exact=exact, refinement=summary,
                finestRelativeErrors=errors, observedOrders=orders, gci=gci, checks=checks, finestRadialField=fine,
                scope='Steady fully developed axisymmetric flow; no axial mesh or time integration. Not general 3D CFD.',
                versions=dict(numpy=np.__version__,scipy=scipyVersion))


def compareExperiment(config: dict, reference: dict, *, cells: int = 16, method: str = 'cg', tolerance: float = 1e-9, repeats: int = 3) -> dict:
    """Compare to frozen accepted reference on candidate cell centers; linear interpolation of finer reference."""
    if reference['status']!='verified_radial_against_exact' or config['inputs']!=reference['inputs']:
        raise ValueError('Reference not accepted or physical inputs differ')
    if repeats<1 or cells>reference['finestRadialField']['cells']:
        raise ValueError('Require positive repeats and candidate no finer than reference')
    inputs=config['inputs']
    times=[]
    for _ in range(repeats):
        start=perf_counter()
        candidate=solvePipe(inputs, cells, method=method, tolerance=tolerance)
        times.append(perf_counter()-start)
    fine=reference['finestRadialField']
    r=np.asarray(candidate['r'])
    w=np.sqrt(RadialGrid(inputs['diameter']/2,cells).weights)
    errors={k:abs(candidate[k]/fine[k]-1) for k in SCALARS}
    errors.update({k:relativeError(w*np.asarray(candidate[k]),w*np.interp(r,fine['r'],fine[k])) for k in FIELDS[1:]})
    return dict(settings=dict(cells=cells,method=method,tolerance=tolerance), relativeErrors=errors,
                medianWallSeconds=float(np.median(times)), timingRepeats=repeats, candidate=candidate,
                alignment='Reference linearly interpolated to candidate centers; area-weighted L2; thermal field relative to bulk. Includes interpolation error.')


def plotStudy(reference: dict, destination: Path, experiment: dict | None = None) -> list[Path]:
    """Save reproducible convergence and physical-field plots; return paths."""
    import matplotlib.pyplot as plt
    destination=Path(destination)
    destination.mkdir(parents=True,exist_ok=True)
    ns=np.array([x['cells'] for x in reference['refinement']])
    rows=reference['refinement']
    inputs=reference['inputs']
    fine=reference['finestRadialField']
    fig,ax=plt.subplots(figsize=(7,4.5))
    for k,label in [('velocityL2Error','Velocity L2'),('temperatureL2Error','Temperature L2')]:
        ax.loglog(ns,[100*x[k] for x in rows],'o-',label=label)
    for k,label in [('pressureDrop','Pressure drop'),('wallToBulkTemperature','Wall-to-bulk temperature')]:
        ax.loglog(ns,[100*abs(x[k]/reference['exact'][k]-1) for x in rows],'s--',label=label)
    ax.loglog(ns,100*rows[0]['velocityL2Error']*(ns[0]/ns)**2,':',label='Second-order slope')
    ax.set(xlabel='Radial cells',ylabel='Relative error (%)',title='Mesh convergence against exact solution')
    ax.grid(True,which='both',alpha=.3)
    ax.legend()
    fig.tight_layout()
    p=destination/'convergence.svg'
    fig.savefig(p)
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,4))
    r=np.linspace(0,inputs['diameter']/2,300)
    ue,Te=pipeExactProfiles(r,inputs)
    for ax,key,exact,label in zip(axes[:2],FIELDS[1:],(ue,Te),('Axial velocity (m/s)','Temperature relative to bulk (K)')):
        ax.plot(r*1e3,exact,label='Exact')
        ax.plot(np.asarray(fine['r'])*1e3,fine[key],'.',label='Reference')
        if experiment:
            c=experiment['candidate']
            ax.plot(np.asarray(c['r'])*1e3,c[key],'x',label='Experimental')
        ax.set(xlabel='Radius (mm)',ylabel=label)
        ax.grid(alpha=.3)
        ax.legend()
    f=reconstructPipeFields(fine,inputs,np.linspace(0,inputs['length'],100))
    axes[2].plot(f['z']*1e3,f['bulkTemperature'],label='Bulk')
    axes[2].plot(f['z']*1e3,f['wallTemperature'],label='Wall')
    axes[2].set(xlabel='Axial position (mm)',ylabel='Temperature (K)')
    axes[2].grid(alpha=.3)
    axes[2].legend()
    fig.tight_layout()
    q=destination/'profiles.svg'
    fig.savefig(q)
    plt.close(fig)
    return [p,q]


def runPipeBenchmark(caseDirectory: Path, outputDirectory: Path, *, regenerate: bool = False, cells: int = 16, method: str = 'cg', tolerance: float = 1e-9) -> tuple[dict, dict]:
    """Thin entry point: never overwrite frozen reference in experimental mode."""
    case=Path(caseDirectory)
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=True)
    config=json.loads((case/'case.json').read_text())
    if regenerate:
        reference=generateReference(config)
        if reference['status']!='verified_radial_against_exact':
            (out/'failed_reference.json').write_text(json.dumps(reference,indent=2)+'\n')
            raise RuntimeError('Reference acceptance failed')
        target=out/'reference.json'
        if target.exists():
            raise FileExistsError(f'Reference already exists: {target}')
        target.write_text(json.dumps(reference,indent=2)+'\n')
    else:
        reference=json.loads((case/'reference.json').read_text())
    experiment=compareExperiment(config,reference,cells=cells,method=method,tolerance=tolerance)
    (out/'comparison.json').write_text(json.dumps(experiment,indent=2)+'\n')
    plotStudy(reference,out,experiment)
    return reference,experiment


def runReference(config: dict, outputDirectory: Path, *, progress: SolverProgress | None = None) -> dict:
    """Generate only a verified reference and its plots; refuse to overwrite an accepted file."""
    out = Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=True)
    target=out/'reference.json'
    if target.exists():
        raise FileExistsError(f'Reference already exists: {target}')
    ref=generateReference(config, progress=progress)
    if ref['status']!='verified_radial_against_exact':
        (out/'failed_reference.json').write_text(json.dumps(ref,indent=2)+'\n')
        raise RuntimeError('Reference acceptance failed')
    target.write_text(json.dumps(ref,indent=2)+'\n')
    plotStudy(ref,out)
    if progress is not None:
        progress.save(out / 'progress.csv')
        figure = progress.plot()
        figure.savefig(out / 'progress.svg')
        import matplotlib.pyplot as plt
        plt.close(figure)
    return ref


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('pipe-reference-new'))
    args = parser.parse_args()
    print(runReference(CASE, args.output, progress=SolverProgress(console=not args.quiet, livePlot=args.live))['status'])
