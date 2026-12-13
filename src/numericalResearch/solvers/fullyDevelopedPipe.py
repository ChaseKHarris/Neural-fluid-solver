"""Steady fully developed laminar heated circular pipe, SI units.
Radial finite volumes; axial reconstruction is exact for this reduced PDE.
"""
import numpy as np
from scipy.sparse import diags
from numericalResearch.geometry.radial import RadialGrid
from numericalResearch.solvers.linear import solveLinear, jacobiPreconditioner
from numericalResearch.diagnostics.convergence import relativeError


def pipeExact(diameter, length, meanVelocity, density, viscosity, conductivity, specificHeat, heatFlux, inletBulkTemperature):
    R = diameter / 2
    G = 2 * heatFlux / (density * specificHeat * meanVelocity * R)
    return dict(pressureDrop=8*viscosity*meanVelocity*length/R**2,
                massFlow=density*np.pi*R**2*meanVelocity,
                bulkTemperatureRise=G*length, wallToBulkTemperature=11*heatFlux*R/(24*conductivity),
                nusselt=48/11)


def pipeExactProfiles(r, inputs):
    R = inputs['diameter']/2
    s = np.asarray(r)/R
    return (2*inputs['meanVelocity']*(1-s**2),
            inputs['heatFlux']*R/inputs['conductivity']*(s**2-s**4/4-7/24))


def pipeRadialSolve(n, diameter, length, meanVelocity, density, viscosity, conductivity, specificHeat, heatFlux, inletBulkTemperature, *, method='lu', tolerance=1e-9, maxIterations=None):
    """Predict pressure gradient at specified bulk velocity. Same equations for LU/CG/GMRES."""
    inputs = dict(diameter=diameter, length=length, meanVelocity=meanVelocity, density=density,
                  viscosity=viscosity, conductivity=conductivity, specificHeat=specificHeat,
                  heatFlux=heatFlux, inletBulkTemperature=inletBulkTemperature)
    if not all(np.isfinite(x) and x > 0 for x in inputs.values()):
        raise ValueError('Positive finite SI inputs required (heated flow only)')
    grid = RadialGrid(diameter/2, n)
    R, dr, r, a = grid.radius, grid.spacing, grid.centers, grid.weights
    g = grid.faces[1:-1]/dr
    K = diags([-g, np.r_[0,g]+np.r_[g,0], -g], [-1,0,1], format='csr')
    wall = np.zeros(n); wall[-1] = 2*R/dr
    M = K + diags(wall)
    def solve(A,b):
        pre = None if method == 'lu' else jacobiPreconditioner(A)
        return solveLinear(A,b,method=method,preconditioner=pre,rtol=tolerance,maxIterations=maxIterations)
    # Unit forcing solution; scale to the prescribed integrated flow, not analytical gradient.
    momentum = solve(M, a)
    forcing = meanVelocity/(np.dot(momentum.solution,a)/a.sum())
    u = forcing*momentum.solution
    G = 2*heatFlux/(density*specificHeat*meanVelocity*R)
    rhs = -density*specificHeat*G/conductivity*u*a
    rhs[-1] += R*heatFlux/conductivity
    energy = solve(K[1:,1:],rhs[1:])
    T = np.r_[0.,energy.solution]
    thermalResidual = np.linalg.norm(K@T-rhs)/np.linalg.norm(rhs)
    T -= np.dot(u*a,T)/np.dot(u,a)
    Tw = T[-1]+heatFlux*dr/(2*conductivity)
    ue, Te = pipeExactProfiles(r,inputs)
    mf = density*2*np.pi*np.dot(u,a)
    Q = 2*np.pi*R*length*heatFlux
    return dict(cells=n, dr=dr, pressureDrop=float(viscosity*forcing*length), massFlow=float(mf),
                bulkTemperatureRise=float(G*length), wallToBulkTemperature=float(Tw), nusselt=float(heatFlux*diameter/(conductivity*Tw)),
                velocityL2Error=relativeError(np.sqrt(a)*u,np.sqrt(a)*ue), temperatureL2Error=relativeError(np.sqrt(a)*T,np.sqrt(a)*Te),
                momentumResidual=momentum.relativeResidual, thermalResidual=float(thermalResidual),
                massFlowConstraintError=float(abs(mf/(density*np.pi*R**2*meanVelocity)-1)),
                energyBalanceError=float(abs(mf*specificHeat*G*length/Q-1)),
                momentumIterations=momentum.iterations, thermalIterations=energy.iterations,
                r=r.tolist(), velocity=u.tolist(), temperatureRelativeBulk=T.tolist())


def reconstructPipeFields(solution, inputs, z):
    """Reconstruct pressure and temperature along any axial stations (no axial discretization)."""
    z = np.atleast_1d(np.asarray(z,dtype=float)); L = inputs['length']
    if not np.isfinite(z).all() or np.any(z<0) or np.any(z>L):
        raise ValueError('Axial coordinates must lie within pipe')
    bulk = inputs['inletBulkTemperature'] + solution['bulkTemperatureRise']*z/L
    return dict(z=z, pressure=solution['pressureDrop']*(1-z/L), bulkTemperature=bulk,
                wallTemperature=bulk+solution['wallToBulkTemperature'],
                temperature=bulk[:,None]+np.asarray(solution['temperatureRelativeBulk'])[None,:])


def runCase(config):
    """Compatibility entry point for existing callers."""
    from numericalResearch.benchmarks.pipeStudy import generateReference
    return generateReference(config)


if __name__ == '__main__':
    import argparse, json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path); parser.add_argument('output',type=Path)
    args = parser.parse_args()
    result = runCase(json.loads(args.config.read_text()))
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    if result['status'] != 'verified_radial_against_exact':
        raise SystemExit(1)
