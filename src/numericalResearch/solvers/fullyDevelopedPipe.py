"""Steady fully developed laminar heated circular pipe, SI units.
Radial finite volumes; axial reconstruction is exact for this reduced PDE.
"""
import numpy as np
from scipy.sparse import diags
from numericalResearch.meshing.radialGrid import RadialGrid
from numericalResearch.materials import Liquid
from numericalResearch.diagnostics.progress import SolverProgress
from dataclasses import dataclass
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


def pipeRadialSolve(grid: RadialGrid, diameter: float, length: float, meanVelocity: float, density: float, viscosity: float, conductivity: float, specificHeat: float, heatFlux: float, inletBulkTemperature: float, *, method: str = 'lu', tolerance: float = 1e-9, maxIterations: int | None = None, progress: SolverProgress | None = None) -> dict:
    """Predict pressure gradient at specified bulk velocity. Same equations for LU/CG/GMRES."""
    inputs = dict(diameter=diameter, length=length, meanVelocity=meanVelocity, density=density,
                  viscosity=viscosity, conductivity=conductivity, specificHeat=specificHeat,
                  heatFlux=heatFlux, inletBulkTemperature=inletBulkTemperature)
    if not all(np.isfinite(x) and x > 0 for x in inputs.values()):
        raise ValueError('Positive finite SI inputs required (heated flow only)')
    if not np.isclose(grid.radius, diameter / 2, rtol=1e-12, atol=0):
        raise ValueError('Radial mesh and pipe diameter mismatch')
    n = grid.cells
    if progress is not None:
        progress.begin(0., 0.)
    R, dr, r, a = grid.radius, grid.spacing, grid.centers, grid.weights
    g = grid.faces[1:-1]/dr
    K = diags([-g, np.r_[0,g]+np.r_[g,0], -g], [-1,0,1], format='csr')
    wall = np.zeros(n)
    wall[-1] = 2*R/dr
    M = K + diags(wall)
    def solve(A, b, stage: str):
        pre = None if method == 'lu' else jacobiPreconditioner(A)
        return solveLinear(A,b,method=method,preconditioner=pre,rtol=tolerance,maxIterations=maxIterations, progress=progress, stage=stage)
    # Unit forcing solution; scale to the prescribed integrated flow, not analytical gradient.
    momentum = solve(M, a, 'momentum')
    forcing = meanVelocity/(np.dot(momentum.solution,a)/a.sum())
    u = forcing*momentum.solution
    G = 2*heatFlux/(density*specificHeat*meanVelocity*R)
    rhs = -density*specificHeat*G/conductivity*u*a
    rhs[-1] += R*heatFlux/conductivity
    energy = solve(K[1:,1:], rhs[1:], 'temperature')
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
    z = np.atleast_1d(np.asarray(z,dtype=float))
    L = inputs['length']
    if not np.isfinite(z).all() or np.any(z<0) or np.any(z>L):
        raise ValueError('Axial coordinates must lie within pipe')
    bulk = inputs['inletBulkTemperature'] + solution['bulkTemperatureRise']*z/L
    return dict(z=z, pressure=solution['pressureDrop']*(1-z/L), bulkTemperature=bulk,
                wallTemperature=bulk+solution['wallToBulkTemperature'],
                temperature=bulk[:,None]+np.asarray(solution['temperatureRelativeBulk'])[None,:])



@dataclass(frozen=True)
class PipeSettings:
    """Linear solution options for the reduced steady pipe equations."""
    method: str = "lu"
    tolerance: float = 1e-9
    maxIterations: int | None = None


class FullyDevelopedPipeSolver:
    """Steady radial finite-volume momentum and heat, with axial reconstruction."""
    def __init__(self, mesh: RadialGrid, length: float, liquid: Liquid,
                 speed: float, heatFlux: float, inletTemperature: float,
                 settings: PipeSettings, progress: SolverProgress) -> None:
        self.mesh = mesh
        self.length = length
        self.liquid = liquid
        self.speed = speed
        self.heatFlux = heatFlux
        self.inletTemperature = inletTemperature
        self.settings = settings
        self.progress = progress

    def steady(self) -> dict:
        """Solve on the provided radial mesh, without creating another mesh."""
        return pipeRadialSolve(
            self.mesh, 2 * self.mesh.radius, self.length, self.speed,
            self.liquid.density, self.liquid.viscosity, self.liquid.conductivity,
            self.liquid.specificHeat, self.heatFlux, self.inletTemperature,
            method=self.settings.method, tolerance=self.settings.tolerance,
            maxIterations=self.settings.maxIterations, progress=self.progress,
        )
