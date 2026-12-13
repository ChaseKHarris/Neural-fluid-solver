"""Fully developed laminar circular-pipe verification (SI units). Not 3D CFD."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from numericalResearch.solvers.linear import solveLinear


def pipeExact(diameter, length, meanVelocity, density, viscosity, conductivity, specificHeat, heatFlux, inletBulkTemperature):
    """Fully developed fields; inletBulkTemperature is the bulk, not uniform inlet T."""
    R = diameter / 2
    G = 2 * heatFlux / (density * specificHeat * meanVelocity * R)
    return dict(pressureDrop=8 * viscosity * meanVelocity * length / R**2,
                massFlow=density * np.pi * R**2 * meanVelocity,
                bulkTemperatureRise=G * length,
                wallToBulkTemperature=11 * heatFlux * R / (24 * conductivity),
                nusselt=48 / 11)


def pipeRadialSolve(n, diameter, length, meanVelocity, density, viscosity, conductivity, specificHeat, heatFlux, inletBulkTemperature):
    """Conservative radial finite volume solve; fixed analytical pressure gradient.
    Axial dependence is reconstructed for fully developed flow, not discretized.
    """
    if n < 4:
        raise ValueError('At least four radial cells required')
    R = diameter / 2
    dr = R / n
    faces = np.linspace(0, R, n + 1)
    r = (faces[1:] + faces[:-1]) / 2
    area = np.diff(faces**2) / 2
    conductance = faces[1:-1] / dr
    diagonal = np.r_[0, conductance] + np.r_[conductance, 0]
    K = diags([-conductance, diagonal, -conductance], [-1, 0, 1], format='csr')
    wall = np.zeros(n); wall[-1] = 2 * R / dr
    pressureGradient = 8 * viscosity * meanVelocity / R**2
    u = solveLinear(K + diags(wall), pressureGradient * area / viscosity, method='lu', rtol=1e-8).solution
    U = np.dot(u, area) / area.sum()
    G = 2 * heatFlux / (density * specificHeat * U * R)
    rhs = -density * specificHeat * G / conductivity * u * area
    rhs[-1] += R * heatFlux / conductivity
    # Fix arbitrary temperature datum; all original Neumann balances remain compatible.
    T = np.r_[0., solveLinear(K[1:, 1:], rhs[1:], method='lu', rtol=1e-8).solution]
    thermalResidual = float(np.linalg.norm(K @ T - rhs) / np.linalg.norm(rhs))
    T -= np.dot(u * area, T) / np.dot(u, area)
    wallToBulk = T[-1] + heatFlux * dr / (2 * conductivity)
    exactU = 2 * meanVelocity * (1 - (r/R)**2)
    s = r / R
    exactT = heatFlux * R / conductivity * (s**2 - s**4 / 4 - 7 / 24)
    def error(a, b):
        return float(np.sqrt(np.dot(area, (a-b)**2) / np.dot(area, b**2)))
    return dict(cells=n, dr=dr, pressureDrop=pressureGradient*length,
                massFlow=float(density * 2*np.pi*np.dot(u, area)), bulkTemperatureRise=float(G*length),
                wallToBulkTemperature=float(wallToBulk), nusselt=float(heatFlux*diameter/(conductivity*wallToBulk)),
                velocityL2Error=error(u, exactU), temperatureL2Error=error(T, exactT),
                thermalResidual=thermalResidual, r=r.tolist(), velocity=u.tolist(), temperatureRelativeBulk=T.tolist())


def runCase(config):
    inputs = config['inputs']
    exact = pipeExact(**inputs)
    runs = [pipeRadialSolve(n, **inputs) for n in config['radialCells']]
    keys = ('massFlow', 'bulkTemperatureRise', 'wallToBulkTemperature', 'nusselt')
    summary = [{k:v for k,v in row.items() if k not in ('r','velocity','temperatureRelativeBulk')} for row in runs]
    fine = runs[-1]
    errors = {k:abs(fine[k]/exact[k]-1) for k in keys}
    passed = (all(v < 0.005 for v in errors.values()) and fine['velocityL2Error'] < 0.01
              and fine['temperatureL2Error'] < 0.01 and fine['thermalResidual'] < 1e-8
              and all(b['velocityL2Error'] < a['velocityL2Error'] and b['temperatureL2Error'] < a['temperatureL2Error'] for a,b in zip(runs,runs[1:])))
    return dict(status='verified_radial_against_exact' if passed else 'not_verified', exact=exact, refinement=summary,
                finestRelativeErrors=errors, finestRadialField=fine,
                scope='Fully developed radial verification; not entrance-region or 3D CFD. Pressure gradient prescribed; not an independent pressure-drop prediction.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', type=Path); parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = runCase(json.loads(args.config.read_text()))
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    if result['status'] != 'verified_radial_against_exact':
        raise SystemExit(1)
