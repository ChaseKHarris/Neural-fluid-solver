"""Benchmark 003: heated annulus with axial radius changes.

The run file owns the physical inputs, mesh controls, flow controls, time
integration, diagnostics and output. No benchmark-specific code lives in src.
Defaults reproduce the latest periodic 3D benchmark, not an unrestricted
full-circle solve. The numerical model has not passed spatial convergence.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import matplotlib.pyplot as plt

from numericalResearch.geometry import Cylinder, FluidDomain, StructuralDomain
from numericalResearch.geometry.domainProfiles import annularProfile
from numericalResearch import Model, DevelopedInlet, ProjectionSettings
from numericalResearch.geometry import AxisPlane
from numericalResearch.meshing import GradedAnnulusMesher, Mesh2D, Mesh3D, SurfaceSeed
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.materials import Water
from numericalResearch.solvers import Boundary, Laminar, SST


def run(
    level: int,
    angular: int,
    mode: str,
    dt: float,
    endTime: float,
    output: Path,
    *,
    backend: str = "compact",
    dimension: int = 3,
    symmetricDiagonals: bool = True,
    live: bool = False,
    console: bool = True,
) -> dict:
    """Run the chosen 2D, unrestricted 3D or rotationally periodic discretization."""
    if backend not in ("graded", "periodic", "compact"):
        raise ValueError("Unknown backend")
    if dimension not in (2, 3) or (backend != "graded" and dimension != 3):
        raise ValueError("Periodic backends require dimension 3")
    if backend != "graded" and not symmetricDiagonals:
        raise ValueError("Periodic backends require symmetric diagonals")
    if dt <= 0 or endTime <= 0 or abs(round(endTime / dt) * dt - endTime) > 1e-10:
        raise ValueError("Positive timestep must divide the duration")

    # 1. Geometry (metres). Define the solid radius at each axial interval.
    envelope = FluidDomain("outer", Cylinder(0.01270), 0.02540)
    pin = StructuralDomain("pin", Cylinder(0.00762), 0.02540, surfaceName="heated")
    collar = StructuralDomain("collar", Cylinder(0.01016), 0.00508,
                              z0=0.01016, surfaceName="heated")
    geometry = envelope - (pin + collar)
    profile = annularProfile(geometry)

    # 2. Mesh: core spacing, number of inflation layers, and angular divisions.
    meshLevels = {
        0: (0.0020, 1),
        1: (0.0013, 2),
        2: (0.0008, 3),
        3: (0.0004, 4),
        4: (0.0002, 5),
        5: (0.0001, 6),
    }
    coreSpacing, inflationLayers = meshLevels[level]
    mesher = GradedAnnulusMesher(
        coreSpacing=coreSpacing,
        layers=inflationLayers,
        totalThickness=0.00035,
        growth=1.25,
        angularPoints=angular,
        symmetricDiagonals=symmetricDiagonals,
        surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=angular),
                      SurfaceSeed(envelope, circumferentialPoints=angular)) if dimension == 3 else (),
    )

    # 3. Physical inputs. Fixed inlet developed profile, zero outlet modified
    # pressure, no-slip walls, uniform heat flux on the inner wall/shoulders,
    # adiabatic duct, initially stationary interior and uniform temperature.
    liquid = Water(
        density=1000.0,
        viscosity=0.001,
        conductivity=0.6,
        specificHeat=4180.0,
    )
    initialTemperature = 293.15
    heatFlux = 20000.0
    inletMeanVelocity = 0.05

    # 4. Generate the actual mesh and bind its physical boundary conditions.
    start = perf_counter()
    simulation = Model(geometry, liquid, progress=SolverProgress(console=console, livePlot=live))
    if dimension == 2:
        mesh = simulation.generateMesh(Mesh2D(plane=AxisPlane("y", 0.)), mesher)
    else:
        mesh = simulation.generateMesh(
            Mesh3D(periodicStencil=backend != "graded", compact=backend == "compact"),
            mesher,
        )
    simulation.setBoundaries({
        "inlet": DevelopedInlet(inletMeanVelocity, initialTemperature),
        "outlet": Boundary.outlet(0.),
        "heated": Boundary.noSlip(dimension, heatFlux=heatFlux),
        "outer": Boundary.noSlip(dimension),
    })

    # Set the closure and solver controls, independently of mesh generation.
    closure = SST() if mode == "sst" else Laminar()
    settings = ProjectionSettings(
        dt=dt,
        turbulenceIntensity=0.05,
        turbulenceLengthScaleFraction=0.07,
        turbulentPrandtl=0.9,
        pressureStabilization=0.02,
        linearTolerance=1e-10,
        residualTolerance=1e-9,
        iluDropTolerance=1e-3,
        iluFillFactor=8,
        maxLinearIterations=150,
    )
    solver = simulation.configureProjection(closure, settings)
    if backend == "graded":
        r, z = (mesh.radialStations, mesh.axialStations) if dimension == 3 else (np.unique(mesh.points[:, 0]), np.unique(mesh.points[:, 1]))
        nodes = solver.e.n
        cells = len(solver.e.c)
        independentNodes = nodes
        quality = mesh.metrics
    elif backend == "periodic":
        r, z = solver.r, solver.z
        nodes = len(solver.fullPoints)
        cells = len(solver.fullCells)
        independentNodes = solver.n
        quality = solver.quality
    else:
        r, z = solver.r, solver.z
        nodes = solver.fullNodeCount
        cells = solver.fullCount
        independentNodes = solver.n
        quality = solver.quality

    # 5. Time integration and postprocessing choices.
    sampleInterval = 0.1
    steps = round(endTime / dt)
    sampleEvery = max(1, round(sampleInterval / dt))
    history = []
    velocity = []
    temperatureRise = []
    pressure = []
    turbulentK = []
    turbulentOmega = []
    for step in range(steps):
        simulation.step()
        if (step + 1) % sampleEvery == 0 or step + 1 == steps:
            metrics = solver.metrics()
            history.append(metrics)
            if backend == "periodic":
                u, t, p = solver.fullFields()
            else:
                u, t, p = solver.u, solver.T, solver.p
            velocity.append(u.copy())
            temperatureRise.append(t.copy())
            pressure.append(p.copy())
            if backend == "compact":
                turbulentK.append(solver.k.copy())
                turbulentOmega.append(solver.omega.copy())
            print(metrics, flush=True)

    # 6. Save fields in the native mesh representation for this backend.
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    if backend == "graded":
        suffix = "_symmetric" if symmetricDiagonals else ""
        name = f"{dimension}d_{level}_{mode}_{dt:g}{suffix}"
        meshArrays = dict(points=solver.e.p, cells=solver.e.c)
    elif backend == "periodic":
        name = f"L{level}_A{angular}_{mode}_{dt:g}"
        meshArrays = dict(points=solver.fullPoints, cells=solver.fullCells)
    else:
        name = f"L{level}_A{angular}_{mode}_{dt:g}"
        meshArrays = dict(
            points=solver.repPoints,
            k=turbulentK,
            omega=turbulentOmega,
            mass=solver.mass,
            angular=angular,
            stencilPoints=solver.e.p,
            stencilCells=solver.e.c,
            periodicMap=solver.map,
            representativeIds=solver.mid,
        )
    np.savez_compressed(
        output / f"{name}.npz",
        r=r,
        z=z,
        times=[record["t"] for record in history],
        velocity=velocity,
        T=temperatureRise,
        p=pressure,
        initialTemperature=initialTemperature,
        **meshArrays,
    )
    summary = {
        "backend": backend,
        "dim": dimension,
        "level": level,
        "angular": angular if dimension == 3 else 0,
        "symmetric": symmetricDiagonals,
        "mode": mode,
        "dt": dt,
        "endTime": endTime,
        "sampleInterval": sampleInterval,
        "initialTemperature": initialTemperature,
        "heatFlux": heatFlux,
        "inletMeanVelocity": inletMeanVelocity,
        "geometry": {
            "outerRadius": profile.outerRadius,
            "axialStations": profile.axialStations,
            "innerRadii": profile.innerRadii,
        },
        "fullNodes": nodes,
        "cells": cells,
        "independentNodes": independentNodes,
        "quality": quality,
        "meshSettings": {
            "coreSpacing": coreSpacing,
            "inflationLayers": inflationLayers,
            "totalThickness": mesher.totalThickness,
            "growth": mesher.growth,
        },
        "fluid": {
            "density": liquid.density,
            "viscosity": liquid.viscosity,
            "conductivity": liquid.conductivity,
            "specificHeat": liquid.specificHeat,
        },
        "flowSettings": {key: value for key, value in flowControls.items() if key != "liquid"},
        "history": history,
        "seconds": perf_counter() - start,
    }
    if backend == "compact":
        summary.update(
            maxRelativeLinearResidual=solver.linearResidual,
            luFallbacks=solver.fallbacks,
            solveCalls=solver.solveCalls,
            linearSettings=compactLinearControls,
        )
    elif backend == "graded":
        summary.update(
            points=nodes, radial=len(r)-1, axial=len(z)-1,
            firstHeight=mesher.totalThickness/np.sum(mesher.growth**np.arange(inflationLayers)),
            layers=inflationLayers, volume=solver.e.mass.sum(),
            heatedArea=solver.weights["heated"].sum(), heat=heatFlux,
        )
    (output / f"{name}.json").write_text(json.dumps(summary, indent=2) + "\n")

    # 7. Plot selected figures of merit directly from the computed history.
    times = [record["t"] for record in history]
    plots = {
        "dp": "Pressure drop (Pa)",
        "bulkRise": "Outlet bulk temperature rise (K)",
        "wallMean": "Mean heated-wall temperature rise (K)",
        "wallMax": "Peak heated-wall temperature rise (K)",
        "massError": "Relative global volume flux error",
    }
    for field, label in plots.items():
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(times, [record[field] for record in history], marker="o")
        ax.set(xlabel="Time (s)", ylabel=label, title=name)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(output / f"{name}-{field}.svg")
        plt.close(fig)
    simulation.results.saveProgress(output, prefix=name + '-')
    return summary


def main() -> None:
    """Select one study level and closure from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=["compact", "periodic", "graded"], default="compact")
    parser.add_argument("--dimension", type=int, choices=[2, 3], default=3)
    parser.add_argument("--level", type=int, choices=range(6), default=4)
    parser.add_argument("--angular", type=int)
    parser.add_argument("--symmetric", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--mode", choices=["laminar", "sst"], default="laminar")
    parser.add_argument("--dt", type=float, default=0.02)
    parser.add_argument("--end", type=float, default=1.0)
    parser.add_argument("--output", type=Path, default=Path("step-results"))
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    # The original graded study used these per-level angular counts.
    defaultAngular = [12, 16, 24, 32, 48, 64][args.level] if args.backend == "graded" else 192
    angular = args.angular if args.angular is not None else defaultAngular
    run(args.level, angular, args.mode, args.dt, args.end, args.output,
        backend=args.backend, dimension=args.dimension, symmetricDiagonals=args.symmetric,
        live=args.live, console=not args.quiet)


if __name__ == "__main__":
    main()
