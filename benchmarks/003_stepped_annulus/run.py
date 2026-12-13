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

from numericalResearch.geometry import annularDomain
from numericalResearch.meshing import GradedAnnulusMesher
from numericalResearch.solvers import Liquid
from numericalResearch.solvers.compactPeriodicPrismFlow import CompactPeriodicPrismFlow


def run(
    level: int,
    angular: int,
    mode: str,
    dt: float,
    endTime: float,
    output: Path,
) -> dict:
    """Construct, discretize, solve and postprocess one explicit benchmark case."""

    # 1. Geometry (metres). Define the solid radius at each axial interval.
    geometry = annularDomain(
        innerRadius=0.00762,
        outerRadius=0.01270,
        length=0.02540,
        radiusChanges=(
            (0.01016, 0.01016),
            (0.01524, 0.00762),
        ),
    )

    # 2. Mesh: core spacing, number of inflation layers, and angular divisions.
    meshLevels = {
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
        symmetricDiagonals=True,
    )

    # 3. Physical inputs. Fixed inlet developed profile, zero outlet modified
    # pressure, no-slip walls, uniform heat flux on the inner wall/shoulders,
    # adiabatic duct, initially stationary interior and uniform temperature.
    liquid = Liquid(
        density=1000.0,
        viscosity=0.001,
        conductivity=0.6,
        specificHeat=4180.0,
    )
    initialTemperature = 293.15
    heatFlux = 20000.0
    inletMeanVelocity = 0.05

    # 4. Solver controls. The compact backend constructs the repeating mesh
    # stencil from mesher and geometry; it does not allocate the full volume.
    start = perf_counter()
    solver = CompactPeriodicPrismFlow(
        geometry,
        mesher,
        mode=mode,
        dt=dt,
        heat=heatFlux,
        speed=inletMeanVelocity,
        liquid=liquid,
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

    # 5. Time integration and postprocessing choices.
    sampleInterval = 0.1
    if dt <= 0 or endTime <= 0 or abs(round(endTime / dt) * dt - endTime) > 1e-10:
        raise ValueError("Positive timestep must divide the duration")
    steps = round(endTime / dt)
    sampleEvery = max(1, round(sampleInterval / dt))
    history = []
    velocity = []
    temperatureRise = []
    pressure = []
    turbulentK = []
    turbulentOmega = []
    for step in range(steps):
        solver.step()
        if (step + 1) % sampleEvery == 0 or step + 1 == steps:
            metrics = solver.metrics()
            history.append(metrics)
            velocity.append(solver.u.copy())
            temperatureRise.append(solver.T.copy())
            pressure.append(solver.p.copy())
            turbulentK.append(solver.k.copy())
            turbulentOmega.append(solver.omega.copy())
            print(metrics, flush=True)

    # 6. Save compact nodal fields, topology, mesh quality and metadata.
    output.mkdir(parents=True, exist_ok=True)
    name = f"L{level}_A{angular}_{mode}_{dt:g}"
    np.savez_compressed(
        output / f"{name}.npz",
        points=solver.repPoints,
        r=solver.r,
        z=solver.z,
        times=[record["t"] for record in history],
        velocity=velocity,
        T=temperatureRise,
        p=pressure,
        k=turbulentK,
        omega=turbulentOmega,
        mass=solver.mass,
        angular=angular,
        stencilPoints=solver.e.p,
        stencilCells=solver.e.c,
        periodicMap=solver.map,
        representativeIds=solver.mid,
        initialTemperature=initialTemperature,
    )
    summary = {
        "level": level,
        "angular": angular,
        "mode": mode,
        "dt": dt,
        "endTime": endTime,
        "sampleInterval": sampleInterval,
        "initialTemperature": initialTemperature,
        "heatFlux": heatFlux,
        "inletMeanVelocity": inletMeanVelocity,
        "geometry": {
            "outerRadius": geometry.outerRadius,
            "axialStations": geometry.axialStations,
            "innerRadii": geometry.innerRadii,
        },
        "fullNodes": solver.fullNodeCount,
        "cells": solver.fullCount,
        "independentNodes": solver.n,
        "quality": solver.quality,
        "history": history,
        "seconds": perf_counter() - start,
        "maxRelativeLinearResidual": solver.linearResidual,
        "luFallbacks": solver.fallbacks,
        "solveCalls": solver.solveCalls,
    }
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
    return summary


def main() -> None:
    """Select one study level and closure from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[2, 3, 4, 5], default=4)
    parser.add_argument("--angular", type=int, default=192)
    parser.add_argument("--mode", choices=["laminar", "sst"], default="laminar")
    parser.add_argument("--dt", type=float, default=0.02)
    parser.add_argument("--end", type=float, default=1.0)
    parser.add_argument("--output", type=Path, default=Path("step-results"))
    args = parser.parse_args()
    run(args.level, args.angular, args.mode, args.dt, args.end, args.output)


if __name__ == "__main__":
    main()
