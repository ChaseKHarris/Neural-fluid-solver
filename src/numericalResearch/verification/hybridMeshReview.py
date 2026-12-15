"""Recombine actual phase-aware mesh archives. No steady/transient CFD."""
from pathlib import Path
import json
import numpy as np
from numericalResearch.meshing.hybridSweep import QuadRecombination
from numericalResearch.meshing.hybridPlots import plotHybridPlanes,plotHybridHotspots,plotAssembly,plotCurvature
from numericalResearch.meshing.curvedWall import curvedWallExperiment
from .coolingCase import CoolingCase
from .hybridAssembly import benchmarkAssembly


def review(source: Path,output: Path,case: CoolingCase,levels=("L0","L1","L2","L3")) -> dict:
    output.mkdir(parents=True,exist_ok=True);geometry,pins,wires,*_=case.geometry()
    results=[]
    for level in levels:
        file=source/level/"mesh.npz"
        if not file.is_file():continue
        target=output/level;target.mkdir(exist_ok=True)
        with np.load(file,allow_pickle=False) as a:
            points=a["points"];cells=a["cells"]
            rings=tuple(a[k] for k in sorted(a.files) if k.startswith("ringNodes_"))
            if not rings:raise ValueError("Archive does not retain actual ring node IDs")
            mixed=QuadRecombination().generate(points,cells,rings,a["targetAxes"],a["targetSpacing"])
            row=dict(level=level,**mixed.report)
            print("HYBRID_MESH",level,row["sourcePrisms"],row["hexes"],row["wedges"],row["nodes"],row["reduction"],flush=True)
            plotHybridPlanes(mixed,geometry,target/"hybridPlanes.png")
            plotHybridHotspots(mixed,target/"hybridHotspots3D.png")
            np.savez_compressed(target/"mixedMesh.npz",points=points,wedges=mixed.wedges,hexes=mixed.hexes,
                                sourceWedgeRows=mixed.wedgeSources,sourceHexRows=mixed.hexSources,
                                **{k:a[k] for k in a.files if k.startswith("surface_")})
            if level=="L0":
                row["assembly"]=benchmarkAssembly(cells,mixed)
                print("HYBRID_ASSEMBLY",row["assembly"],flush=True)
                plotAssembly(row["assembly"],target/"assemblyComparison.png")
                faces=np.vstack([a["surface_"+p.name] for p in (*pins,*wires)])
                row["curvature"],linear,curved=curvedWallExperiment(points,faces,geometry)
                print("CURVED_WALL",row["curvature"],flush=True)
                plotCurvature(linear,curved,target/"curvedWall.png")
            results.append(row)
        (output/"study.json").write_text(json.dumps(dict(levels=results,sourceWorkflow=49604054824),indent=2,allow_nan=False))
        render(output,results)
    return dict(levels=results)


def render(output,rows):
    lines=["# Hybrid swept-element feasibility study","",
           "Actual phase-aware source meshes from [workflow 49604054824](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49604054824). No CFD solve.",
           "The same nodes and wall/interface edges are retained. Qualified quad pairs are chosen jointly across all axial intervals. No mixed flow solver is claimed.",
           "", "| Level | Source wedges | Hex8 | Remaining Wedge6 | Total cells | Reduction | Nodes |",
           "|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:lines.append(f'| {r["level"]} | {r["sourcePrisms"]:,} | {r["hexes"]:,} | {r["wedges"]:,} | {r["mixedCells"]:,} | {r["reduction"]:.1%} | {r["nodes"]:,} |')
    for r in rows:
        level=r["level"];lines+=["",f"## {level}","",f"![Actual mixed transverse quality]({level}/hybridPlanes.png)","",f"![Mixed 3D quality hotspots]({level}/hybridHotspots3D.png)",""]
        if "assembly" in r:
            a=r["assembly"];c=r["curvature"]
            lines+=["### Assembly proxy and geometry-only curvature","",f"![Matched scalar assembly]({level}/assemblyComparison.png)","",
                    f"Median assembly ratio (wedge/hybrid): **{a['assemblySpeedup']:.3f}x**. No global DOF reduction; no fluid solver timing.","",
                    f"![Measured Q4/Q8 wall residual]({level}/curvedWall.png)","",
                    f"RMS wall residual: Q4 {c['linear']['rmsUm']:.3g} µm, Q8 {c['quadratic']['rmsUm']:.3g} µm. Midside coordinates are geometry only. No curved volume Jacobian check or solver acceptance."]
    (output/"README.md").write_text("\n".join(lines)+"\n")
