"""Reproducible mesh/geometry experiments on measured source arrays."""
from pathlib import Path
from dataclasses import asdict
import json
import numpy as np
from numericalResearch.geometry.domainProfiles import bundleProfile
from numericalResearch.meshing.curvedVolume import CurvedWedgeMap,analyticScrewAudit
from numericalResearch.meshing.structuredSweep import StructuredSweep,StructuredStripSettings
from numericalResearch.meshing.hybridPlots import plotHybridPlanes,plotHybridHotspots
from .structuredAssembly import measure
from .coolingCase import CoolingCase


def run(source: Path,output: Path,case: CoolingCase):
    output.mkdir(parents=True,exist_ok=True)
    geometry,pins,wires,*_=case.geometry();g=bundleProfile(geometry)
    report=dict(case=asdict(case),sourceWorkflow=49604054824,mode="mesh-only",trials=[])
    with np.load(source/"L0"/"mesh.npz",allow_pickle=False) as a:
        p=a["points"];c=a["cells"];axes=a["targetAxes"];spacing=a["targetSpacing"]
        rings=tuple(a[k] for k in sorted(a.files) if k.startswith("ringNodes_"))
        faces=np.vstack([a["surface_"+x.name] for x in (*pins,*wires)])
        report["baseline"]=measure(p,c,np.empty((0,8),int))
        print("STRUCTURED_BASE",report["baseline"],flush=True)
        m=CurvedWedgeMap.fromWalls(p,c,faces,geometry)
        report["curvedVolume"]=[]
        for alpha in (0.,1.,.75,.5,.25):
            row=m.check(alpha,resolution=4);row["wall"]=m.wallResidual(faces,geometry,alpha)
            report["curvedVolume"].append(row);print("CURVED_VOLUME",row,flush=True)
        if len(g.pins)==1:
            report["analyticScrew"]=analyticScrewAudit(p,c,g.pins[0].wire.pitchLength,geometry)
            print("SCREW_AUDIT",report["analyticScrew"],flush=True)
        save(output,report)
        for name,settings in (
                ("directKeep",StructuredStripSettings(1.,1.,True,0.)),
                ("direct",StructuredStripSettings(1.,1.,True,.5)),
                ("transition80",StructuredStripSettings(.8,1.,False,0.)),
                ("transition65",StructuredStripSettings(.65,1.,False,0.)),
                ("mixed80",StructuredStripSettings(.8,1.,True,0.)),
                ("mixed65",StructuredStripSettings(.65,1.,True,0.)),
                ("inflation85",StructuredStripSettings(.8,.85,True,0.))):
            row=dict(name=name,settings=asdict(settings))
            try:
                mesh=StructuredSweep(settings).generate(p,c,rings,axes,spacing,geometry,2)
                row.update(mesh.report)
                row["performance"]=measure(mesh.points,mesh.wedges,mesh.hexes)
                folder=output/name;folder.mkdir(exist_ok=True)
                plotHybridPlanes(mesh,geometry,folder/"planes.png")
                plotHybridHotspots(mesh,folder/"hotspots3D.png")
                np.savez_compressed(folder/"mesh.npz",points=mesh.points,wedges=mesh.wedges,hexes=mesh.hexes)
                print("STRUCTURED_TRIAL",name,{k:row[k] for k in ("nodes","hexes","wedges","nodeReduction","minimumMetricQuality","shapeGate")},row["performance"],flush=True)
            except (RuntimeError,ValueError) as exc:
                row["error"]=str(exc);print("STRUCTURED_REJECT",name,str(exc),flush=True)
            report["trials"].append(row);save(output,report)
    return report


def save(output,report):
    (output/"study.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    lines=["# Structured sweep and curved volume research","",
           "Measured L0 phase-aware meshes from workflow 49604054824. No CFD solve. All physical wall and support nodes retained for the structured trials.",
           "The source target metric is sampled from the nearest source strip cell at each axial interval; no fitting to new edges. Positive geometric candidates may still fail the unchanged shape gate.",
           "", "## Curved volume geometry","",
           "| Projection fraction | Nonpositive sampled cells | Minimum sampled determinant | RMS wall residual (µm) |",
           "|---:|---:|---:|---:|"]
    for r in report.get("curvedVolume",[]):
        lines.append(f'| {r["alpha"]} | {r["sampledNonpositiveCells"]} | {r["sampledMinimumDeterminant"]:.4g} | {r["wall"]["rmsUm"]:.3f} |')
    lines+=["","The edge-corrected volume has six solution nodes. Positivity is sampled, not certified. Geometry-only correction is not used in the production solver.",""]
    if "analyticScrew" in report:
        lines+=["## Exact screw geometry, reduced axial stations","","| Axial coarsening | Stations | Nodes | Chord RMS (µm) | Mapped RMS (µm) |","|---:|---:|---:|---:|---:|"]
        for r in report["analyticScrew"]:lines.append(f'| {r["axialFactor"]} | {r["stations"]} | {r["nodes"]} | {r["chordWallRmsUm"]:.3f} | {r["mappedWallRmsUm"]:.3f} |')
        lines+=["","Exact screw integration retains the polygonal transverse contour. It does not demonstrate flow accuracy at reduced axial resolution.",""]
    lines+=["## Variable-count and directly generated quadrilateral strips","","| Trial | Nodes | Hexes | Wedges | Minimum metric q | Gate | Scalar assembly (s) | AMG-CG solve (s) |",
            "|---|---:|---:|---:|---:|---|---:|---:|"]
    b=report["baseline"];lines.append(f'| Source | {b["nodes"]} | 0 | {b["cells"]} | — | — | {b["medianAssemblySeconds"]:.4g} | {b["solveSeconds"]:.4g} |')
    for r in report["trials"]:
        if "performance" not in r:lines.append(f'| {r["name"]} | — | — | — | — | rejected | — | — |');continue
        p=r["performance"];lines.append(f'| {r["name"]} | {r["nodes"]} | {r["hexes"]} | {r["wedges"]} | {r["minimumMetricQuality"]:.4g} | {r["shapeGate"]} | {p["medianAssemblySeconds"]:.4g} | {p["solveSeconds"]:.4g} |')
    lines+=["","CG solves a scalar manufactured discrete linear axial field with end-plane Dirichlet conditions and its implied load; setup and residual are retained in study.json. It is not momentum-pressure solve timing.",""]
    for r in report["trials"]:
        name=r["name"];lines+=["",f"### {name}",""]
        if "error" in r:lines.append("Rejected: "+r["error"]);continue
        lines+=[f"![Measured planes]({name}/planes.png)","",f"![Measured 3D quality hotspots]({name}/hotspots3D.png)"]
    (output/"README.md").write_text("\n".join(lines)+"\n")
