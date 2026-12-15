"""Mesh-only study for reference geometries; deliberately imports no CFD solver."""
from dataclasses import asdict
from pathlib import Path
from time import perf_counter
import gc
import json
import numpy as np
from numericalResearch.meshing.gapResolution import gapAudit
from numericalResearch.meshing.gapPlots import plotGapPlanes,plotGapCounts
from numericalResearch.meshing.targetMeshPlots import (plotMetricPlanes,plotMetricHotspots,
    plotQualityDistributions,plotInflationDetail,plotMeshTrends,plotWireTriangleAngles,plotStaggerComparison,plotTransitionComparison,plotPhaseRingComparison,plotLocalSwirl)
from .coolingCase import CoolingCase,meshCandidates
from numericalResearch.meshing.triangleAngles import meshTriangleAudit


def writeJson(path: Path,data: dict) -> None:
    tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(data,indent=2,allow_nan=False));tmp.replace(path)


def renderReadme(folder: Path,report: dict) -> None:
    lines=["# Targeted mesh-only study","",
        "**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.",
        "", "| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|"]
    def fmt(x):return "—" if x is None else f"{x:.5g}" if isinstance(x,float) else str(x)
    for r in report["levels"]:
        q=r.get("quality",{});gap=r.get("gapAudit",{})
        vals=(r["level"],r.get("cells"),r.get("nodes"),r.get("stations"),q.get("quality",{}).get("min"),
            q.get("metricQuality",{}).get("min"),q.get("scaledJacobian",{}).get("min"),q.get("skewness",{}).get("max"),
            r.get("wallResidualUm"),f'{gap.get("targetsMet",0)}/{gap.get("probeCount",0)}',r.get("meshAccepted"))
        lines.append("| "+" | ".join(map(fmt,vals))+" |")
    lines+=["","The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. Ring prism reference columns now start on a same-row edge, consistently for every stagger variant; scaled Jacobian and Jacobian nonorthogonality are reference-orientation dependent and not directly comparable to the older diagonal-first ordering. Determinant, mean ratio and physical internal angles are invariant. No thermal convergence or wall-normal y+ qualification is claimed.",""]
    if (folder/"qualityTrends.png").exists():lines+=["## Mesh refinement quality trends","","![Mesh quality versus cell count](qualityTrends.png)",""]
    for r in report["levels"]:
        name=r["level"];lines+=[f"## {name}",""]
        if r.get("error"):lines+=[f"Generation/plot error: {r['error']}",""]
        if "rings" in r:
            lines+=["| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |","|---|---:|---:|---:|---:|"]
            for p in r["rings"]:lines.append(f'| {p["pin"]} | {p["angularPoints"]} | {p["radialRows"]} | {p["normalBlend"]:.2f} | {p.get("rowStagger",0):.2f} / {p.get("inflationStagger",0):.2f} |')
            lines.append("")
        if r.get("ringSearch"):
            entries=[(name,next((v["transitionComparison"] for v in reversed(a) if "transitionComparison" in v),[])) for name,a in r["ringSearch"].items()]
            if any(a for _,a in entries):
                lines+=["| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |",
                         "|---|---:|---:|---:|---:|---:|---:|---|"]
                for pin,trials in entries:
                    for v in trials:
                        lines.append(f'| {pin} | {v["iterations"]} | {v["contourBlend"]} | {v.get("displacementBlend",1.)} | {fmt(v["minimumTransitionQuality"])} | {fmt(v["transitionQualityP01"])} | {fmt(v["sampledMetricQuality"])} | {v.get("selected",False)} |')
                lines.append("")
        if r.get("ringSearch"):
            for pin,search in r["ringSearch"].items():
                trials=next((a["phaseRingComparison"] for a in reversed(search) if "phaseRingComparison" in a),[])
                if not trials:continue
                lines+=["",f"**{pin}: phase-aware topology trials**","","| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |",
                        "|---|---:|---:|---:|---:|---:|---:|---|"]
                for v in trials:
                    lines.append("| "+" | ".join(map(fmt,[v["phaseArc"],v["phaseTransition"],v["normalBlend"],v.get("minInflationQuality"),
                        v.get("minTransitionQuality"),v.get("sampledMetricQuality"),None if "wallChordError" not in v else v["wallChordError"]*1e6,v.get("selected",False)]))+" |")
                lines.append("")
        if r.get("triangleAngles"):
            lines+=["| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |",
                     "|---|---:|---:|---:|"]
            for region,a in r["triangleAngles"].items():
                lines.append(f'| {region} | {fmt(a["physical"].get("minimumAngleP01"))} | {fmt(a["metric"].get("minimumAngleP01"))} | {fmt(a["metric"].get("nearlyEquilateralFraction"))} |')
            lines.append("")
        if r.get("inflation"):
            lines+=["| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |",
                "|---|---:|---:|---:|---:|---:|"]
            def um(x):return fmt(None if x is None else x*1e6)
            for p in r["inflation"]:
                lines.append(f'| {p["requestedSurface"]} | {p["layers"]} | {um(p["firstHeight"])} | {um(p.get("actualFirstHeightMin"))} – {um(p.get("actualFirstHeightMax"))} | {um(p["totalThickness"])} | {um(p.get("actualThicknessMin"))} – {um(p.get("actualThicknessMax"))} |')
            lines.append("")
        for file,title in (("gapPlanes.png","Actual transverse planes and smallest gaps"),("inflationDetail.png","Near-wall node placement"),
            ("wireTriangleAngles.png","Wire-relative physical and metric triangle angles"),("staggerComparison.png","Matched-count row offset comparison"),("transitionComparison.png","Matched-count transition strip optimization"),("phaseRingComparison.png","Phase-aware topology trials"),("localSwirl.png","Actual local helical node trajectories"),("metricPlanes.png","Physical and metric quality, Jacobian, skew and aspect"),("hotspots3D.png","3D quality hotspots"),
            ("axialQuality.png","Axial quality distributions"),("gapCounts.png","Actual gap interval measurements")):
            if (folder/name/file).is_file():lines+=[f"### {title}","",f"![{title}]({name}/{file})",""]
    (folder/"README.md").write_text("\n".join(lines)+"\n")


def runMeshStudy(case: CoolingCase,output: Path,*,levels=None) -> dict:
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if (output/"study.json").exists():raise RuntimeError("Choose a fresh mesh-only output directory")
    levels=tuple(meshCandidates(case) if levels is None else levels)
    geometry,*_=case.geometry()
    report=dict(case=asdict(case),mode="meshOnly",levels=[])
    for name,settings in levels:
        folder=output/name;folder.mkdir(exist_ok=True);start=perf_counter();mesh=None
        row=dict(level=name,settings=asdict(settings),meshAccepted=False)
        try:
            mesh=settings.generate(geometry)
            values=mesh.targetQualityValues
            row.update(cells=mesh.cellCount,nodes=mesh.nodeCount,stations=mesh.metrics["axialStations"],
                wallResidualUm=mesh.metrics["wallCentroidResidualMax"]*1e6,quality=mesh.metrics["targetMeshQuality"],
                meshAccepted=bool(mesh.metrics["qualityTargetMet"]),rings=mesh.metrics["ringDesign"],
                inflation=mesh.metrics["inflationZones"],coreQuality=mesh.metrics["coreQuality"],
                prismReferenceOrientation=mesh.metrics.get("prismReferenceOrientation"),
                axialQualitySearch=mesh.metrics["axialQualitySearch"],ringSearch=mesh.metrics["ringSearch"])
            print("TARGET_MESH",name,row["cells"],row["nodes"],row["meshAccepted"],row["quality"]["quality"]["min"],
                row["quality"]["metricQuality"]["min"],row["quality"]["scaledJacobian"]["min"],row["wallResidualUm"],flush=True)
            row["triangleAngles"]=meshTriangleAudit(mesh,geometry)
            row["gapAudit"]=gapAudit(mesh,geometry,settings.gapTarget)
            # Plot actual generated mesh even when it fails a shape gate.
            plotGapPlanes(mesh,row["gapAudit"],folder/"gapPlanes.png")
            plotGapCounts(row["gapAudit"],folder/"gapCounts.png")
            plotInflationDetail(mesh,geometry,folder/"inflationDetail.png")
            plotWireTriangleAngles(mesh,geometry,folder/"wireTriangleAngles.png")
            plotStaggerComparison(row["ringSearch"],folder/"staggerComparison.png")
            plotTransitionComparison(row["ringSearch"],folder/"transitionComparison.png")
            plotPhaseRingComparison(row["ringSearch"],folder/"phaseRingComparison.png")
            plotLocalSwirl(mesh,geometry,folder/"localSwirl.png")
            plotMetricPlanes(mesh,values,folder/"metricPlanes.png")
            row["hotspots"]=plotMetricHotspots(mesh,values,folder/"hotspots3D.png")
            plotQualityDistributions(mesh,values,folder/"axialQuality.png")
            # Raw mesh saved separately, not copied to the published README.
            np.savez_compressed(folder/"mesh.npz",points=mesh.points,cells=mesh.cells,
                targetAxes=mesh.targetMetricAxes,targetSpacing=mesh.targetMetricSpacing,
                **{f"ringNodes_{i}":ids for i,ids in enumerate(mesh.targetRingNodeIds)},
                **{f"surface_{key}":mesh.surface(key).facets for key in mesh.surfaceNames})
        except (RuntimeError,ValueError,MemoryError,ImportError) as exc:
            row["error"]=str(exc)
            print("TARGET_MESH_ERROR",name,type(exc).__name__,str(exc),flush=True)
        finally:
            row["seconds"]=perf_counter()-start
            report["levels"].append(row);writeJson(output/"study.json",report)
            plotMeshTrends(report["levels"],output/"qualityTrends.png");renderReadme(output,report)
            mesh=None;gc.collect()
    return report
