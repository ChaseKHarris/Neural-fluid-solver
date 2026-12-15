"""Write a self-contained measured mesh/steady result README, no invented figures."""
from pathlib import Path
import json
import shutil


def publishReview(source,destination):
    source=Path(source);destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    study=json.loads((source/"study.json").read_text())
    shutil.copyfile(source/"study.json",destination/"study.json")
    lines=["# Measured mesh convergence and quality review","",
           f"Status: **{study.get('status','incomplete')}**. Selected level: {study.get('selected') or 'none'}.",
           "","Only generated plots and measured values are included. Missing/failed candidates are not treated as converged.",
           "","| Level | Cells | Min prism q | Gap target | Min measured intervals | Probes meeting target | Steady accepted | Peak wall rise (K) |",
           "|---|---:|---:|---:|---:|---:|---|---:|"]
    def fmt(v):return "—" if v is None else f"{v:.5g}" if isinstance(v,float) else str(v)
    for row in study["steady"]:
        m=row.get("mesh",{});a=row.get("meshResolution",{})
        lines.append("| "+" | ".join(map(fmt,[row["level"],m.get("cells"),m.get("minQuality"),a.get("targetCells"),
            a.get("minimumIntervals"),f'{a.get("targetsMet",0)}/{a.get("probeCount",0)}',row.get("accepted"),row.get("peakWallRiseK")]))+" |")
    lines.extend(["","A gap interval is a line/mesh-cell intersection, not necessarily a node lying on the line. Inflation dimensions below are achieved radial targets; true wall-normal y+ qualification is separate. High-quality cells omitted in the 3D figures remain in the solver.",""])
    if (source/"meshConvergence.png").exists():
        shutil.copyfile(source/"meshConvergence.png",destination/"meshConvergence.png")
        lines.extend(["## Steady convergence","", "![Steady mesh convergence](meshConvergence.png)",""])
    for row in study["steady"]:
        level=row["level"]; lines.extend([f"## {level}",""])
        if row.get("error"):lines.extend([f"Failure: {row['error']}",""])
        a=row.get("meshResolution",{})
        if a.get("inflationZones"):
            lines.extend(["| Surface | Rows requested | First height requested (µm) | Actual radial first height min–max (µm) | Total requested (µm) | Actual radial thickness min–max (µm) | Blend |",
                "|---|---:|---:|---:|---:|---:|---:|"])
            def micron(v):return fmt(None if v is None else v*1e6)
            for z in a["inflationZones"]:
                lines.append("| "+" | ".join(map(str,[z["requestedSurface"],z.get("layers","—"),micron(z.get("firstHeight")),
                    micron(z.get("actualFirstHeightMin"))+" – "+micron(z.get("actualFirstHeightMax")),
                    micron(z.get("totalThickness")),micron(z.get("actualThicknessMin"))+" – "+micron(z.get("actualThicknessMax")),
                    fmt(z.get("retainedInflationBlend"))]))+" |")
            lines.append("")
        for filename,title in (("gapPlanes.png","Actual 2D node planes and gap probes"),("poorCells3D.png","3D poor-quality cells only"),
                ("gapCounts.png","Gap resolution vs physical gap width"),("velocityProfiles.png","Steady velocity and vorticity"),("wallMaps.png","Steady wire-relative wall cooling")):
            p=source/level/filename
            if p.exists():
                folder=destination/level;folder.mkdir(exist_ok=True)
                shutil.copyfile(p,folder/filename)
                lines.extend([f"### {title}","",f"![{title}]({level}/{filename})",""])
    (destination/"README.md").write_text("\n".join(lines)+"\n")
