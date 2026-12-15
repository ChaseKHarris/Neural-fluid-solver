"""Embed measured cooling study figures into the benchmark landing README.

Run from repository root after a local study, or use embedReview after CI
publication. No CFD execution and no edits to the raw numerical archive.
"""
from pathlib import Path
import json
import shutil

ROOT=Path(__file__).resolve().parents[1]
CASES=("008_single_pin_cooling_reference","009_three_pin_cooling_reference")
RESULTS="steadyHighHeatResults"
START="<!-- measured-cooling-results:start -->"
END="<!-- measured-cooling-results:end -->"


def embedReview(caseDir):
    caseDir=Path(caseDir)
    review=caseDir/"review"
    if not (review/"study.json").is_file():
        return False
    study=json.loads((review/"study.json").read_text())
    rows=study["steady"]
    selected=study.get("selected")
    status=study.get("status","incomplete")
    def fmt(value):
        return "—" if value is None else f"{value:.5g}" if isinstance(value,float) else str(value)
    lines=[START,"### Measured steady mesh convergence","",
           f"**Study status:** {status}. **Selected level:** {selected or 'none'}.","",
           "| Level | Prisms | Min quality | Min gap intervals | Steady accepted | Peak wall rise (K) |",
           "|---|---:|---:|---:|---|---:|"]
    for row in rows:
        mesh=row.get("mesh",{}); resolution=row.get("meshResolution",{})
        values=(row["level"],mesh.get("cells"),mesh.get("minQuality"),
                resolution.get("minimumIntervals"),row.get("accepted"),row.get("peakWallRiseK"))
        lines.append("| "+" | ".join(map(fmt,values))+" |")
    lines.append("")
    if (review/"meshConvergence.png").is_file():
        lines.extend(["![Measured steady convergence](review/meshConvergence.png)",""])
    # Prefer the qualified mesh; otherwise show the latest accepted steady
    # candidate, then the latest actual generated mesh. Do not imply acceptance.
    actual=[r for r in rows if (review/r["level"]/"gapPlanes.png").is_file()]
    if actual:
        row=next((r for r in actual if r["level"]==selected),None)
        if row is None: row=next((r for r in reversed(actual) if r.get("accepted")),actual[-1])
        level=row["level"]
        lines.extend([f"### Mesh and fields — {level}",
                      "", "Qualified selected mesh." if selected==level else "Latest available plotted candidate; not a qualified reference.",""])
        for filename,title in (("gapPlanes.png","Actual transverse mesh and gap probes"),
            ("poorCells3D.png","3D lower-quality cells, higher-quality cells transparent"),
            ("gapCounts.png","Measured gap intervals and spacing"),
            ("velocityProfiles.png","Steady velocity and signed axial vorticity"),
            ("wallMaps.png","Wire-relative wall temperature and local cooling")):
            if (review/level/filename).is_file():
                lines.extend([f"![{title}](review/{level}/{filename})",""])
    lines.extend(["[All refinement levels, failures, inflation measurements and figures](review/README.md).","",END])
    readme=caseDir/"README.md"; original=readme.read_text()
    if START in original and END in original:
        text=original.split(START,1)[0]+"\n".join(lines)+original.split(END,1)[1]
    else:
        marker="## 4. Solver results"
        if marker not in original: raise ValueError(f"Missing README section: {readme}")
        text=original.replace(marker,"\n".join(lines)+"\n\n"+marker,1)
    readme.write_text(text)
    return True


def publishLocal(caseDir,results=RESULTS):
    caseDir=Path(caseDir)
    source=caseDir/results/"review"
    if not (source/"study.json").is_file() or not (source/"README.md").is_file():
        print(f"{caseDir.name}: no generated local review; existing gallery unchanged")
        return False
    # Copy only generated review assets, never raw state archives.
    destination=caseDir/"review"
    if destination.exists(): shutil.rmtree(destination)
    shutil.copytree(source,destination)
    return embedReview(caseDir)


if __name__=="__main__":
    for case in CASES:
        print(case,publishLocal(ROOT/case))
