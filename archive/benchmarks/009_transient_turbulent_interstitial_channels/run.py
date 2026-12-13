"""Reusable geometry verification; this does not solve CFD."""
import json
from pathlib import Path
import numpy as np
from scipy import __version__ as scipyVersion
from numericalResearch.geometry.circularBundle import CircularBundle, meshCircularBundle

def runBundleMeshStudy(caseDirectory, outputDirectory):
    cfg=json.loads((Path(caseDirectory)/'case.json').read_text())
    g=CircularBundle(**cfg['geometry'])
    out=Path(outputDirectory)
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for level in cfg['meshLevels']:
        m=meshCircularBundle(g,**level)
        assert m.prisms(0).shape==(len(m.triangles),6)
        assert m.wallQuads(level['axialCells']-1).shape==(len(m.wallEdges),4)
        rows.append(m.metrics)
    result=dict(status='geometry_verified_not_flow_converged',analyticArea=g.area,hydraulicDiameter=g.hydraulicDiameter,levels=rows,versions=dict(numpy=np.__version__,scipy=scipyVersion))
    (out/'meshVerification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("bundle-mesh-results"))
    args = parser.parse_args()
    print(runBundleMeshStudy(Path(__file__).resolve().parent, args.output)["status"])
