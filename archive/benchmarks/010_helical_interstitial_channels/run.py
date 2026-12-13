"""Thin flow benchmark geometry and prism mesh screening runner."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.seededFlowMeshStudy import runSeededFlowMeshStudy
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',type=Path,default=Path('flow-mesh-results')); a=p.parse_args()
    print(runSeededFlowMeshStudy(Path(__file__).resolve().parent,a.output)['status'])
