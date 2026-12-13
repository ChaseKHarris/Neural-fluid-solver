"""Thin geometry/mesh verification runner; no CFD solution is implied."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.helicalMeshStudy import runHelicalMeshStudy

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('helical-mesh-results'))
    args=parser.parse_args()
    print(runHelicalMeshStudy(Path(__file__).resolve().parent,args.output)['status'])
