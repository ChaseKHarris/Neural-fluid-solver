"""Thin geometry/mesh verification runner; no CFD solution is implied."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.helicalMeshStudy import runHelicalMeshStudy
from numericalResearch.benchmarks.adaptiveMeshStudy import runAdaptiveMeshStudy

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('helical-mesh-results'))
    parser.add_argument('--adaptive',action='store_true',help='Run the adaptive and three-axis study instead')
    parser.add_argument('--full-volume',action='store_true',help='Include full-length coarse periodic trial in the adaptive study')
    args=parser.parse_args()
    if args.full_volume and not args.adaptive: parser.error('--full-volume requires --adaptive')
    if args.adaptive:
        print(runAdaptiveMeshStudy(Path(__file__).resolve().parent,args.output,args.full_volume)['status'])
    else:
        print(runHelicalMeshStudy(Path(__file__).resolve().parent,args.output)['status'])
