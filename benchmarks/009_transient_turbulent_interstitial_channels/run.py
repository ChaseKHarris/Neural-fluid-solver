"""Geometry verification only; turbulent transient solver pending."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.bundleMeshStudy import runBundleMeshStudy

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('bundle-mesh-results'))
    args=parser.parse_args()
    print(runBundleMeshStudy(Path(__file__).resolve().parent,args.output)['status'])
