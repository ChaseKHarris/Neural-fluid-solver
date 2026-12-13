"""Generate reference evidence only. All numerical code lives in src."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.pipeStudy import runReference

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('pipe-reference-new'))
    args=parser.parse_args()
    print(runReference(Path(__file__).resolve().parent,args.output)['status'])
