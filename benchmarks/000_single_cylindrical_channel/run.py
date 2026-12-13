"""Thin case runner: source owns all geometry, solver, verification and plotting."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.pipeStudy import runPipeBenchmark

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('pipe-results'))
    parser.add_argument('--regenerate-reference',action='store_true')
    parser.add_argument('--cells',type=int,default=16)
    parser.add_argument('--method',choices=['lu','cg','gmres'],default='cg')
    parser.add_argument('--tolerance',type=float,default=1e-9)
    args=parser.parse_args()
    reference,experiment=runPipeBenchmark(Path(__file__).resolve().parent,args.output,regenerate=args.regenerate_reference,cells=args.cells,method=args.method,tolerance=args.tolerance)
    print(reference['status'],experiment['relativeErrors'])
