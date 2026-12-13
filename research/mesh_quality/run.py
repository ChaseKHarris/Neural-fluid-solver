"""Thin runner for the periodic prism mesh-quality benchmark."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.periodicPrismStudy import runPeriodicPrismStudy
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',type=Path,default=Path('periodic-prism-results')); p.add_argument('--dimension',choices=['2','3','both'],default='both'); p.add_argument('--factor',action='append'); p.add_argument('--save-mesh',action='store_true'); a=p.parse_args(); runPeriodicPrismStudy(Path(__file__).resolve().parent,a.output,a.dimension,a.factor,a.save_mesh)
