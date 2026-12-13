"""Thin runner for the independent mesh-quality benchmark."""
import argparse
from pathlib import Path
from numericalResearch.benchmarks.planarSeedStudy import runPlanarSeedStudy
from numericalResearch.benchmarks.meshQualityStudy import runMeshQualityStudy,runInflationStudy,runSeededStudy
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',type=Path,default=Path('mesh-quality-results')); p.add_argument('--full',action='store_true'); p.add_argument('--inflation',action='store_true'); p.add_argument('--seeded',action='store_true'); p.add_argument('--planar',action='store_true'); a=p.parse_args(); case=Path(__file__).resolve().parent
    if a.planar: runPlanarSeedStudy(case,a.output)
    elif a.seeded: runSeededStudy(case,a.output)
    elif a.inflation: runInflationStudy(case,a.output)
    else: runMeshQualityStudy(case,a.output,a.full)
