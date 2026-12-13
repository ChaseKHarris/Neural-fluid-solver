"""Reproduce one graded-step case. See README and case.json for study levels."""
import argparse,json
from pathlib import Path
from numericalResearch.benchmarks.gradedStepStudy import runGradedStep

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--dimension',type=int,choices=[2,3],required=True);p.add_argument('--level',type=int,choices=range(6),required=True);p.add_argument('--mode',choices=['laminar','sst'],required=True);p.add_argument('--dt',type=float,default=.02);p.add_argument('--symmetric',action='store_true');p.add_argument('--output',type=Path,default=Path('graded-results'));a=p.parse_args()
    cfg=json.loads((Path(__file__).parent/'case.json').read_text())
    print(runGradedStep(cfg,a.dimension,a.level,a.mode,a.dt,a.output,a.symmetric)['history'][-1])
