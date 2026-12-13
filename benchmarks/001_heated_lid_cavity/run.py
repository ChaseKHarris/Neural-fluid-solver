"""Reproduce Benchmark 001 with the public flow solver; optionally select cases."""
import argparse
import json
from pathlib import Path
from numericalResearch.benchmarks.cavityStudy import runCavityStudy, summarizeCavityStudy

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('cavity-results'))
    p.add_argument('--case',action='append',help='e.g. laminar_24_0.25 or sst_48_0.25')
    p.add_argument('--summarize',action='store_true')
    a=p.parse_args(); cfg=json.loads((Path(__file__).resolve().parent/'case.json').read_text())
    if a.summarize: summarizeCavityStudy(cfg,a.output)
    else: runCavityStudy(cfg,a.output,a.case)
