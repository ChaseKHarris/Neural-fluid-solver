"""Run the preliminary heated annulus study."""
import argparse
import json
from pathlib import Path
from numericalResearch.benchmarks.annulusStudy import runAnnulusCase, plotAnnulusDifferences

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('annulus-results'))
    p.add_argument('--case',action='append')
    a=p.parse_args(); cfg=json.loads((Path(__file__).resolve().parent/'case.json').read_text())
    for name in (a.case or cfg['completedCases']):
        print(name,runAnnulusCase(cfg,name,a.output)['final'],flush=True)
    if all((a.output/f'{m}_medium_0.25.npz').exists() for m in ('laminar','sst')):
        plotAnnulusDifferences(a.output)
