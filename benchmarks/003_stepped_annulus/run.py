"""Run the executed stepped-annulus study (four meshes, three time levels)."""
import argparse,json
from pathlib import Path
from numericalResearch.benchmarks.steppedAnnulusStudy import runSteppedCase,plotSteppedDifferences

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=Path('stepped-results'));p.add_argument('--case',action='append')
    a=p.parse_args();cfg=json.loads((Path(__file__).parent/'case.json').read_text())
    cases=[(mode,n,dt) for mode in cfg['models'] for n,dt in [(8,.01),(16,.01),(32,.01),(64,.01),(16,.02),(16,.005),(32,.005)]]
    for mode,n,dt in cases:
        if a.case is None or f'{mode}_{n}_{dt:g}' in a.case:print(runSteppedCase(cfg,mode,n,dt,a.output)['history'][-1],flush=True)
    if all((a.output/f'{m}_64_0.01.npz').exists() for m in ('laminar','sst')):plotSteppedDifferences(a.output)
