import copy
import json
from pathlib import Path
import numpy as np
import pytest
import runpy
from numericalResearch.solvers.fullyDevelopedPipe import reconstructPipeFields

CASE = Path(__file__).resolve().parents[1] / 'benchmarks' / '000_single_cylindrical_channel'
benchmark = runpy.run_path(str(CASE / 'run.py'))
generateReference = benchmark['generateReference']
compareExperiment = benchmark['compareExperiment']
runPipeBenchmark = benchmark['runPipeBenchmark']


def testReference():
    cfg=json.loads((CASE/'case.json').read_text())
    ref=generateReference(cfg)
    assert ref['status']=='verified_radial_against_exact' and all(ref['checks'].values())
    assert abs(ref['finestRadialField']['pressureDrop']-640)<.2
    assert all(1.8<p<2.2 for p in ref['observedOrders'].values())
    f=reconstructPipeFields(ref['finestRadialField'],cfg['inputs'],[0,.2])
    assert f['pressure'][-1]==0 and np.isclose(f['bulkTemperature'][0],293.15)
    assert f['temperature'].shape==(2,64)


def testComparison():
    cfg=json.loads((CASE/'case.json').read_text())
    ref=generateReference(cfg)
    before=copy.deepcopy(ref)
    result=compareExperiment(cfg,ref,cells=64,method='cg',repeats=1)
    assert max(result['relativeErrors'].values())<1e-7
    assert ref==before
    cfg['inputs']['heatFlux']*=2
    with pytest.raises(ValueError):
        compareExperiment(cfg,ref)


def testRunner(tmp_path):
    ref, exp=runPipeBenchmark(CASE,tmp_path,regenerate=True)
    assert (tmp_path/'reference.json').is_file() and (tmp_path/'convergence.svg').is_file()
    assert (tmp_path/'profiles.svg').is_file() and (tmp_path/'comparison.json').is_file()
    with pytest.raises(FileExistsError):
        runPipeBenchmark(CASE,tmp_path,regenerate=True)
