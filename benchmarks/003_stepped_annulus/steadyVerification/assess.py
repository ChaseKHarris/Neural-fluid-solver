"""Strict scalar gate and independent refinement screen; no false timing claim."""
import json,sys
from pathlib import Path
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'results'
files=sorted(ROOT.rglob('*_ci.json'))
rows=[dict(json.loads(p.read_text()),_file=str(p)) for p in files]
rows=[r for r in rows if not r.get("outletExtension_m",0)]
metrics=['pressureDrop_Pa','peakWallRise_K','wallMeanRise_K','bulkRise_K','rmsVelocity_m_s']
def passes(a,b):
    return all(abs(a[k]-b[k])/max(abs(b[k]),1e-12)<=.01 for k in metrics)
def select(dim,coords):
    return next((r for r in rows if (r['dimension'],r['nr'],r['nz'],r['nt'])==(dim,*coords) and r.get('physicalPassed')),None)
# Independently vary radial and axial resolutions; 3D also varies azimuth.
# 2D final joint refinement is compared against both independent directions.
paths={2:[(8,12,8),(16,12,8),(16,24,8),(24,32,8)],3:[(3,4,8),(6,4,8),(6,8,8),(6,8,12)]}
lines=['# Stepped annulus verification','', '| Model | r/z/theta | nodes | steady solve (s) | physical gates | pressure Pa | peak rise K | message |','|---|---|---:|---:|---|---:|---:|---|']
for r in rows:
    fmt=lambda k: f'{r[k]:.5g}' if k in r else '—'
    lines.append(f"| {r['dimension']}D | {r['nr']}/{r['nz']}/{r['nt']} | {r.get('nodes','—')} | {fmt('solve_s')} | {r.get('physicalPassed',False)} | {fmt('pressureDrop_Pa')} | {fmt('peakWallRise_K')} | {r.get('error','')} |")
candidates={}
for dim,coords in paths.items():
    seq=[select(dim,c) for c in coords]
    ok=all(x is not None for x in seq) and all(passes(a,b) for a,b in zip(seq,seq[1:]))
    candidates[dim]=seq[-1] if ok else None
    lines += ['',f'{dim}D scalar refinement screen: **{"PASS" if ok else "FAIL"}**']
both=all(candidates.values()) and passes(candidates[2],candidates[3])
lines+=['',f'Cross-family scalar screen: **{"PASS" if both else "FAIL"}**']
if both:
    import numpy as np
    from numericalResearch.diagnostics.steppedComparison import compareSteppedFields
    a,b=candidates[2],candidates[3]
    with np.load(Path(a['_file']).with_suffix('.npz')) as two, np.load(Path(b['_file']).with_suffix('.npz')) as three:
        d=compareSteppedFields(two,three,a=.00762,c=.01016,b=.0127,z0=.01016,z1=.01524,L=.0254,nr=b['nr'],nz=b['nz'],nt=b['nt'],stretch=b['stretch'])
    ok=d['velocityL2']<.01 and d['temperatureL2']<.01 and d['excludedVolumeFraction']<.01
    lines+=['',f"Volume field comparison: {d}; {'PASS' if ok else 'FAIL'}"]
else:ok=False
lines+=['',f'QUALIFIED: {"YES" if both and ok else "NO"}','', 'Only after qualification may selected meshes be timed in repeated isolated runs on identical hardware.']
(ROOT/'ASSESSMENT.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
