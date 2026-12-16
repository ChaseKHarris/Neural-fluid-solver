"""Measured convergence report for the 76.2 mm stepped annulus."""
import json,sys
from pathlib import Path
import numpy as np
from numericalResearch.diagnostics.steppedComparison import compareSteppedFields
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'results'
rows=[]
for p in sorted(ROOT.rglob('*.json')):
    try:r=json.loads(p.read_text())
    except (ValueError,OSError):continue
    if isinstance(r,dict) and abs(r.get('length_m',0)-.0762)<1e-10 and r.get('heatFlux')==20000. and 'dimension' in r:
        rows.append(dict(r,_file=str(p)))
keys=['pressureDrop_Pa','peakWallRise_K','wallMeanRise_K','bulkRise_K','rmsVelocity_m_s']
def select(dim,nr,nz,nt=8,corner=0,method=None,grade=3.5):
    opts=[r for r in rows if r['dimension']==dim and (r['nr'],r['nz'],r['nt'])==(nr,nz,nt) and r.get('cornerLayers',0)==corner and 'peakWallRise_K' in r and r.get('radialStretch')==grade and r.get('axialStretch')==grade and r.get('downstreamSplit')==.01016 and r.get('cornerRatio',.25)==.25 and (method is None or r.get('linearMethod')==method)]
    return opts[-1] if opts else None
def change(a,b):
    if a is None or b is None:return None
    return {k:100*abs(a[k]-b[k])/max(abs(b[k]),1e-15) for k in keys}
def delta(a,b):return change(a,b) or {}
lines=['# Long-outlet convergence (76.2 mm)', '', 'All rows are measured; failed/partial results remain visible. Sector rows use cyclic identification, not an unrestricted 360° solve.', '',
'| Case | Nodes | Peak rise K | Pressure Pa | Bulk rise K | Gradient L2 % | Away from corner % | Heat error % | Min rise K | Solve s | Gates |',
'|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|']
for r in rows:
    fmt=lambda k,m=1:f'{r[k]*m:.6g}' if k in r else '—'
    lines.append(f"| {r['name']} | {r.get('nodes','—')} | {fmt('peakWallRise_K')} | {fmt('pressureDrop_Pa')} | {fmt('bulkRise_K')} | {fmt('gradientRelativeL2',100)} | {fmt('gradientAwayFromCornerL2',100)} | {fmt('energyError',100)} | {fmt('minimumRise_K')} | {fmt('solve_s')} | {r.get('physicalPassed',False)} {r.get('error','')} |")
# Preserve coarse failures for transparency; only the final independent
# refinement paths can establish convergence. A coarse failed interval is
# not a permanent failure once a subsequent independently refined interval passes.
historical=[
('2D radial 48→64 at z64',select(2,48,64),select(2,64,64)),
('2D axial 64→80 at r48',select(2,48,64),select(2,48,80)),
('2D corner 3→5 at r48/z64',select(2,48,64,corner=3),select(2,48,64,corner=5)),
('2D corner 5→6 at r48/z64',select(2,48,64,corner=5),select(2,48,64,corner=6)),
('2D axial 64→80 at corner6',select(2,48,64,corner=6),select(2,48,80,corner=6)),
('3D radial 24→32 at z64',select(3,24,64,method='sector'),select(3,32,64,method='sector')),
('3D axial 40→64 at r32',select(3,32,40,method='sector'),select(3,32,64,method='sector')),
('3D angular 8→12 at r32/z64',select(3,32,64,method='sector'),select(3,32,64,12,method='sector')),
('3D angular 12→16 at r32/z64',select(3,32,64,12,method='sector'),select(3,32,64,16,method='sector')),
('3D corner 0→3 at r32/z64/θ16',select(3,32,64,16,method='sector'),select(3,32,64,16,3,'sector')),
('3D radial 32→48 at corner3',select(3,32,64,16,3,'sector'),select(3,48,64,16,3,'sector')),
('3D corner 3→6 at r32/z64/θ16',select(3,32,64,16,3,'sector'),select(3,32,64,16,6,'sector')),
('3D radial 32→48 at corner6',select(3,32,64,16,6,'sector'),select(3,48,64,16,6,'sector')),
('Full assembly orbit versus cyclic sector (same mesh)',select(3,8,12,method='orbit',grade=2.5),select(3,8,12,method='sector',grade=2.5)),
('Unrestricted LU versus full-volume orbit (same mesh)',select(3,4,6,method='orbit',grade=2.5),select(3,4,6,method='lu',grade=2.5))]
# The selected meshes are fixed in advance of this campaign.
two=select(2,48,80,corner=6)
three=select(3,48,80,16,6,'sector')
required=[
('2D radial 32→48 at z80/corner6',select(2,32,80,corner=6),two),
('2D axial 64→80 at r48/corner6',select(2,48,64,corner=6),two),
('2D corner 5→6 at r48/z64',select(2,48,64,corner=5),select(2,48,64,corner=6)),
('3D radial 32→48 at z80/θ16/corner6',select(3,32,80,16,6,'sector'),three),
('3D axial 64→80 at r48/θ16/corner6',select(3,48,64,16,6,'sector'),three),
('3D angular 12→16 at r48/z80/corner6',select(3,48,80,12,6,'sector'),three),
('3D corner 3→6 at r48/z64/θ16',select(3,48,64,16,3,'sector'),select(3,48,64,16,6,'sector')),
('Full assembly orbit versus cyclic sector (same mesh)',select(3,8,12,method='orbit',grade=2.5),select(3,8,12,method='sector',grade=2.5)),
('Unrestricted LU versus full-volume orbit (same mesh)',select(3,4,6,method='orbit',grade=2.5),select(3,4,6,method='lu',grade=2.5))]
def solveok(r):
    if not r or r.get('error'):return False
    if r.get('dimension')==2:
        return r.get('nonlinearUpdate',float('inf'))<=2e-5 and r.get('linearResidual',float('inf'))<=1e-9 and r.get('thermalResidual',float('inf'))<=1e-9
    return (r.get('hydraulicConverged',False) and r.get('nonlinearUpdate',float('inf'))<=2e-5
            and r.get('linear',{}).get('momentum',{}).get('maximumStrictResidual',float('inf'))<=1e-9
            and r.get('relativeResidual',float('inf'))<=1e-9)
def report_checks(label,comparison):
    lines.extend(['','## '+label,'','| Check | Pressure | Peak | Mean | Bulk | RMS velocity | Status |','|---|---:|---:|---:|---:|---:|---|'])
    checks=[]
    for label,a,b in comparison:
        d=change(a,b);ok=d is not None and max(d.values())<1. and solveok(a) and solveok(b)
        checks.append(ok);lines.append('| '+label+' | '+' | '.join(f'{d[k]:.5g}' if d else '—' for k in keys)+' | '+('PASS' if ok else 'PENDING' if d is None else 'FAIL')+' |')
    return checks
report_checks('Historical refinement differences (diagnostic; % of finer result)',historical)
checks=report_checks('Required final independent refinement differences (% of finer result)',required)
selectedTwo,selectedThree=two,three
# Diagnostic field comparison is useful while the selected pair is missing,
# but it must never qualify in place of the named pair.
if two is None:two=max([r for r in rows if r['dimension']==2 and 'peakWallRise_K' in r],key=lambda r:r['nodes'],default=None)
if three is None:three=max([r for r in rows if r['dimension']==3 and r.get('sector') and 'peakWallRise_K' in r],key=lambda r:r['nodes'],default=None)
fieldok=False
if two and three:
    try:
        with np.load(Path(two['_file']).with_suffix('.npz')) as u,np.load(Path(three['_file']).with_suffix('.npz')) as v:
            d=compareSteppedFields(u,v,a=.00762,c=.01016,b=.0127,z0=.01016,z1=.01524,L=.0762,nr=three['nr'],nz=three['nz'],nt=three['nt'],stretch=three['stretch'],radialStretch=three.get('radialStretch'),axialStretch=three.get('axialStretch'),downstreamSplit=three.get('downstreamSplit'),cornerLayers=three.get('cornerLayers',0),cornerRatio=three.get('cornerRatio',.25),sector=three.get('sector',False))
        fieldok=max(d.values())<.01
        lines+=['',f'## Cross-family diagnostic: {two["name"]} / {three["name"]}',f'Volume-weighted field differences: {d}',f'Scalar differences (%): {delta(two,three)}']
    except Exception as exc:lines+=['',f'Field comparison unavailable: {exc}']
qualified=all(checks) and bool(selectedTwo and selectedThree and solveok(selectedTwo) and solveok(selectedThree) and selectedTwo.get('physicalPassed') and selectedThree.get('physicalPassed') and fieldok and max(delta(selectedTwo,selectedThree).values())<1)
lines+=['',f'QUALIFIED: {"YES" if qualified else "NO"}','', 'Full wall gradient gate remains 1%; the fixed 100 µm corner exclusion is diagnostic only. A sector solve cannot assess non-axisymmetric branches. Timings are not a speedup claim.']
(ROOT/'LONG_ASSESSMENT.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for dim,marker in [(2,'o'),(3,'s')]:
    group=sorted([r for r in rows if r['dimension']==dim and 'peakWallRise_K' in r],key=lambda r:r['nodes'])
    for ax,key,label,factor in zip(axes.flat,['peakWallRise_K','pressureDrop_Pa','gradientRelativeL2','energyError'],['Peak wall rise (K)','Pressure loss (Pa)','Wall gradient relative L2 (%)','Physical energy imbalance (%)'],[1,1,100,100]):
        ax.scatter([r['nodes'] for r in group],[r[key]*factor for r in group],marker=marker,label='2D axisym.' if dim==2 else '3D (full or cyclic)')
        ax.set(xscale='log',xlabel='Actual model nodes',ylabel=label);ax.grid(alpha=.2)
        if key in ('gradientRelativeL2','energyError'):ax.set_yscale('log')
axes[1,0].axhline(1,color='black',ls='--',label='Gate');axes[1,1].axhline(.1,color='black',ls='--')
axes[0,0].legend();fig.suptitle('Measured long-outlet refinement diagnostics (not all qualified)')
fig.savefig(ROOT/'long_convergence.png',dpi=150)
