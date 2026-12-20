"""Run direct independent full-volume field checks on archived solved states."""
import argparse,json
from pathlib import Path
import numpy as np
from numericalResearch.diagnostics.annulusFieldComparison import AnnulusField,compareAnnulusFields

p=argparse.ArgumentParser();p.add_argument('candidate');p.add_argument('other');p.add_argument('--out',required=True);args=p.parse_args()
paths=[Path(args.candidate),Path(args.other)]
meta=[json.loads(f.with_suffix('.json').read_text()) for f in paths]
for m in meta:
    if m.get('status')!='solved' or m.get('sector') or m.get('diagnosticOnly') or not m.get('hydraulicConverged'):
        raise ValueError('Expected independent full-domain steady solutions')
    if m.get('thermalScheme')!='conservative-supg-localdiffusion':
        raise ValueError('Scalar schemes must match')
if any(meta[0][k]!=meta[1][k] for k in ('length_m','heatFlux','outletExtension_m','thermalScheme','thermalTauScale')):
    raise ValueError('Case or scheme mismatch')
with np.load(paths[0]) as a,np.load(paths[1]) as b:
    A,B=AnnulusField(a),AnnulusField(b)
    result=dict(candidate=meta[0]['meshFingerprint'],other=meta[1]['meshFingerprint'],
                bothPhysicalPassed=all(m.get('physicalPassed',False) for m in meta),fieldChecks={})
    for order in (3,4):
        for label,first,second in (('candidateQuadrature',A,B),('otherQuadrature',B,A)):
            result['fieldChecks'][f'{label}-q{order}']=compareAnnulusFields(first,second,order=order,chunk=8192)
    keys=('pressureDrop_Pa','peakWallRise_K','wallMeanRise_K','bulkRise_K','rmsVelocity_m_s','flow_m3s','heatedArea_m2','heatInput_W')
    result['scalarRelativeChanges']={k:abs(meta[0][k]-meta[1][k])/max(abs(meta[0][k]),1e-30) for k in keys}
    result['fullWallGradientErrors']=[m['gradientRelativeL2'] for m in meta]
    result['localDiffusionAbsoluteRowSum_W']=[m['localDiffusion']['correctionAbsoluteRowSum_W'] for m in meta]
    result['fieldAndScalarUnderOnePercent']=all(x<.01 for x in result['scalarRelativeChanges'].values()) and all(max(m['velocityL2'],m['temperatureL2'])<.01 for m in result['fieldChecks'].values())
    # This is one directional interval, not an overall qualification gate.
Path(args.out).write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
