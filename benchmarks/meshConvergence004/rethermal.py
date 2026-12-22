"""Re-evaluate saved, verified hydraulics without changing their convergence or timing."""
import argparse,json,time
import numpy as np
from types import SimpleNamespace
import run as r
p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('--schemes',default='supg,afc');p.add_argument('--direct-extremum-newton',action='store_true');p.add_argument('--scalar-initializer');p.add_argument('--detector-homotopy',action='store_true');p.add_argument('--detector-smoothing-start',type=float,default=1.e-6);p.add_argument('--detector-globalize',action='store_true');p.add_argument('--detector-resume');a=p.parse_args()
path=r.O/(a.case+'.json');row=json.loads(path.read_text());assert row['hydraulicConverged'] and row['caseHash']==r.CASE
m=r.build(row['family'],row['transverseLevel'],row['nodeIntervals'],row.get('meshPolicy','original'))
d=np.load(r.O/(a.case+'_hydraulic.npz'))
# Platform trigonometric roundoff can differ by an ULP; verify exact
# connectivity hash after restoring the recorded physical coordinates.
assert m.points.shape==d['points'].shape and np.allclose(m.points,d['points'],rtol=0.,atol=1e-15)
m.points=d['points'].copy()
assert m.fingerprint()==row['meshHash']
args=SimpleNamespace(nonlinear_tol=2e-4,maxit=100,pseudo=0,method='lu',pressure='ilu',cycles=4,restart=100,no_reuse=False,direct_fallback=False,assembly='csr',mixed_pressure=row.get('pressureDiscretization')=='mixed')
s,*_=r.setup(m,args);u,p=d['velocity'],d['pressure'];assert np.array_equal(d['points'],m.points),'Saved field coordinates do not match mesh'
if a.direct_extremum_newton:s.extremumDirectNewton=True
s.extremumGlobalize=a.detector_globalize
if a.detector_homotopy:
    s.extremumDetectorHomotopy=True
    s.extremumSmoothingStart=a.detector_smoothing_start
if a.detector_homotopy or a.detector_globalize:
    import os
    def checkpoint(rise,blend,smoothing,residual):
        tmp=r.O/(a.case+'_detector_checkpoint.tmp.npz')
        dest=r.O/(a.case+'_detector_checkpoint.npz')
        np.savez_compressed(tmp,points=m.points,velocity=u,pressure=p,rise=rise,
            blend=blend,smoothing=smoothing,stageResidual=residual,qualified=False)
        os.replace(tmp,dest)
    s.extremumCheckpoint=checkpoint
if a.detector_resume:
    assert a.detector_homotopy and a.scalar_initializer
    with np.load(a.detector_resume) as saved:
        assert not bool(saved['qualified'])
        assert all(np.array_equal(saved[k],d[k]) for k in ('points','velocity','pressure'))
        s.extremumDetectorResume=dict(rise=saved['rise'].copy(),blend=float(saved['blend']),
            smoothing=float(saved['smoothing']),stageResidual=float(saved['stageResidual']))
if a.scalar_initializer:
    q=np.load(a.scalar_initializer)
    assert np.array_equal(q['points'],m.points) and np.array_equal(q['velocity'],u) and np.array_equal(q['pressure'],p)
    if 'rise' in q.files:
        # Exact detector checkpoints retain rise without subtractive roundoff.
        assert not bool(q['qualified']) and float(q['blend'])==1. and float(q['smoothing'])==0.
        assert np.isfinite(q['rise']).all() and np.isfinite(q['stageResidual'])
        s.extremumInitialRise=q['rise'].copy()
    else:
        s.extremumInitialRise=q['temperature']-r.Tin
xy,z,vel=r.sample_velocity(m,u);np.savez_compressed(r.O/(a.case+'_velocity_samples.npz'),xy=xy,z=z,velocity=vel)
for scheme in a.schemes.split(','):
    t=time.perf_counter()
    try:
        T=r.thermal(s,u,scheme);metric,w=r.metrics(s,u,p,T);metric.update(thermal_s=time.perf_counter()-t,thermalDiagnostics=s.thermalDiagnostics.copy(),thermalReplay=True)
        ok=metric['minTemperature_K']>=r.Tin-.001 and metric['energyImbalanceFraction']<=.02 and metric['massImbalanceFraction']<5e-7 and metric['peakPinRise_K']>0.
        if scheme=='afc':ok=ok and metric['thermalDiagnostics']['afcConverged'] and metric['thermalDiagnostics']['afcResidualRelative']<1e-6
        if scheme in ('supg','conservative_supg','metric_supg','limited_supg','projected_supg','streamline_supg','crosswind_supg','strong_supg','extremum_supg'):ok=ok and metric['thermalDiagnostics']['scalarResidualRelative']<1e-7
        if scheme=='extremum_supg':ok=ok and metric['thermalDiagnostics']['extremumConverged']
        if scheme=='crosswind_supg':ok=ok and metric['thermalDiagnostics']['crosswindConverged']
        if scheme=='limited_supg':ok=ok and metric['thermalDiagnostics']['limiterConverged']
        metric['thermalAccepted']=bool(ok);row[scheme]=metric
        np.savez_compressed(r.O/(a.case+'_'+scheme+'_wall.npz'),theta=w[0],z=w[1],rise=w[2]);np.savez_compressed(r.O/(a.case+'_'+scheme+'_fields.npz'),temperature=T,velocity=u,pressure=p,points=m.points)
    except Exception as e:row[scheme]={'error':str(e)}
    print(a.case,scheme,row[scheme],flush=True)
row['accepted']=row.get('supg',{}).get('thermalAccepted',False);r.write(path,row)



