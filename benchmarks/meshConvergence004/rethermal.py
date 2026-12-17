"""Re-evaluate saved, verified hydraulics without changing their convergence or timing."""
import argparse,json,time
import numpy as np
from types import SimpleNamespace
import run as r
p=argparse.ArgumentParser()
p.add_argument('case')
p.add_argument('--schemes',default='supg,afc')
p.add_argument('--progress',action='store_true',help='Print nonlinear scalar residual progress.')
a=p.parse_args()
path=r.O/(a.case+'.json');row=json.loads(path.read_text());assert row['hydraulicConverged'] and row['caseHash']==r.CASE
m=r.build(row['family'],row['transverseLevel'],row['nodeIntervals'],
          row.get('meshPolicy','original'), radial_layers=row.get('radialLayers'),
          inlet_refinements=row.get('inletRefinements',0))
d=np.load(r.O/(a.case+'_hydraulic.npz'))
# Platform trigonometric roundoff can differ by an ULP; verify exact
# connectivity hash after restoring the recorded physical coordinates.
assert m.points.shape==d['points'].shape and np.allclose(m.points,d['points'],rtol=0.,atol=1e-15)
m.points=d['points'].copy()
assert m.fingerprint()==row['meshHash']
args=SimpleNamespace(nonlinear_tol=2e-4,maxit=100,pseudo=0,method='lu',pressure='ilu',cycles=4,restart=100,no_reuse=False,direct_fallback=False,assembly='csr',
                     mixed_pressure=(row.get('pressureDiscretization')=='mixed'),
                     helical_templates=row.get('helicalTemplates',False))
s,_,progress,_,_=r.setup(m,args)
progress.console=a.progress
progress.every=50
u,p=d['velocity'],d['pressure']
assert np.array_equal(d['points'],m.points),'Saved field coordinates do not match mesh'
xy,z,vel=r.sample_velocity(m,u);np.savez_compressed(r.O/(a.case+'_velocity_samples.npz'),xy=xy,z=z,velocity=vel)
for scheme in a.schemes.split(','):
    t=time.perf_counter()
    try:
        T=r.thermal(s,u,scheme);metric,w=r.metrics(s,u,p,T)
        if 'radialLayers' in row:
            from radial004 import interior_minimum, temperature_profiles
            metric['radialProfiles'] = temperature_profiles(m, T, r.Tin)
            metric['interiorMinimumLocation'] = interior_minimum(s.fe, T)
        metric.update(thermal_s=time.perf_counter()-t,thermalDiagnostics=s.thermalDiagnostics.copy(),thermalReplay=True)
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



