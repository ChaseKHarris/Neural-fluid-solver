"""Strict two-direction convergence gate. Never compare rejected solutions."""
import argparse,hashlib,json,sys,os
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
# Two successive refinements in each direction, checked on finest cross lines.
TOL={'peakPinRise_K':.01,'wallMeanRise_K':.01,'wallP99Rise_K':.02,'bulkRise_K':.01,'pressureDrop_Pa':.01,'meanVolumeSpeed_m_s':.01,'rmsVolumeSpeed_m_s':.01,'pinGradientMean_K_m':.02,'pinGradientRms_K_m':.02}

def relative(a,b):return abs(a-b)/max(abs(b),1e-12)
def compare(a,b,scheme):
    ma,mb=a[1][scheme],b[1][scheme];e={k:relative(ma[k],mb[k]) for k in TOL}
    wa=np.load(a[0].with_name(a[0].stem+'_'+scheme+'_wall.npz'));wb=np.load(b[0].with_name(b[0].stem+'_'+scheme+'_wall.npz'))
    va=np.load(a[0].with_name(a[0].stem+'_velocity_samples.npz'));vb=np.load(b[0].with_name(b[0].stem+'_velocity_samples.npz'))
    assert np.allclose(wa['theta'],wb['theta']) and np.allclose(wa['z'],wb['z']) and np.allclose(va['xy'],vb['xy']) and np.allclose(va['z'],vb['z'])
    e['wallMaxNormalized']=float(np.max(abs(wa['rise']-wb['rise']))/max(mb['peakPinRise_K'],1e-12));e['velocityRmsNormalized']=float(np.linalg.norm(va['velocity']-vb['velocity'])/np.linalg.norm(vb['velocity']))
    limits=dict(TOL,wallMaxNormalized=.02,velocityRmsNormalized=.01)
    return dict(coarse=a[0].stem,fine=b[0].stem,errors=e,passed=bool(all(e[k]<=t for k,t in limits.items())))
def examine(rows,scheme):
    good={}
    for path,r in rows:
        m=r.get(scheme,{})
        # Gate wall-gradient consistency independently of temperature convergence.
        if r.get('hydraulicConverged') and r.get('nonlinearUpdate',1e9)<=2e-4 and r.get('linear',{}).get('momentum',{}).get('maximumStrictResidual',1e9)<=1e-9 and m.get('thermalAccepted') and m.get('pinGradientRelativeL2Error',1e9)<=.10 and m.get('pinGradientMean_K_m',0)>0 and r.get('minimumScaledJacobian',0)>0:
            if all(path.with_name(path.stem+x).exists() for x in ('_'+scheme+'_wall.npz','_velocity_samples.npz')):good[r['transverseLevel'],r['nodeIntervals']]=(path,r)
    checks=[]
    for l,a in sorted(good,reverse=True):
        ls=sorted(x for x,y in good if y==a and x<=l);az=sorted(y for x,y in good if x==l and y<=a)
        if len(ls)<3 or len(az)<3:continue
        ll,aa=ls[-3:],az[-3:]
        if ll!=list(range(l-2,l+1)) or aa!=[a//4,a//2,a]:continue
        if (l-1,a//2) not in good:continue
        c=[compare(good[x,a],good[y,a],scheme) for x,y in zip(ll,ll[1:])]+[compare(good[l,x],good[l,y],scheme) for x,y in zip(aa,aa[1:])]+[compare(good[l-1,a//2],good[l,a],scheme)]
        checks+=c
        if all(x['passed'] for x in c):return good[l,a],checks
    return None,checks

def main(directory,scheme="supg",policy="original",quadraticPressure="equal_order",family=None):
    families = (family,) if family else ('legacy', 'quadratic')
    rows=[]
    for p in sorted(directory.rglob('*.json')):
        try:r=json.loads(p.read_text())
        except Exception:continue
        if 'caseHash' in r and r.get('family') in families and 'radialLayers' not in r:rows.append((p,r))
    expected=hashlib.sha256(json.dumps(json.loads(Path(os.environ.get('NR_004_CASE',ROOT/'case.json')).read_text()),sort_keys=True).encode()).hexdigest()
    assert all(r['caseHash']==expected and hashlib.sha256(json.dumps(r['case'],sort_keys=True).encode()).hexdigest()==expected for _,r in rows),'Mismatched physical cases'
    rows=[(p,r) for p,r in rows if r.get('meshPolicy','original')==policy and (r['family']!='quadratic' or r.get('pressureDiscretization','equal_order')==quadraticPressure)]
    lines=['# Verification status','', 'Only independently mesh-converged solutions are compared. A converged algebraic or hydraulic solve is not a mesh-converged thermo-hydraulic solution.','', '| Family | Transverse level | Axial nodal spacing | Nodes | Hydro steady | SUPG thermal | AFC thermal | Candidate conservative SUPG | Metric SUPG | Limited SUPG | Projected SUPG | Strong SUPG | Extremum SUPG |','|---|---:|---:|---:|---|---|---|---|---|---|---|---|---|']
    for p,r in rows:lines.append(f"| {r['family']} | {r['transverseLevel']} | {r['phaseStep_deg']:.2f}° | {r.get('nodes','—')} | {r.get('hydraulicConverged',False)} | {r.get('supg',{}).get('thermalAccepted',False)} | {r.get('afc',{}).get('thermalAccepted',False)} | {r.get('conservative_supg',{}).get('thermalAccepted',False)} | {r.get('metric_supg',{}).get('thermalAccepted',False)} | {r.get('limited_supg',{}).get('thermalAccepted',False)} | {r.get('projected_supg',{}).get('thermalAccepted',False)} | {r.get('strong_supg',{}).get('thermalAccepted',False)} | {r.get('extremum_supg',{}).get('thermalAccepted',False)} |")
    result={'scheme':scheme,'meshPolicy':policy,'quadraticPressure':quadraticPressure};chosen={};lines+=['',f'Common assessed scheme: {scheme}; mesh policy: {policy}. Quadratic pressure: {quadraticPressure}. Strict relative momentum residual <= 1e-9.']
    for f in families:
        # SUPG is the original common consistent scalar method. AFC is not
        # promoted solely because it is bounded: both families must also
        # converge independently and the same scheme must be used.
        selected,checks=examine([(p,r) for p,r in rows if r['family']==f],scheme);chosen[f]=selected;result[f]={'qualified':selected is not None,'checks':checks};lines+=['',f"**{f}: {'qualified' if selected else 'NOT mesh converged'}**"]
    if family is None and all(chosen.values()):
        cross=compare(chosen['legacy'],chosen['quadratic'],scheme);result['crossFamily']=cross
        lines+=['','## Independently converged comparison','', '| Quantity | Six-node prism | Quadratic | Relative difference |','|---|---:|---:|---:|']
        for k in TOL:
            x,y=(chosen[f][1][scheme][k] for f in ('legacy','quadratic'));lines.append(f'| {k} | {x:.7g} | {y:.7g} | {relative(x,y):.2%} |')
        lines+=['',f"Field agreement: {'PASS' if cross['passed'] else 'FAIL — investigate discretization/model mismatch'}. Timing requires separate matched-hardware/initialization runs, not heterogeneous refinement-job times."]
    elif family is None:lines+=['','**Cross-family result and solve-time comparison withheld.**']
    directory.mkdir(parents=True,exist_ok=True);(directory/'ASSESSMENT.md').write_text('\n'.join(lines)+'\n');(directory/'assessment.json').write_text(json.dumps(result,indent=2));print('\n'.join(lines))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path,nargs='?',default=ROOT/'results');p.add_argument('--scheme',choices=['supg','conservative_supg','metric_supg','limited_supg','projected_supg','streamline_supg','crosswind_supg','strong_supg','extremum_supg'],default='supg');p.add_argument('--mesh-policy',choices=['original','wall_graded','wall_inlet_graded'],default='original');p.add_argument('--quadratic-pressure',choices=['equal_order','mixed'],default='equal_order');p.add_argument('--family',choices=['legacy','quadratic']);a=p.parse_args();main(a.directory,a.scheme,a.mesh_policy,a.quadratic_pressure,a.family)



