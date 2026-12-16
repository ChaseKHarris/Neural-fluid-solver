"""Report individual physical gates; no automatic acceptance by solver exit code."""
import json
from pathlib import Path
H=Path(__file__).resolve().parent
def gates(row, scheme):
    if row.get('error') or row.get('hydraulicConverged') is not True:return {'solved':False}
    x=row.get(scheme)
    if not x:return {'thermal':False}
    checks=dict(solved=True,mass=x['massError']<2e-6,gradient=x['gradientRelativeL2']<.01,
                energy=x['energyError']<.001,undershoot=x['minimumRise_K']>=-.001,
                scalarResidual=x['relativeResidual']<=1e-9,
                nonlinear=row['nonlinearUpdate']<=2e-5,
                linear=row['linear']['momentum']['maximumStrictResidual']<=1e-9)
    if row['mode']=='developed-traction':
        checks.update(pressure=abs(x['pressureDrop_Pa']/.860336112188755-1)<.01,
                      velocity=x['velocityL2']<.01,
                      peak=abs(x['peakWallRise_K']/4.37350097-1)<.01,
                      mean=abs(x['wallMeanRise_K']/3.294054-1)<.01,
                      bulk=abs(x['bulkRise_K']/.09339656-1)<.01)
    return checks
def refinement(a,b,scheme):
    """Require exactly one resolution coordinate changed, identical non-grid settings."""
    dims=('nt','nr','nz')
    fixed=('mode','mixedPressure','gradDiv','axialGrade','radialGrade','outletGrade')
    if any(a.get(k,0)!=b.get(k,0) for k in fixed):return None
    if sum(a[k]!=b[k] for k in dims)!=1:return None
    if not (a.get(scheme) and b.get(scheme)):return None
    return {k:abs(a[scheme][k]/b[scheme][k]-1) for k in ('peakWallRise_K','wallMeanRise_K','bulkRise_K')}

if __name__=='__main__':
    rows=[];cases=[]
    paths=sorted((H/'results').glob('*.json'))
    raw=[json.loads(p.read_text()) for p in paths] if paths else json.loads((H/'mixed_results.json').read_text())
    for r in raw:
        if not r.get('mixedPressure') or r.get('rethermalOnly'):continue
        cases.append(r)
        for scheme in ('conservative-supg','conservative-galerkin','galerkin'):
            if scheme not in r:continue
            rows.append(dict(run=r['name'],ciJobId=r.get('ciJobId'),scheme=scheme,gates=gates(r,scheme)))
    from itertools import combinations
    pairs=[]
    for a,b in combinations(cases,2):
        for scheme in ('conservative-supg','conservative-galerkin','galerkin'):
            changes=refinement(a,b,scheme)
            if changes is not None:
                pairs.append(dict(a=a['name'],b=b['name'],aJobId=a.get('ciJobId'),bJobId=b.get('ciJobId'),
                                  scheme=scheme,relativeChanges=changes,passed=all(v<.01 for v in changes.values())))
    print(json.dumps(dict(individualGates=rows,independentRefinement=pairs),indent=2))
