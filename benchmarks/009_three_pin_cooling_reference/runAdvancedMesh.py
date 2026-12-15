"""Three-pin research verification; no production CFD execution.

Download targeted-mesh-three from workflow 49604054824 and
structured-review-three from workflow 49612575720, or use equivalent
retained L0 archives. Edit paths below; no CLI.
"""
from pathlib import Path
import io,json,zipfile
import numpy as np
import shapely as sh
from shapely.geometry import Point,Polygon
from numericalResearch.geometry.domainProfiles import bundleProfile
from numericalResearch.verification.coolingCase import CoolingCase
from numericalResearch.meshing.cubicSweep import CubicSweep
from numericalResearch.meshing.coherentCurvature import coherentCurvature
from numericalResearch.meshing.sweptGeometryAudit import metricAudit,summarize
from numericalResearch.verification.axialOrderStudy import AxialOrderStudy,HelicalManufacturedField

HERE=Path(__file__).resolve().parent
SOURCE=HERE/'targeted-mesh-three.zip'
STRUCTURED=HERE/'structured-review-three.zip'
OUTPUT=HERE/'advancedMeshResults'

def run(source: Path,structured: Path,output: Path):
    output.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(source) as z:a=np.load(io.BytesIO(z.read('L0/mesh.npz')))
    with zipfile.ZipFile(structured) as z:b=np.load(io.BytesIO(z.read('transition65/mesh.npz')))
    p=a['points'];c=a['cells'];rings=tuple(a['ringNodes_'+str(i)] for i in range(3))
    centers=np.stack([p[ids[-1],:2].mean(axis=0) for ids in rings])
    faces=np.vstack([a[k] for k in a.files if k.startswith(('surface_pin','surface_wire'))])
    case=CoolingCase(((1,1),(2,1),(2,2)));g=bundleProfile(case.geometry()[0]);pin=g.pins[0];w=pin.wire
    reference=sh.union_all([Point(0,0).buffer(pin.radius,quad_segs=256),
        Point(np.asarray(w.center(pin,0.))-pin.center).buffer(w.diameter/2,quad_segs=256),
        Polygon(w.bridge(pin,0.)-pin.center)]).boundary
    def clearance(x):return g.clearance(x)[0]
    report=dict(geometry=[],field=[],linearField=[])
    for blend in (0.,.25,.5,.75,1.):
        base=CubicSweep(p,c,blend)
        variants=[(0.,base)]
        if blend in (0.,.5,1.):
            variants.extend((alpha,coherentCurvature(base,rings,centers,reference,case.pitch,alpha)) for alpha in (.5,1.))
        for alpha,m in variants:
            row=m.determinantBounds();row.update(projection=alpha,wall=m.wallResidual(faces,clearance),
                 regions=summarize(metricAudit(m,a['targetAxes'],a['targetSpacing']),m.tri,rings))
            report['geometry'].append(row);print('GEOMETRY',row,flush=True)
    field=HelicalManufacturedField(centers,case.length,case.pitch,pin.radius+w.diameter/2-w.overlap)
    for order,span in ((1,1),(1,2),(2,4),(1,4),(2,8),(2,6)):
        r,u=AxialOrderStudy(p,c,field).run(order,span)
        report['linearField'].append(r);print('LINEAR_FIELD',r,flush=True)
    for name,pts,cells,curve,order,span in [('linear27',p,c,False,1,1),('cubic27',p,c,True,1,1),
            ('cubic15',p,c,True,2,4),('cubic9',p,c,True,2,8),('coarsened15',b['points'],b['wedges'],True,2,4)]:
        m=CubicSweep(pts,cells) if curve else None
        cert=m.determinantBounds() if m else None
        if cert and cert['uncertifiedCells']:raise RuntimeError('Uncertified curved mapping')
        r,u=AxialOrderStudy(pts,cells,field,m).run(order,span);r.update(name=name,geometryBound=cert)
        report['field'].append(r);np.save(output/(name+'.npy'),u);print('FIELD',r,flush=True)
        (output/'study.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    return report

if __name__=='__main__':
    run(SOURCE,STRUCTURED,OUTPUT)
