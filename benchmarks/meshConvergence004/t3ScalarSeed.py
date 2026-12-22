"""Create a scalar-only initialization from a neighboring admissible mesh; never a solved result."""
from pathlib import Path
import json,numpy as np
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
from scipy.interpolate import interp1d

def main():
    target=Path('received/legacy_t3_a36_inlet_ooc_near_target_scalar_direct_blend_smooth_resume_retarget')
    source=Path('source/legacy_t2_a72_inlet_ooc_legacy_continuation_scalar_direct')
    a=json.loads((source.with_suffix('.json')).read_text())
    b=json.loads((target.with_suffix('.json')).read_text())
    assert a['caseHash']==b['caseHash']=='fd9b847d712c50af5b23d0142313b1c6f3c09d902f80c9e17c2a10a188ee87f6'
    assert a['family']==b['family']=='legacy' and a['meshPolicy']==b['meshPolicy']=='wall_inlet_graded'
    assert a['extremum_supg']['thermalAccepted'] and a['extremum_supg']['pinGradientRelativeL2Error']<=.10
    assert a['hydraulicConverged'] and b['hydraulicConverged']
    f=np.load(str(source)+'_extremum_supg_fields.npz');h=np.load(str(target)+'_hydraulic.npz')
    def planes(d,record):
        n=record['sectionNodes']
        p=d['points'].reshape(-1,n,3)
        z=p[:,0,2].copy()
        assert np.allclose(p[:,:,2],z[:,None],rtol=0.,atol=1e-15) and np.all(np.diff(z)>0)
        phase=2*np.pi*z/record['case']['geometry']['pitch_m']
        c=np.cos(phase)[:,None];s=np.sin(phase)[:,None]
        xy=np.stack((p[:,:,0]*c+p[:,:,1]*s,-p[:,:,0]*s+p[:,:,1]*c),axis=-1)
        assert np.allclose(xy,xy[0],rtol=0.,atol=1e-14)
        return xy[0],z,n
    srcXY,srcZ,ns=planes(f,a);dstXY,dstZ,nt=planes(h,b)
    assert np.isclose(srcZ[0],dstZ[0],atol=1e-15) and np.isclose(srcZ[-1],dstZ[-1],atol=1e-15)
    data=f['temperature'].reshape(len(srcZ),ns).T
    values=LinearNDInterpolator(Delaunay(srcXY),data)(dstXY)
    missing=~np.isfinite(values).all(axis=1)
    if missing.any():values[missing]=NearestNDInterpolator(srcXY,data)(dstXY[missing])
    T=interp1d(srcZ,values,axis=1,bounds_error=True)(dstZ).T
    T[0]=b['case']['boundary']['inletTemperature_K']
    assert T.shape==(len(dstZ),nt) and np.isfinite(T).all()
    np.savez_compressed('interpolated_initializer.npz',points=h['points'],velocity=h['velocity'],pressure=h['pressure'],temperature=T.ravel())
    print('Unqualified interpolated scalar seed:',T.shape,'nearest section nodes:',int(missing.sum()),'range K:',float(T.min()),float(T.max()))

if __name__=='__main__':
    main()
