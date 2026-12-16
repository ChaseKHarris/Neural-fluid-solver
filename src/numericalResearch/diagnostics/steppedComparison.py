"""Volume-weighted comparison of 3D solved fields with a meridional Q2 field."""
import numpy as np
from ..meshing.quadraticStep import steppedQuadraticMesh
from ..solvers.quadraticFlowElements import QuadraticFlowElements
from ..execution import ExecutionSettings
from ..solvers.steadyAxisymmetricStep import AxisymmetricStep
from ..solvers.steadyAnnularEnergy import _basis

def compareSteppedFields(two,three,*,a,c,b,z0,z1,L,nr,nz,nt,stretch,radialStretch=None,axialStretch=None,downstreamSplit=None,cornerLayers=0,cornerRatio=.25,sector=False):
    ref=AxisymmetricStep(two['r'],two['z'],a,c,b,z0,z1)
    if not np.allclose(ref.points,two['points']):raise ValueError('2D reference topology mismatch')
    mesh,_,_=steppedQuadraticMesh(a,c,b,z0,z1,L,nr=nr,nz=nz,nt=nt,stretch=stretch,radialStretch=radialStretch,axialStretch=axialStretch,downstreamSplit=downstreamSplit,cornerLayers=cornerLayers,cornerRatio=cornerRatio,sector=sector)
    if not np.allclose(mesh.points,three['points']):raise ValueError('3D topology mismatch')
    f=QuadraticFlowElements(mesh,ExecutionSettings('csr'))
    xyz=f.at(mesh.points);r=np.linalg.norm(xyz[...,:2],axis=-1);z=xyz[...,2]
    I=np.searchsorted(ref.r,r,side='right')-1;J=np.searchsorted(ref.z,z,side='right')-1
    lookup=np.full((len(ref.r)-1,len(ref.z)-1),-1,int);lookup[ref.I,ref.J]=np.arange(len(ref.cells))
    e=lookup[np.clip(I,0,len(ref.r)-2),np.clip(J,0,len(ref.z)-2)]
    valid=(I>=0)&(I<len(ref.r)-1)&(J>=0)&(J<len(ref.z)-1)&(e>=0)&(f.W>0)
    # Explicitly report excluded quadrature volume due to curved geometry approximation.
    W=f.W[valid];e=e[valid];rr=r[valid];zz=z[valid]
    if not len(W):raise ValueError('No common physical domain')
    xi=(rr-ref.rc[e])/ref.dR[e];eta=(zz-ref.zc[e])/ref.dZ[e]
    def Q2(t):return np.column_stack((.5*t*(t-1),1-t*t,.5*t*(t+1)))
    N=np.einsum('ei,ej->eij',Q2(xi),Q2(eta)).reshape(-1,9)
    ids=ref.cells[e]
    u=np.einsum('ei,eij->ej',N,two['velocity'][ids])
    t=np.einsum('ei,ei->e',N,two['temperature'][ids])
    angle=xyz[valid][:,:2]/rr[:,None];expected=np.column_stack((u[:,0,None]*angle,u[:,1]))
    actual=f.at(three['velocity'])[valid];temp=f.at(three['temperature'])[valid]
    def l2(x,y):
        err=np.sum((x-y)**2,axis=-1) if x.ndim==2 else (x-y)**2
        mag=np.sum(y*y,axis=-1) if y.ndim==2 else y*y
        return float(np.sqrt(np.dot(W,err)/max(np.dot(W,mag),1e-30)))
    return dict(velocityL2=l2(actual,expected),temperatureL2=l2(temp,t),excludedVolumeFraction=float(max(0.,1-W.sum()/f.W.sum())))
