"""Volume-weighted 2D/3D comparison, streaming the original volume quadrature."""
import numpy as np

from ..meshing.quadraticStep import steppedQuadraticMesh
from ..solvers.quadraticFlowElements import cellRule, transverseRule


def compareSteppedFields(two,three,*,a,c,b,z0,z1,L,nr,nz,nt,stretch,radialStretch=None,axialStretch=None,downstreamSplit=None,cornerLayers=0,cornerRatio=.25,sector=False,collarAxialExtra=0,collarFromInlet=0,midOutletFromInlet=0,shoulderOutletFromInlet=0,outerRadialBias=0.,inletShoulderShift=0,inletShoulderWindow=.00216,coldPocketRadius=None,downstreamCornerRatio=None,radialCornerRatio=None,coldPocketZ=None,secondPocketRadial=False,radialRefineAt=None,cornerTipRatio=None,commonAxialEdges=None):
    mesh,_,_=steppedQuadraticMesh(a,c,b,z0,z1,L,nr=nr,nz=nz,nt=nt,stretch=stretch,
        radialStretch=radialStretch,axialStretch=axialStretch,downstreamSplit=downstreamSplit,
        cornerLayers=cornerLayers,cornerRatio=cornerRatio,sector=sector,collarAxialExtra=collarAxialExtra,collarFromInlet=collarFromInlet,midOutletFromInlet=midOutletFromInlet,shoulderOutletFromInlet=shoulderOutletFromInlet,outerRadialBias=outerRadialBias,inletShoulderShift=inletShoulderShift,inletShoulderWindow=inletShoulderWindow,coldPocketRadius=coldPocketRadius,downstreamCornerRatio=downstreamCornerRatio,radialCornerRatio=radialCornerRatio,coldPocketZ=coldPocketZ,secondPocketRadial=secondPocketRadial,radialRefineAt=radialRefineAt,cornerTipRatio=cornerTipRatio)
    pts=three['points']
    if pts.shape!=mesh.points.shape or not np.allclose(mesh.points,pts,rtol=0.,atol=1e-13):
        raise ValueError('3D topology mismatch')
    if 'cells' in three and not np.array_equal(mesh.cells,three['cells']):
        raise ValueError('3D connectivity mismatch')
    rp,zp=two['r'],two['z']
    tc=two['cells']
    p2=two['points']
    mid=p2[tc[:,4]]
    i=np.searchsorted(rp,mid[:,0])-1
    j=np.searchsorted(zp,mid[:,1])-1
    if np.any((i<0)|(i>=len(rp)-1)|(j<0)|(j>=len(zp)-1)):
        raise ValueError('2D cell lies outside its recorded partitions')
    dr=(rp[i+1]-rp[i])/2
    dz=(zp[j+1]-zp[j])/2
    rc=(rp[i+1]+rp[i])/2
    zc=(zp[j+1]+zp[j])/2
    R=rc[:,None]+dr[:,None]*np.repeat([-1.,0.,1.],3)
    Z=zc[:,None]+dz[:,None]*np.tile([-1.,0.,1.],3)
    if not np.allclose(p2[tc],np.stack((R,Z),axis=-1),rtol=0.,atol=1e-13):
        raise ValueError('2D reference Q2 connectivity mismatch')
    lookup=np.full((len(rp)-1,len(zp)-1),-1,int)
    lookup[i,j]=np.arange(len(tc))
    if len(np.unique(np.column_stack((i,j)),axis=0))!=len(tc):
        raise ValueError('Duplicate 2D reference cells')
    u2,t2=two['velocity'],two['temperature']
    u3,t3=three['velocity'],three['temperature']
    totals=np.zeros(6)
    regionEdges=np.array([0.,.008,z0,z1,.020,.0254,.040,L])
    regionEdges=np.unique(np.clip(regionEdges,0.,L))
    regErr=np.zeros(len(regionEdges)-1); regRef=np.zeros_like(regErr)
    az,aw=np.polynomial.legendre.leggauss(3)
    pitch=float(mesh.section['pitch'])
    def q2(t):
        return np.column_stack((.5*t*(t-1),1-t*t,.5*t*(t+1)))
    for width in (8,6):
        ids=np.flatnonzero(mesh.widths==width)
        def groups():
            if commonAxialEdges is None:
                for first in range(0,len(ids),512):
                    yield ids[first:first+512], list(zip(az,aw))
                return
            cells=mesh.cells[ids,:3*width]
            zlower=mesh.points[cells[:,0],2]
            zupper=mesh.points[cells[:,2*width],2]
            # Only evaluate at interior Gauss locations of the common axial
            # subdivision. Each group shares an element's axial map.
            slabs={}
            for i,l in enumerate(zlower):
                slabs.setdefault(float(l),[]).append(i)
            edges=np.asarray(commonAxialEdges)
            for low,high in zip(edges[:-1],edges[1:]):
                if high-low<=1e-14:continue
                mid=.5*(low+high)
                j=np.searchsorted(mesh.elementZ,mid,side='right')-1
                lower=float(mesh.elementZ[j]); upper=float(mesh.elementZ[j+1])
                if low<lower-1e-13 or high>upper+1e-13:
                    raise ValueError('Axial common interval crosses an original element')
                local=np.asarray(slabs.get(lower,()),dtype=int)
                if not np.all(zupper[local]==upper):
                    raise ValueError('Mixed axial slab topology')
                frac=(high-low)/(upper-lower)
                nodes=2*(mid-lower)/(upper-lower)-1+frac*az
                for first in range(0,len(local),512):
                    yield ids[local[first:first+512]], list(zip(nodes,frac*aw))
        for group, zRule in groups():
            cs=mesh.cells[group,:3*width]
            points=mesh.points[cs]
            x=mesh.section['points'][mesh.sectionIds[cs[:,:width]]]
            bounds=points[:,[0,2*width],2]
            U=u3[cs];T=t3[cs]
            for r,s,w in transverseRule(width):
                for z,wz in zRule:
                    N,_,D,_,_=cellRule(x,bounds,pitch,r,s,z)
                    W=D*w*wz
                    xyz=np.einsum('a,eai->ei',N,points)
                    rr=np.linalg.norm(xyz[:,:2],axis=1);zz=xyz[:,2]
                    I=np.searchsorted(rp,rr,side='right')-1
                    J=np.searchsorted(zp,zz,side='right')-1
                    e=lookup[np.clip(I,0,len(rp)-2),np.clip(J,0,len(zp)-2)]
                    ok=(I>=0)&(I<len(rp)-1)&(J>=0)&(J<len(zp)-1)&(e>=0)
                    totals[5]+=W.sum()
                    if not np.any(ok):
                        continue
                    e=e[ok];ww=W[ok]
                    Rr=q2((rr[ok]-rc[e])/dr[e])
                    Zz=q2((zz[ok]-zc[e])/dz[e])
                    N2=np.einsum('ei,ej->eij',Rr,Zz).reshape(-1,9)
                    u=np.einsum('ei,eij->ej',N2,u2[tc[e]])
                    expected=np.column_stack((u[:,0,None]*xyz[ok,:2]/rr[ok,None],u[:,1]))
                    temp=np.einsum('ei,ei->e',N2,t2[tc[e]])
                    actual=np.einsum('a,eai->ei',N,U[ok])
                    actualT=np.einsum('a,ea->e',N,T[ok])
                    region=np.clip(np.searchsorted(regionEdges,zz[ok],side='right')-1,0,len(regErr)-1)
                    regErr+=np.bincount(region,weights=np.asarray(ww*(actualT-temp)**2,dtype=float),minlength=len(regErr))
                    regRef+=np.bincount(region,weights=ww*temp**2,minlength=len(regErr))
                    totals[:5]+=[np.dot(ww,np.sum((actual-expected)**2,axis=1)),
                        np.dot(ww,np.sum(expected**2,axis=1)),np.dot(ww,(actualT-temp)**2),
                        np.dot(ww,temp**2),ww.sum()]
    if totals[4]<=0:
        raise ValueError('No common physical domain')
    return dict(velocityL2=float(np.sqrt(totals[0]/max(totals[1],1e-30))),
        temperatureL2=float(np.sqrt(totals[2]/max(totals[3],1e-30))),
        temperatureRegions=[dict(zStart_m=float(lo),zEnd_m=float(hi),temperatureL2=float(np.sqrt(err/ref)) if ref>0 else None,squaredErrorFraction=float(err/max(totals[2],1e-30))) for lo,hi,err,ref in zip(regionEdges[:-1],regionEdges[1:],regErr,regRef)],
        referenceThermalNormSquared=float(totals[3]), commonVolume_m3=float(totals[4]),
        excludedVolumeFraction=float(max(0.,1-totals[4]/totals[5])))
