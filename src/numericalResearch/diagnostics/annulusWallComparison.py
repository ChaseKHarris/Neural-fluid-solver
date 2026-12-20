"""Direct complete heated-wall traces on two curved 3D annular-step meshes.

Compare corresponding physical angle, axial position and nominal radial
coordinate on each mesh's own curved wall. Report geometric projection
distance, actual area weights, temperature and outward normal gradient.
"""
import numpy as np
from ..meshing.quadraticBasis import q8Basis,t6Basis,derivative
from ..solvers.quadraticFlowElements import transverseRule


def arc(nt,theta):
    step=2*np.pi/nt; h=step/2
    angle=np.mod(theta,2*np.pi)
    k=np.floor(angle/step).astype(int).clip(0,nt-1)
    mid=(k+.5)*step; a=angle-mid
    sine=np.sin(h); cosine=np.cos(h)-1; ta=np.tan(a)
    e=a/h
    for _ in range(4):
        e-=(sine*e-ta*(1+cosine*e**2))/(sine-2*ta*cosine*e)
    mag=np.hypot(1+cosine*e**2,sine*e)
    tx=2*cosine*e*np.cos(mid)-sine*np.sin(mid)
    ty=2*cosine*e*np.sin(mid)+sine*np.cos(mid)
    normal=np.column_stack((-ty,tx))/np.hypot(tx,ty)[:,None]
    return k,e,mag,normal


def wallTrace(f,radius,theta,z,tag):
    k,eta,mag,normal=arc(f.nt,theta)
    xy=(radius*mag)[:,None]*np.column_stack((np.cos(theta),np.sin(theta)))
    i=np.searchsorted(f.r,radius,side='right')-1
    iz=np.searchsorted(f.z,z,side='right')-1
    if tag=='pin':
        i[:]=0
    elif tag=='stepWall':
        i[:]=np.searchsorted(f.r,f.stepRadius)
    elif tag=='upstreamShoulder':
        iz[:]=np.searchsorted(f.z,f.stepStart)-1
    elif tag=='downstreamShoulder':
        iz[:]=np.searchsorted(f.z,f.stepEnd)
    else:raise ValueError('Unknown heated wall')
    if np.any((i<0)|(i>=len(f.r)-1)|(iz<0)|(iz>=len(f.z)-1)):
        raise ValueError('Wall trace outside partition')
    xi=2*(radius-f.r[i])/(f.r[i+1]-f.r[i])-1
    t=2*(z-f.z[iz])/(f.z[iz+1]-f.z[iz])-1
    # Explicit one-sided trace: the solid-side element is not an option.
    if tag in ('pin','stepWall'):xi[:]=-1
    if tag=='upstreamShoulder':t[:]=1
    if tag=='downstreamShoulder':t[:]=-1
    out=np.full((len(radius),2),np.nan)
    for width,side in ((8,None),(6,0),(6,1)):
        j=f.quad[i,k] if width==8 else f.tpair[i,k,side]
        rows=np.flatnonzero((j>=0)&~np.isfinite(out[:,0]));j=j[rows]
        ids=f.lookup[width][iz[rows],j]
        keep=ids>=0;rows=rows[keep];ids=ids[keep];j=j[keep]
        if not len(ids):continue
        X=f.section[(f.q if width==8 else f.tri)[j]]
        fun=q8Basis if width==8 else t6Basis
        if width==8:a=xi[rows];b=eta[rows]
        else:
            u=(xi[rows]+1)/2;v=(eta[rows]+1)/2
            a,b=(u-v,v) if side==0 else (u,v-u)
            for _ in range(6):
                N=fun(a,b).T
                diff=np.einsum('ei,eij->ej',N,X)-xy[rows]
                Ja=np.einsum('ei,eij->ej',fun(a+1.e-30j,b).imag.T/1.e-30,X)
                Jb=np.einsum('ei,eij->ej',fun(a,b+1.e-30j).imag.T/1.e-30,X)
                det=Ja[:,0]*Jb[:,1]-Ja[:,1]*Jb[:,0]
                a-=(Jb[:,1]*diff[:,0]-Jb[:,0]*diff[:,1])/det
                b-=(-Ja[:,1]*diff[:,0]+Ja[:,0]*diff[:,1])/det
            ok=(a>=-1.e-7)&(b>=-1.e-7)&(a+b<=1+1.e-7)
            a=a[ok];b=b[ok];X=X[ok];ids=ids[ok];rows=rows[ok]
        if not len(ids):continue
        N=fun(a,b).T
        mapped=np.einsum('ei,eij->ej',N,X)
        if np.max(np.linalg.norm(mapped-xy[rows],axis=1))>2.e-12:
            raise ValueError('Wall inverse-map residual failure')
        dN1=fun(a+1.e-30j,b).imag.T/1.e-30;dN2=fun(a,b+1.e-30j).imag.T/1.e-30
        Ja=np.einsum('ei,eij->ej',dN1,X);Jb=np.einsum('ei,eij->ej',dN2,X)
        J=np.stack((Ja,Jb),axis=1)
        zz=t[rows];L=np.column_stack((.5*zz*(zz-1),1-zz*zz,.5*zz*(zz+1)))
        dL=np.column_stack((zz-.5,-2*zz,zz+.5))
        data=f.values[f.cells[ids,:3*width],3].reshape(-1,3,width)
        u=np.einsum('ei,eij->ej',L,data)
        temperature=np.einsum('ei,ei->e',u,N)
        g1=np.einsum('ei,ei->e',u,dN1);g2=np.einsum('ei,ei->e',u,dN2)
        # Geometry Jacobian is float64, but a wider thermal field must not
        # be sent through LAPACK (which does not support longdouble).
        rhs=np.column_stack((g1,g2))
        grad=(np.linalg.inv(J)@rhs[:,:,None])[:,:,0] if rhs.dtype.itemsize>8 else np.linalg.solve(J,rhs[:,:,None])[:,:,0]
        gz=np.einsum('ei,eij,ej->e',dL,data,N)/(0.5*(f.z[iz[rows]+1]-f.z[iz[rows]]))
        if tag=='upstreamShoulder':g=gz
        elif tag=='downstreamShoulder':g=-gz
        else:g=np.einsum('ei,ei->e',normal[rows],grad)
        out[rows]=np.column_stack((temperature,g))
    if not np.isfinite(out).all():raise ValueError('Unlocated or invalid heated-wall trace')
    return out,xy


def wallQuadrature(f,order):
    """Actual curved area weights; columns nominal radial, angle, axial."""
    a=f.r[0];c=f.stepRadius
    zmid=(f.z[:-1]+f.z[1:])/2;half=np.diff(f.z)/2
    collar=(zmid>f.stepStart)&(zmid<f.stepEnd)
    angles=(np.arange(f.nt)+.5)*2*np.pi/f.nt
    h=np.pi/f.nt;sine=np.sin(h);cosine=np.cos(h)-1
    gp,gw=np.polynomial.legendre.leggauss(order)
    for tag,rad,active in (('pin',a,~collar),('stepWall',c,collar)):
        j=np.flatnonzero(active);K,J=np.meshgrid(np.arange(f.nt),j,indexing='ij');K=K.ravel();J=J.ravel()
        for e,w in zip(gp,gw):
            theta=angles[K]+np.arctan2(sine*e,1+cosine*e**2)
            arcMeasure=rad*np.hypot(2*cosine*e,sine)
            for t,wt in zip(gp,gw):
                z=zmid[J]+half[J]*t
                yield tag,np.full(len(z),rad),theta,z,arcMeasure*half[J]*w*wt
    for tag,zconst in (('upstreamShoulder',f.stepStart),('downstreamShoulder',f.stepEnd)):
        ic=np.searchsorted(f.r,c)
        for width,sec,fun in ((8,f.q,q8Basis),(6,f.tri,t6Basis)):
            sec=sec[(sec[:,0]//f.nt)<ic]
            X=f.section[sec]
            for r,s,w in transverseRule(width,order=order):
                N=fun(r,s);G=derivative(fun,r,s);xy=np.einsum('i,eij->ej',N,X)
                area=np.linalg.det(X.transpose(0,2,1)@G)*w
                theta=np.arctan2(xy[:,1],xy[:,0]);_,_,mag,_=arc(f.nt,theta)
                radius=np.linalg.norm(xy,axis=1)/mag
                yield tag,radius,theta,np.full(len(radius),zconst),area


class AxisymmetricWallField:
    """Independent Q2 meridional trace on the exact circular wall."""
    def __init__(self,state,*,stepRadius=.01016,stepStart=.01016,stepEnd=.01524):
        self.r=state['r'];self.z=state['z'];self.cells=state['cells'];self.points=state['points'];self.T=state['temperature']
        self.stepRadius=stepRadius;self.stepStart=stepStart;self.stepEnd=stepEnd
        mid=self.points[self.cells[:,4]]
        i=np.searchsorted(self.r,mid[:,0])-1;j=np.searchsorted(self.z,mid[:,1])-1
        self.lookup=np.full((len(self.r)-1,len(self.z)-1),-1,int)
        self.lookup[i,j]=np.arange(len(self.cells))
        dr=(self.r[i+1]-self.r[i])/2;dz=(self.z[j+1]-self.z[j])/2
        exact=np.stack((mid[:,0,None]+dr[:,None]*np.repeat([-1.,0.,1.],3),
                        mid[:,1,None]+dz[:,None]*np.tile([-1.,0.,1.],3)),axis=-1)
        np.testing.assert_allclose(self.points[self.cells],exact,rtol=0,atol=2e-14)

    def trace(self,radius,theta,z,tag):
        i=np.searchsorted(self.r,radius,side='right')-1;j=np.searchsorted(self.z,z,side='right')-1
        if tag=='pin':i[:]=0
        elif tag=='stepWall':i[:]=np.searchsorted(self.r,self.stepRadius)
        elif tag=='upstreamShoulder':j[:]=np.searchsorted(self.z,self.stepStart)-1
        elif tag=='downstreamShoulder':j[:]=np.searchsorted(self.z,self.stepEnd)
        else:raise ValueError('Unknown heated wall')
        e=self.lookup[i,j]
        if np.any(e<0):raise ValueError('Missing axisymmetric wall element')
        dr=(self.r[i+1]-self.r[i])/2;dz=(self.z[j+1]-self.z[j])/2
        r=(radius-self.r[i])/dr-1;t=(z-self.z[j])/dz-1
        if tag in ('pin','stepWall'):r[:]=-1
        if tag=='upstreamShoulder':t[:]=1
        if tag=='downstreamShoulder':t[:]=-1
        def q(x):return np.column_stack((.5*x*(x-1),1-x*x,.5*x*(x+1)))
        def dq(x):return np.column_stack((x-.5,-2*x,x+.5))
        data=self.T[self.cells[e]].reshape(-1,3,3)
        T=np.einsum('ei,eij,ej->e',q(r),data,q(t))
        if tag in ('pin','stepWall'):g=-np.einsum('ei,eij,ej->e',dq(r),data,q(t))/dr
        else:g=np.einsum('ei,eij,ej->e',q(r),data,dq(t))/dz*(1 if tag=='upstreamShoulder' else -1)
        xy=radius[:,None]*np.column_stack((np.cos(theta),np.sin(theta)))
        return np.column_stack((T,g)),xy


def compareHeatedWalls(integration,reference,*,order=3,gradientTarget=20000/.6):
    # Actual original wall area, and corresponding wall on other mesh.
    sums=np.zeros(8);peaks=np.zeros(3);peakLocations=[None,None];patches={}
    for tag,r,theta,z,w in wallQuadrature(integration,order):
        a,xa=wallTrace(integration,r,theta,z,tag);b,xb=reference.trace(r,theta,z,tag) if isinstance(reference,AxisymmetricWallField) else wallTrace(reference,r,theta,z,tag)
        d=a-b
        v=np.array([w.sum(),w@(d[:,0]**2),w@(b[:,0]**2),w@(d[:,1]**2),w@(b[:,1]**2),
            w@((a[:,1]-gradientTarget)**2),w@((b[:,1]-gradientTarget)**2),w@(a[:,0]**2)])
        sums+=v;patches.setdefault(tag,np.zeros(8));patches[tag]+=v
        for i in (0,1):
            j=int(np.argmax(abs(d[:,i])))
            if abs(d[j,i])>peaks[i]:
                peaks[i]=abs(d[j,i])
                peakLocations[i]=dict(tag=tag,nominalRadius_m=float(r[j]),theta_rad=float(theta[j]),z_m=float(z[j]),
                    integrationValue=float(a[j,i]),referenceValue=float(b[j,i]))
        peaks[2]=max(peaks[2],float(np.max(np.linalg.norm(xa-xb,axis=1))))
    def metrics(v):
        return dict(area_m2=float(v[0]),temperatureL2=float(np.sqrt(v[1]/max(v[2],1.e-30))),
            gradientL2=float(np.sqrt(v[3]/max(v[4],1.e-30))),
            integrationGradientError=float(np.sqrt(v[5]/v[0])/gradientTarget),
            referenceGradientError=float(np.sqrt(v[6]/v[0])/gradientTarget))
    return dict(**metrics(sums),patches={k:metrics(v) for k,v in patches.items()},
        maxSampleTemperatureDifference_K=float(peaks[0]),maxSampleNormalGradientDifference_K_m=float(peaks[1]),
        maximumWallProjection_m=float(peaks[2]),quadratureOrder=order,triangleRule='degree-five fixed',
        maxTemperatureSample=peakLocations[0],maxGradientSample=peakLocations[1])
