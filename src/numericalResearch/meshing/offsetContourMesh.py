"""Quadratic, reference-frame pin/wire offset contours. Lengths in SI.
Q8 transverse patches; independent axial P2 on exact screw geometry.
"""
import numpy as np
from dataclasses import dataclass
from shapely.geometry import Polygon
import shapely as sh

@dataclass(frozen=True)
class OffsetPolicy:
    first: float=60e-6
    growth: float=1.5
    layers: int=4
    sectors: int=48
    featureAligned: bool=True
    supportRadius: float|None=None
    transitionRows: int=1
    anchorTurn: float=.15
    angularShift: float=0.
    gradedTransition: bool=False
    def __post_init__(self):
        if self.first<=0 or self.growth<1 or self.layers<1 or self.sectors<3 or self.transitionRows<1 or (self.supportRadius is not None and self.supportRadius<=0):raise ValueError("Invalid offset policy")
    def distances(self):
        return np.r_[0.,np.cumsum(self.first*self.growth**np.arange(self.layers))]

def rayRadius(poly,angles):
    a=np.asarray(poly); e=np.roll(a,-1,axis=0)-a; d=np.column_stack((np.cos(angles),np.sin(angles)))
    def cross(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
    den=cross(d[:,None],e[None]); den=np.where(abs(den)>1e-18,den,np.nan)
    r=cross(a,e)[None]/den; t=cross(a[None],d[:,None])/den
    valid=(t>=-1e-10)&(t<=1+1e-10)&(r>=0);out=np.max(np.where(valid,r,-np.inf),axis=1)
    if not np.isfinite(out).all():raise ValueError('Not ray covered')
    return out

def contourAngles(wall,n,aligned,anchorTurn=.15,angularShift=0.):
    e=np.roll(wall,-1,axis=0)-wall;prev=np.roll(e,1,axis=0)
    turns=np.arctan2(prev[:,0]*e[:,1]-prev[:,1]*e[:,0],(prev*e).sum(1))
    anchors=np.sort(np.mod(np.arctan2(wall[turns<-anchorTurn,1],wall[turns<-anchorTurn,0]),2*np.pi)) if aligned else np.array([])
    if len(anchors)>n:raise ValueError("Too many required corner anchors for requested sectors")
    if not len(anchors):return np.arange(n)*2*np.pi/n+angularShift
    end=np.r_[anchors,anchors[0]+2*np.pi];width=np.diff(end)
    count=np.maximum(1,np.rint(width*n/(2*np.pi)).astype(int))
    while count.sum()<n:count[np.argmax(width/count)]+=1
    while count.sum()>n:
        j=np.argmin(np.where(count>1,width/count,np.inf));count[j]-=1
    return np.concatenate([np.linspace(a,b,k,endpoint=False) for a,b,k in zip(end[:-1],end[1:],count)])

def q8Basis(x,y):
    return np.array([-.25*(1-x)*(1-y)*(1+x+y),-.25*(1+x)*(1-y)*(1-x+y),-.25*(1+x)*(1+y)*(1-x-y),-.25*(1-x)*(1+y)*(1+x-y),.5*(1-x*x)*(1-y),.5*(1+x)*(1-y*y),.5*(1-x*x)*(1+y),.5*(1-x)*(1-y*y)])

def t6Basis(r,s):
    l=1-r-s;return np.array([l*(2*l-1),r*(2*r-1),s*(2*s-1),4*l*r,4*r*s,4*s*l])

def derivative(fun,r,s):
    h=1e-30;return np.stack((fun(r+1j*h,s).imag/h,fun(r,s+1j*h).imag/h),axis=1)

def buildPatch(wall,policy):
    solid=Polygon(wall);assert solid.is_valid and solid.contains(sh.Point(0,0))
    angles=contourAngles(wall,policy.sectors,policy.featureAligned,policy.anchorTurn,policy.angularShift);n=len(angles)
    middle=(angles+np.r_[angles[1:],angles[0]+2*np.pi])/2
    ds=policy.distances();N=len(ds)
    def line(d,a):
        poly=np.array(solid.buffer(d,quad_segs=32).exterior.coords[:-1]) if d else wall
        return rayRadius(poly,a)[:,None]*np.column_stack((np.cos(a),np.sin(a)))
    corners=np.array([line(d,angles) for d in ds]);cmid=np.array([line(d,middle) for d in ds]);rmid=np.array([line((a+b)/2,angles) for a,b in zip(ds[:-1],ds[1:])])
    if policy.supportRadius is not None:
        direction=np.column_stack((np.cos(angles),np.sin(angles)));midDir=np.column_stack((np.cos(middle),np.sin(middle)))
        cr=policy.supportRadius*direction;cm=policy.supportRadius*midDir
        if np.max(np.linalg.norm(np.vstack((corners[-1],cmid[-1])),axis=1))>=policy.supportRadius:raise ValueError('Offset intersects support')
        a,b=corners[-1],cmid[-1];w=np.linspace(0,1,policy.transitionRows+1)
        def fractions(last,prev,target):
            gap=np.linalg.norm(target-last,axis=1);h=np.linalg.norm(last-prev,axis=1);count=policy.transitionRows
            if not policy.gradedTransition:return np.broadcast_to(w[:,None],(count+1,len(gap)))
            lo=np.zeros(len(gap));hi=np.full(len(gap),16.)
            for _ in range(48):
                g=(lo+hi)/2;span=h*np.sum(g[None,:]**np.arange(1,count+1)[:,None],axis=0);less=span<gap;lo=np.where(less,g,lo);hi=np.where(less,hi,g)
            g=(lo+hi)/2;inc=g[None,:]**np.arange(1,count+1)[:,None];return np.vstack((np.zeros(len(gap)),np.cumsum(inc,axis=0)/inc.sum(axis=0)))
        f=fractions(a,corners[-2],cr);fm=fractions(b,cmid[-2],cm);u=(f[1:]+f[:-1])/2
        corners=np.concatenate((corners,a[None]+f[1:,:,None]*(cr-a)[None]));cmid=np.concatenate((cmid,b[None]+fm[1:,:,None]*(cm-b)[None]));rmid=np.concatenate((rmid,a[None]+u[:,:,None]*(cr-a)[None]));N=len(corners)
    p=np.vstack((corners.reshape(-1,2),cmid.reshape(-1,2),rmid.reshape(-1,2)))
    cells=[]
    for j in range(N-1):
        for i in range(n):
            k=(i+1)%n
            cells.append([j*n+i,(j+1)*n+i,(j+1)*n+k,j*n+k,2*N*n+j*n+i,N*n+(j+1)*n+i,2*N*n+j*n+k,N*n+j*n+i])
    outer=np.arange((N-1)*n,N*n);outermid=N*n+outer
    return dict(points=p,quads=np.array(cells),angles=angles,distances=ds,outer=outer,outermid=outermid,wall=np.arange(n),wallmid=N*n+np.arange(n))

def auditQ8(p,cells,samples=9):
    X=p[cells];mins=np.ones(len(cells));detmin=np.full(len(cells),np.inf);aspect=np.zeros(len(cells));mean=np.ones(len(cells))
    for r in np.linspace(-1,1,samples):
        for s in np.linspace(-1,1,samples):
            J=X.transpose(0,2,1)@derivative(q8Basis,r,s);det=np.linalg.det(J);norm=np.linalg.norm(J,axis=1);sj=det/np.maximum(np.prod(norm,axis=1),1e-30)
            mins=np.minimum(mins,sj);detmin=np.minimum(detmin,det);aspect=np.maximum(aspect,norm.max(1)/np.maximum(norm.min(1),1e-30));mean=np.minimum(mean,2*det/np.maximum((J*J).sum((1,2)),1e-30))
    return dict(scaled=mins,det=detmin,aspect=aspect,mean=mean)

def auditT6(p,cells,samples=8):
    X=p[cells];mins=np.ones(len(cells));detmin=np.full(len(cells),np.inf);mean=np.ones(len(cells))
    H=np.array([[1,-1/np.sqrt(3)],[0,2/np.sqrt(3)]])
    for i in range(samples+1):
        for j in range(samples+1-i):
            J=X.transpose(0,2,1)@derivative(t6Basis,i/samples,j/samples)@H;det=np.linalg.det(J);norm=np.linalg.norm(J,axis=1);mins=np.minimum(mins,det/np.maximum(np.prod(norm,axis=1),1e-30));detmin=np.minimum(detmin,det);mean=np.minimum(mean,2*det/np.maximum((J*J).sum((1,2)),1e-30))
    return dict(scaled=mins,det=detmin,mean=mean)

def edgeCurve(p,edges,ns=12):
    t=np.linspace(0,1,ns);weights=np.array([(1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)])
    return np.einsum('eji,jt->eti',p[np.asarray(edges)],weights)

def screw(points,z,pitch,center=(0,0),phase=0.):
    a=2*np.pi*np.asarray(z)/pitch+phase;c=np.cos(a);s=np.sin(a);R=np.array([[c,-s],[s,c]]).transpose(2,0,1)
    return np.concatenate((np.einsum('zij,nj->zni',R,points)+center,np.broadcast_to(np.asarray(z)[:,None,None],(len(a),len(points),1))),axis=2)

def wallError(patch,wall):
    p=patch['points'];v=patch['wall'];curves=edgeCurve(p,np.column_stack((v,np.roll(v,-1),patch['wallmid'])),21)
    d=sh.distance(sh.points(curves.reshape(-1,2)),Polygon(wall).boundary)
    return dict(wallRmsUm=float(np.sqrt(np.mean(d*d))*1e6),wallMaxUm=float(d.max()*1e6))

def certifyQ8(p,cells,depth=6):
    """Tensor Bernstein lower bounds on polynomial transverse det J."""
    from math import comb
    x=np.linspace(0,1,4);V=np.array([[comb(3,i)*t**i*(1-t)**(3-i) for i in range(4)] for t in x]);IV=np.linalg.inv(V);X=p[cells]
    values=np.array([[np.linalg.det(X.transpose(0,2,1)@derivative(q8Basis,2*r-1,2*s-1)) for s in x] for r in x]).transpose(2,0,1)
    B=np.einsum('ij,ejk,lk->eil',IV,values,IV)
    def split(b,axis):
        b=np.moveaxis(b,axis,0);q=b.copy();lo=[q[0]];hi=[q[-1]]
        for _ in range(3):q=(q[:-1]+q[1:])/2;lo.append(q[0]);hi.append(q[-1])
        return np.moveaxis(np.stack(lo),0,axis),np.moveaxis(np.stack(hi[::-1]),0,axis)
    def lower(b,level):
        v=b.min()
        if v>0 or level==0:return v
        return min(lower(t,level-1) for a in split(b,0) for t in split(a,1))
    return np.array([lower(b,depth) for b in B])

def auditScrew(p,cells,pitch,axialSpan,samples=9):
    X=p[cells];mins=np.ones(len(cells));mean=np.ones(len(cells));k=2*np.pi/pitch
    for r in np.linspace(-1,1,samples):
        for s in np.linspace(-1,1,samples):
            J2=X.transpose(0,2,1)@derivative(q8Basis,r,s);pos=X.transpose(0,2,1)@q8Basis(r,s);J=np.zeros((len(cells),3,3));J[:,:2,:2]=J2;J[:,0,2]=-k*pos[:,1]*axialSpan/2;J[:,1,2]=k*pos[:,0]*axialSpan/2;J[:,2,2]=axialSpan/2
            det=np.linalg.det(J);norm=np.linalg.norm(J,axis=1);mins=np.minimum(mins,det/np.maximum(np.prod(norm,axis=1),1e-30));mean=np.minimum(mean,3*np.maximum(det,0)**(2/3)/np.maximum((J*J).sum((1,2)),1e-30))
    return dict(scaled3D=mins,physical3D=mean)

def chordError(patch,wall):
    p=patch['points'];v=patch['wall'];t=np.linspace(0,1,21);curve=(1-t[None,:,None])*p[v,None]+t[None,:,None]*p[np.roll(v,-1),None];d=sh.distance(sh.points(curve.reshape(-1,2)),Polygon(wall).boundary)
    return float(np.sqrt(np.mean(d*d))*1e6),float(d.max()*1e6)

def certifyT6(p,cells):
    """Exact quadratic determinant minimum on reference triangle, up to roundoff."""
    X=p[cells].transpose(0,2,1)
    def f(r,s):return np.linalg.det(X@derivative(t6Basis,r,s))
    c=f(0,0);f10=f(1,0);f01=f(0,1);a=2*(f10+c-2*f(.5,0));b=f10-c-a;d=2*(f01+c-2*f(0,.5));e=f01-c-d;g=4*(f(.5,.5)-c-.25*(a+d)-.5*(b+e))
    out=np.minimum.reduce([c,f10,f01])
    for A,B,C in ((a,b,c),(d,e,c),(a+d-g,b-e+g-2*d,f01)):
        t=np.clip(-B/np.where(abs(A)>1e-30,2*A,1e-30),0,1);out=np.minimum(out,A*t*t+B*t+C)
    den=4*a*d-g*g;valid=abs(den)>1e-30;r=np.divide(g*e-2*d*b,den,out=np.zeros_like(den),where=valid);s=np.divide(g*b-2*a*e,den,out=np.zeros_like(den),where=valid)
    v=a*r*r+d*s*s+g*r*s+b*r+e*s+c;inside=valid&(r>=0)&(s>=0)&(r+s<=1);return np.minimum(out,np.where(inside,v,np.inf))

def buildSweptPatch(patch,z,pitch,center=(0,0),phase=0.):
    """Q8 x P2 connectivity, 24 field nodes per volume cell.

    Geometry is evaluated by the exact screw map, not a polynomial interpolation
    through the displayed field nodes. z contains axial element boundaries.
    """
    z=np.asarray(z,dtype=float)
    if z.ndim!=1 or len(z)<2 or np.any(np.diff(z)<=0) or pitch<=0:raise ValueError('Invalid sweep')
    fieldZ=np.empty(2*len(z)-1);fieldZ[::2]=z;fieldZ[1::2]=(z[:-1]+z[1:])/2
    points=screw(patch['points'],fieldZ,pitch,center,phase);n=points.shape[1];q=patch['quads']
    cells=np.concatenate([np.hstack((q+2*j*n,q+(2*j+1)*n,q+(2*j+2)*n)) for j in range(len(z)-1)])
    return dict(points=points.reshape(-1,3),cells=cells,fieldZ=fieldZ,elementZ=z)
