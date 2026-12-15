"""Experimental radial-first swept strips from wall and stationary support contours (SI)."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class RadialPolicy:
    pinFirst: float=100e-6
    wireFirst: float=50e-6
    growth: float=1.4
    gapIntervals: int=8
    transitionFraction: float=.5
    stagger: float=.5
    def __post_init__(self):
        if min(self.pinFirst,self.wireFirst)<=0 or self.growth<1 or self.gapIntervals<2 or not 0<self.transitionFraction<1 or not 0<=self.stagger<=.5:raise ValueError('Invalid radial policy')

def angles(w,c):return np.unwrap(np.arctan2((w-c)[:,1],(w-c)[:,0]))

def rayRadius(poly,c,ang):
    a=poly-c;e=np.roll(a,-1,axis=0)-a;d=np.column_stack((np.cos(ang),np.sin(ang)))
    cross=lambda x,y:x[...,0]*y[...,1]-x[...,1]*y[...,0]
    den=cross(d[:,None],e[None]);den=np.where(abs(den)>1e-16,den,np.nan)
    r=cross(a,e)[None]/den;t=cross(a[None],d[:,None])/den
    out=np.max(np.where((t>=-1e-10)&(t<=1+1e-10)&(r>=0),r,-np.inf),axis=1)
    if not np.isfinite(out).all():raise ValueError('Contour not ray-covered')
    return out

def pointDistance(p,poly):
    a=poly;e=np.roll(a,-1,axis=0)-a;v=p[:,None]-a[None];s=np.clip(np.sum(v*e,axis=-1)/np.maximum(np.sum(e*e,axis=-1),1e-30),0,1)
    return np.sqrt(np.min(np.sum((v-s[...,None]*e)**2,axis=-1),axis=1))

def buildRadialRows(wall,support,c,pinRadius,policy,otherWalls=()):
    """Two wall-distance rows, then transition. Gap target caps initial wall distance."""
    aw=angles(wall,c);ao=angles(support,c);ao+=2*np.pi*np.round(np.mean(aw-ao)/(2*np.pi));step=np.r_[np.diff(aw),aw[0]+2*np.pi-aw[-1]]
    if min(step)<=0 or min(np.diff(ao))<=0:raise ValueError('Expected ordered star-shaped contours')
    rows=[]
    for j,ang in enumerate((aw+policy.stagger*step,aw)):
        d=np.column_stack((np.cos(ang),np.sin(ang)));rw=rayRadius(wall,c,ang);rs=rayRadius(support,c,ang);gap=rs-rw
        if min(gap)<=0:raise ValueError('Nonpositive strip clearance')
        wire=np.clip((rw-pinRadius)/.15e-3,0,1);h=policy.pinFirst*(1-wire)+policy.wireFirst*wire
        if otherWalls:gap=np.minimum(gap,np.min([pointDistance(c+rw[:,None]*d,w) for w in otherWalls],axis=0))
        h=np.minimum(h,gap/policy.gapIntervals);target=h*(1 if j==0 else 1+policy.growth)
        lo=rw.copy();hi=rs.copy()
        for _ in range(12):
            mid=(lo+hi)/2;mask=pointDistance(c+mid[:,None]*d,wall)<target;lo=np.where(mask,mid,lo);hi=np.where(mask,hi,mid)
        rows.append(c+((lo+hi)/2)[:,None]*d)
    f=policy.transitionFraction;ang=(1-f)*aw+f*(ao+np.r_[np.diff(ao),ao[0]+2*np.pi-ao[-1]]);d=np.column_stack((np.cos(ang),np.sin(ang)))
    r2=rayRadius(rows[1],c,ang);rs=rayRadius(support,c,ang);rows.append(c+(r2+f*(rs-r2))[:,None]*d)
    return np.stack((wall,*rows,support))

def generateStripSweep(points,rings,pinRadius,policy,duct=None):
    """Generate from supplied helical wall planes before attaching core.
    Candidate output must be audited: direct transition can invert.
    """
    out=points.copy()
    for k,p in enumerate(points):
        walls=[p[r[0],:2] for r in rings]
        for i,r in enumerate(rings):
            other=[w for j,w in enumerate(walls) if j!=i]+([duct] if duct is not None else [])
            out[k,r,:2]=buildRadialRows(walls[i],p[r[-1],:2],p[r[-1],:2].mean(0),pinRadius,policy,other)
    return out

def stagedRows(seed,reference,rings,pinRadius,policy):
    """Rebuild first two rows using seed angular correspondence; preserve transition."""
    out=seed.copy()
    for k in range(len(reference)):
        for r in rings:
            wall=reference[k,r[0],:2];support=reference[k,r[-1],:2];c=support.mean(0)
            for j in (1,2):
                ang=angles(seed[k,r[j],:2],c);d=np.column_stack((np.cos(ang),np.sin(ang)));rw=rayRadius(wall,c,ang);rs=rayRadius(support,c,ang)
                wire=np.clip((rw-pinRadius)/.15e-3,0,1);h=policy.pinFirst*(1-wire)+policy.wireFirst*wire
                h=np.minimum(h,(rs-rw)/policy.gapIntervals);target=h*(1 if j==1 else 1+policy.growth)
                lo=rw.copy();hi=rs.copy()
                for _ in range(12):
                    mid=(lo+hi)/2;mask=pointDistance(c+mid[:,None]*d,wall)<target;lo=np.where(mask,mid,lo);hi=np.where(mask,hi,mid)
                out[k,r[j],:2]=c+((lo+hi)/2)[:,None]*d
    return out
