"""Radial-first quadratic sections for a concentric circular duct and Pin.

The offset is the exact radius of the union of dilated circular primitives
and the dilated tangent bridge (disk Minkowski sum). A wire is optional.
For a single centered pin the whole section has a fixed screw topology.
"""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class CircularOffsetPolicy:
    sectors: int = 48
    first: float = 60e-6
    growth: float = 1.5
    layers: int = 3
    coreRows: int = 3
    wireBias: float = 2.
    wireWidth: float = .28
    wireFirstFactor: float = 1.
    wireRadialWidth: float = .32
    coarsenCore: bool = False
    coreMergeRatio: float = 1.7

    def __post_init__(self):
        if self.sectors<8 or self.layers<1 or self.coreRows<1 or self.first<=0 or self.growth<1 or self.wireBias<0 or self.wireWidth<=0 or not 0<self.wireFirstFactor<=1 or self.wireRadialWidth<=0 or self.coreMergeRatio<=0:
            raise ValueError("Invalid resolution or grading")

def direction(a):
    return np.stack((np.cos(a),np.sin(a)),axis=-1)

def cross(a,b):
    return a[...,0]*b[...,1]-a[...,1]*b[...,0]

def diskRadius(a,c,r):
    u=direction(a);b=u@c;d=b*b-np.dot(c,c)+r*r
    return np.where((d>=0)&(b+np.sqrt(np.maximum(d,0))>=0),b+np.sqrt(np.maximum(d,0)),-np.inf)

def polygonRadius(a,p):
    u=direction(a);e=np.roll(p,-1,axis=0)-p
    den=cross(u[:,None],e[None]);den=np.where(abs(den)>1e-20,den,np.nan)
    r=cross(p,e)[None]/den;t=cross(p[None],u[:,None])/den
    return np.max(np.where((t>=-1e-11)&(t<=1+1e-11)&(r>=0),r,-np.inf),axis=1)

def dilatedPolygonRadius(a,p,d):
    out=polygonRadius(a,p)
    if d==0:return out
    for x,y in zip(p,np.roll(p,-1,axis=0)):
        n=y-x;n=d*np.array([-n[1],n[0]])/np.linalg.norm(n)
        out=np.maximum(out,polygonRadius(a,np.array([x+n,y+n,y-n,x-n])))
        out=np.maximum(out,diskRadius(a,x,d))
    return out

def angularNodes(n, anchors, phase, bias, width):
    a=np.unique(np.round(np.mod(np.r_[0.,anchors],2*np.pi),13));b=np.r_[a[1:],a[0]+2*np.pi]
    grids=[np.linspace(x,y,513) for x,y in zip(a,b)]
    weights=[]
    for g in grids:
        density=1+bias*np.exp(-.5*(np.angle(np.exp(1j*(g-phase)))/width)**2)
        weights.append(np.r_[0,np.cumsum((density[1:]+density[:-1])*np.diff(g)/2)])
    measures=np.array([w[-1] for w in weights]);count=np.ones(len(a),int)
    if n<len(count):raise ValueError("Not enough sectors for junction anchors")
    for _ in range(n-len(count)):count[np.argmax(measures/count)]+=1
    return np.concatenate([np.interp(np.linspace(0,w[-1],k,endpoint=False),w,g) for w,g,k in zip(weights,grids,count)])

def buildCircularSection(pin, ductRadius, policy=CircularOffsetPolicy()):
    """Build Q8 inflation & T6 interior, with shared corner and midside IDs.

    This full-section adapter requires concentric pin/duct, positive gap,
    and a single star-shaped pin/wire union. Arbitrary bundle cores are not
    swept here. The pin is the geometry.components.Pin object.
    """
    if np.linalg.norm(pin.center)>1e-13:raise ValueError("Concentric single pin required")
    R=pin.radius;wire=pin.wire;c=np.zeros(2);r=0.;bridge=None;phase=0.;anchors=[]
    if wire is not None:
        c=np.asarray(wire.center(pin,0.));r=wire.diameter/2;phase=np.arctan2(c[1],c[0]);bridge=wire.bridge(pin,0.)
        if bridge is not None:
            bridge=np.asarray(bridge);anchors=np.arctan2(bridge[:,1],bridge[:,0])
            # Only anchor the actual pin-to-bridge switch. Wire tangent is smooth.
            anchors=anchors[[0,3]]
        else:
            d=np.linalg.norm(c);a=np.arccos(np.clip((d*d+R*R-r*r)/(2*d*R),-1,1));anchors=[phase-a,phase+a]
    def radial(a,d):
        if np.ndim(d):return np.array([radial(np.array([angle]),float(offset))[0] for angle,offset in zip(a,d)])
        v=np.full(len(a),R+d)
        if wire is not None:
            v=np.maximum(v,diskRadius(a,c,r+d))
            if bridge is not None:v=np.maximum(v,dilatedPolygonRadius(a,bridge,d))
        return v
    # Ray coverage: reject disconnected along-ray solid, including narrow
    # near-contact unions that cannot be represented by a radial envelope.
    if wire is not None:
        a=np.linspace(0,2*np.pi,8192,endpoint=False);u=direction(a);b=u@c;disc=b*b-c@c+r*r
        near=b-np.sqrt(np.maximum(disc,0));far=b+np.sqrt(np.maximum(disc,0))
        bridgeFar=polygonRadius(a,bridge) if bridge is not None else np.full(len(a),-np.inf)
        if np.any((disc>0)&(far>R)&(near>np.maximum(R,bridgeFar)+1e-10)):
            raise ValueError("Pin/wire union is not ray-connected; use junction geometry or another mesher")
    a=angularNodes(policy.sectors,anchors,phase,policy.wireBias if wire else 0.,policy.wireWidth)
    b=np.r_[a[1:],a[0]+2*np.pi];m=(a+b)/2;n=len(a)
    ds=np.r_[0,np.cumsum(policy.first*policy.growth**np.arange(policy.layers))]
    if R>=ductRadius or (wire and np.linalg.norm(c)+r+ds[-1]>=ductRadius) or R+ds[-1]>=ductRadius:
        raise ValueError("Requested offset layers exhaust duct clearance")
    def localOffset(d,angles):
        if wire is None or policy.wireFirstFactor==1:return d
        delta=np.angle(np.exp(1j*(angles-phase)))
        factor=1-(1-policy.wireFirstFactor)*np.exp(-.5*(delta/policy.wireRadialWidth)**2)
        f=d/ds[-1]
        return ds[-1]*(factor*f+(1-factor)*f*f)
    def radius(row,angles):
        if row<=policy.layers:return radial(angles,localOffset(ds[row],angles))
        f=(row-policy.layers)/policy.coreRows
        return (1-f)*radial(angles,ds[-1])+f*ductRadius
    nr=policy.layers+policy.coreRows
    points=list(np.vstack([radius(j,a)[:,None]*direction(a) for j in range(nr+1)]))
    edges={};quads=[];tri=[]
    def mid(u,v,x):
        k=tuple(sorted((u,v)))
        if k not in edges:edges[k]=len(points);points.append(x)
        return edges[k]
    def p(j,t):
        return radius(j,np.array([t]))[0]*direction(t)
    def radialMid(j,t):
        if j<policy.layers:return radial(np.array([t]),localOffset((ds[j]+ds[j+1])/2,np.array([t])))[0]*direction(t)
        return .5*(p(j,t)+p(j+1,t))
    wall=[];tags=[]
    for j in range(nr):
        for i in range(n):
            k=(i+1)%n;v=[j*n+i,(j+1)*n+i,(j+1)*n+k,j*n+k]
            A,B,C,D=v
            M=[mid(A,B,radialMid(j,a[i])),mid(B,C,p(j+1,m[i])),mid(C,D,radialMid(j,b[i])),mid(D,A,p(j,m[i]))]
            if j<policy.layers:quads.append(v+M)
            else:
                # Choose the stronger corner diagonal; quadratic diagonal
                # midside lies in the polar-mapped logical cell center.
                q=np.asarray([points[h] for h in v])
                def quality(t):
                    x,y,z=q[t];return cross(y-x,z-x)/(np.sum((y-x)**2)+np.sum((z-y)**2)+np.sum((x-z)**2))
                center=.5*(p(j,m[i])+p(j+1,m[i]))
                if min(quality([0,1,2]),quality([0,2,3]))>=min(quality([0,1,3]),quality([1,2,3])):
                    f=mid(A,C,center);tri.extend([[A,B,C,M[0],M[1],f],[A,C,D,f,M[2],M[3]]])
                else:
                    f=mid(B,D,center);tri.extend([[A,B,D,M[0],f,M[3]],[B,C,D,M[1],M[2],f]])
            if j==0:
                wall.append([D,A,M[3]]);tags.append("pin" if abs(radial(np.array([m[i]]),0)[0]-R)<1e-10 else "wire")
            if j==nr-1:wall.append([B,C,M[1]]);tags.append("duct")
    if policy.coarsenCore:
        # Match the full quadratic inflation boundary, then progressively
        # merge at most two circumferential intervals across each core row.
        # Retain fine sectors in narrow gaps; avoid carrying all fine wall
        # sectors right out to the duct when the radial clearance is wide.
        inner=list(range(n));tri=[];wall0=[e for e,t in zip(wall,tags) if t!="duct"];tags0=[t for t in tags if t!="duct"]
        for j in range(policy.layers+1,nr+1):
            outer=[];i=0
            while i<len(inner):
                outer.append(inner[i]);advance=1
                if i+2<len(inner):
                    a0,a1=a[inner[i]],a[inner[i+2]]
                    am=(a0+a1)/2
                    r0=float(radius(j-1,np.array([am]))[0]);r1=float(radius(j,np.array([am]))[0])
                    if (a1-a0)*r1<=policy.coreMergeRatio*(r1-r0) and a1-a0<.22:advance=2
                i+=advance
            # Triangulate each outer interval with one or two inner intervals.
            # Mid-edge geometry uses logical row/angle interpolation; the
            # inflation perimeter midsides are reused verbatim.
            ext=inner+[inner[0]+n];outerExt=outer+[outer[0]+n];ix={v:i for i,v in enumerate(ext)}
            def vertex(row,k):return row*n+k%n
            def angle(k):return a[k%n]+2*np.pi*(k//n)
            def quadraticTriangle(v):
                ids=[vertex(row,k) for row,k in v];mids=[]
                for (r0,k0),(r1,k1),u,vv in zip(v,v[1:]+v[:1],ids,ids[1:]+ids[:1]):
                    am=(angle(k0)+angle(k1))/2
                    x=.5*(p(r0,am)+p(r1,am))
                    mids.append(mid(u,vv,x))
                tri.append(ids+mids)
            for lo,hi in zip(outerExt[:-1],outerExt[1:]):
                chain=ext[ix[lo]:ix[hi]+1]
                # Pick the best corner-quality triangulation of the fan.
                def fan(split):
                    return ([[(j-1,k0),(j,lo),(j-1,k1)] for k0,k1 in zip(chain[:split],chain[1:split+1])]
                            +[[(j-1,chain[split]),(j,lo),(j,hi)]]
                            +[[(j-1,k0),(j,hi),(j-1,k1)] for k0,k1 in zip(chain[split:-1],chain[split+1:])])
                def fanQuality(faces):
                    vals=[]
                    for face in faces:
                        x,y,z=np.asarray([points[vertex(row,k)] for row,k in face])
                        vals.append(cross(y-x,z-x)/(np.sum((y-x)**2)+np.sum((z-y)**2)+np.sum((x-z)**2)))
                    return min(vals)
                for face in max((fan(split) for split in range(len(chain))),key=fanQuality):quadraticTriangle(face)
                if j==nr:
                    u,v=vertex(j,lo),vertex(j,hi)
                    wall0.append([u,v,mid(u,v,p(j,(angle(lo)+angle(hi))/2))]);tags0.append("duct")
            inner=outer
        wall,tags=wall0,tags0
        # Remove abandoned fine-core nodes and retain all shared IDs.
        active=np.unique(np.r_[np.asarray(quads).ravel(),np.asarray(tri).ravel()]);remap=np.full(len(points),-1,int);remap[active]=np.arange(len(active))
        points=np.asarray(points)[active];quads=remap[np.asarray(quads)];tri=remap[np.asarray(tri)];wall=remap[np.asarray(wall)]
        points=repairCoreMidsides(points,quads,tri,wall)
    return dict(points=np.asarray(points),quads=np.asarray(quads,int),tri=np.asarray(tri,int),
                edges=np.asarray(wall,int),tags=np.asarray(tags),angles=a,distances=ds,localDistances=np.array([np.broadcast_to(localOffset(d,a),a.shape) for d in ds]),
                pitch=np.inf if wire is None else wire.pitchLength/wire.handedness)

def repairCoreMidsides(points, quads, tri, wall):
    """Repair only failed T6 core cells, leaving walls/inflation and corners fixed.

    Trial motion of shared interior midside nodes toward their straight-edge
    positions is accepted only when every quadratic triangle and quad passes
    the original exact/conservative section certification. No determinant
    tolerance or geometry boundary is changed.
    """
    from .quadraticBasis import certifyQ8, certifyT6
    points=np.asarray(points)
    if not len(tri):return points
    bad=np.flatnonzero(certifyT6(points,tri)<=0)
    if not len(bad):return points
    protected=set(np.r_[np.asarray(wall).ravel(),np.asarray(quads).ravel()])
    targets={}
    for k in bad:
        row=tri[k]
        for a,b,m in zip(row[:3],np.roll(row[:3],-1),row[3:]):
            if m not in protected:targets[m]=.5*(points[a]+points[b])
    if not targets:return points
    ids=np.asarray(list(targets),int); target=np.asarray(list(targets.values()))
    for fraction in (.125,.25,.5,.75,1.):
        trial=points.copy()
        trial[ids]=(1-fraction)*points[ids]+fraction*target
        if np.min(certifyT6(trial,tri))>0 and (not len(quads) or np.min(certifyQ8(trial,quads))>0):
            return trial
    return points  # caller retains the original rejection gate

def sweepSection(section,z):
    p=section["points"];z=np.asarray(z);a=2*np.pi*z/section["pitch"]
    xy=np.einsum('zij,nj->zni',np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]).transpose(2,0,1),p)
    return np.concatenate((xy,np.broadcast_to(z[:,None,None],(*xy.shape[:2],1))),axis=-1)

def buildSweptSection(section,z):
    """Conforming Q8×P2 / T6×P2 volume connectivity for the circular duct.

    z gives element boundaries. Geometry is defined by the exact screw
    transform, not a polynomial interpolant through these field nodes.
    """
    z=np.asarray(z,float)
    if z.ndim!=1 or len(z)<2 or not np.isfinite(z).all() or np.any(np.diff(z)<=0):
        raise ValueError("Increasing finite axial boundaries required")
    fieldZ=np.empty(2*len(z)-1);fieldZ[::2]=z;fieldZ[1::2]=(z[:-1]+z[1:])/2
    p=sweepSection(section,fieldZ);n=p.shape[1]
    def conn(c):
        return np.vstack([np.hstack([c+(2*j+k)*n for k in range(3)]) for j in range(len(z)-1)])
    return dict(points=p.reshape(-1,3),hex24=conn(section["quads"]),wedge18=conn(section["tri"]),fieldZ=fieldZ,elementZ=z)

