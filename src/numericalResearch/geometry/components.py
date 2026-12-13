"""Immutable, independently identifiable geometry components (SI metres, degrees)."""
from dataclasses import dataclass
import numpy as np
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union


def circle(center, radius, tol, extra=None):
    if not np.isfinite(tol) or tol <= 0: raise ValueError('Positive chord tolerance required')
    a=np.arccos(1-min(tol/radius,.5))
    n=max(8,int(np.ceil(np.pi/(4*a))))
    if extra is None: return Point(center).buffer(radius,quad_segs=n)
    # Insert exact bridge endpoints into arc discretization, avoiding artificial tiny tangent slivers.
    center=np.asarray(center); extra=np.asarray(extra)
    theta=np.arange(4*n)*2*np.pi/(4*n); t=np.mod(np.arctan2((extra-center)[:,1],(extra-center)[:,0]),2*np.pi)
    keep=np.all(np.abs(np.angle(np.exp(1j*(theta[:,None]-t))))>1e-10,axis=1)
    angles=np.r_[theta[keep],t]; vertices=np.vstack((center+radius*np.column_stack((np.cos(theta[keep]),np.sin(theta[keep]))),extra))
    return Polygon(vertices[np.argsort(angles)])

class SurfaceComponent:
    def surface(self, mesh):
        """Select exposed fluid-side mesh entities; not an independent solid mesh."""
        return mesh.surface(self)

@dataclass(frozen=True)
class Wire(SurfaceComponent):
    name: str  # stable globally unique surface ID
    diameter: float  # transverse diameter
    pitchLength: float  # axial length per revolution
    clockingDeg: float = 0.  # starting phase relative to +x
    overlap: float = 0.  # radial penetration into pin
    handedness: int = 1  # +1 or -1 rotation with z
    junctionFill: float = 0.  # 0 original circles; 1 full external common-tangent bridge

    def __post_init__(self):
        if not self.name or not np.all(np.isfinite([self.diameter,self.pitchLength,self.clockingDeg,self.overlap,self.junctionFill])) or not (self.diameter>0 and self.pitchLength>0 and 0<=self.overlap<self.diameter/2 and 0<=self.junctionFill<=1 and self.handedness in (-1,1)):
            raise ValueError('Invalid wire parameters')
        if self.overlap==0 and self.junctionFill==0: raise ValueError('Point contact needs positive overlap or junction fill')

    @property
    def protrusion(self): return self.diameter-self.overlap

    def angle(self,z): return np.deg2rad(self.clockingDeg)+self.handedness*2*np.pi*z/self.pitchLength

    def center(self,pin,z):
        a=self.angle(z); return np.asarray(pin.center)+(pin.radius+self.diameter/2-self.overlap)*np.array([np.cos(a),np.sin(a)])

    def bridge(self,pin,z):
        """Four points on the circles, advancing from intersection to common tangency.
        The union fills only the junction; full fill has two straight external tangents.
        """
        if self.junctionFill==0: return None
        R=pin.radius; r=self.diameter/2; d=R+r-self.overlap
        xi=(d*d+R*R-r*r)/(2*d); yi=np.sqrt(max(0.,R*R-xi*xi))
        ap=np.arctan2(yi,xi); aw=np.arctan2(yi,xi-d); at=np.arccos((R-r)/d)
        f=self.junctionFill; ap=(1-f)*ap+f*at; aw=(1-f)*aw+f*at
        P=np.array([R*np.cos(ap),R*np.sin(ap)]); W=np.array([d+r*np.cos(aw),r*np.sin(aw)])
        v=np.array([P,W,W*[1,-1],P*[1,-1]]); a=self.angle(z)
        return v@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])+pin.center

    def section(self,pin,z,tol):
        bridge=self.bridge(pin,z); w=circle(self.center(pin,z),self.diameter/2,tol,None if bridge is None else bridge[[1,2]])
        return w if bridge is None else w.union(Polygon(bridge))

    def contains(self,pin,xy,z):
        inside=np.sum((xy-self.center(pin,z))**2,axis=-1)<=(self.diameter/2)**2
        b=self.bridge(pin,z)
        if b is not None:
            e=np.roll(b,-1,axis=0)-b; v=xy[...,None,:]-b
            cross=e[:,0]*v[...,1]-e[:,1]*v[...,0]
            inside |= np.all(cross<=1e-16,axis=-1)|np.all(cross>=-1e-16,axis=-1)
        return inside

@dataclass(frozen=True)
class Pin(SurfaceComponent):
    name: str
    center: tuple[float,float]  # xy center
    diameter: float
    wire: Wire | None = None

    def __post_init__(self):
        object.__setattr__(self,'center',tuple(self.center))
        if not self.name or len(self.center)!=2 or not np.all(np.isfinite([*self.center,self.diameter])) or self.diameter<=0 or (self.wire is not None and self.wire.diameter>self.diameter): raise ValueError('Invalid pin')

    @property
    def radius(self): return self.diameter/2

    def section(self,z,tol):
        bridge=self.wire.bridge(self,z) if self.wire else None
        return circle(self.center,self.radius,tol,None if bridge is None else bridge[[0,3]])

    def solidSection(self,z,tol):
        p=self.section(z,tol); return p if self.wire is None else p.union(self.wire.section(self,z,tol))

    def surface(self,mesh,includeWire=False):
        return mesh.surface(self,self.wire) if includeWire and self.wire else mesh.surface(self)

@dataclass(frozen=True)
class Duct(SurfaceComponent):
    size: float  # radius (circle) or apothem (regular polygon)
    shape: str = 'circle'
    clockingDeg: float = 0.  # first polygon outward normal
    name: str = 'duct'

    def __post_init__(self):
        if not self.name or self.shape not in ('circle','triangle','hexagon') or not np.all(np.isfinite([self.size,self.clockingDeg])) or self.size<=0: raise ValueError('Invalid duct')

    @property
    def normals(self):
        if self.shape=='circle': return None
        n=3 if self.shape=='triangle' else 6; a=np.deg2rad(self.clockingDeg)+np.arange(n)*2*np.pi/n
        return np.column_stack((np.cos(a),np.sin(a)))

    def section(self,tol=1e-5):
        if self.shape=='circle': return circle((0,0),self.size,tol)
        n=len(self.normals); a=np.deg2rad(self.clockingDeg)+(np.arange(n)+.5)*2*np.pi/n
        return Polygon(self.size/np.cos(np.pi/n)*np.column_stack((np.cos(a),np.sin(a))))

    def contains(self,xy):
        return np.sum(xy**2,axis=-1)<self.size**2 if self.normals is None else np.all(xy@self.normals.T<self.size,axis=-1)

@dataclass(frozen=True)
class BundleGeometry:
    pins: tuple[Pin,...]
    duct: Duct
    length: float

    def __post_init__(self):
        object.__setattr__(self,'pins',tuple(self.pins))
        names=[c.name for c in self.components]
        if not self.pins or not np.isfinite(self.length) or self.length<=0 or len(set(names))!=len(names) or set(names)&{'inlet','outlet','crop'}: raise ValueError('Invalid geometry or duplicate/reserved surface IDs')
        if self.minimumGap<=0: raise ValueError('Conservative clearance bound is nonpositive')

    @property
    def components(self): return (self.duct,)+tuple(c for p in self.pins for c in ((p,p.wire) if p.wire else (p,)))

    @property
    def minimumOuterGap(self):
        n=self.duct.normals
        return min(self.duct.size-(np.linalg.norm(p.center) if n is None else np.max(n@p.center))-p.radius-(p.wire.protrusion if p.wire else 0) for p in self.pins)

    @property
    def minimumGap(self):
        gap=self.minimumOuterGap
        for i,p in enumerate(self.pins):
            for q in self.pins[i+1:]:
                a=p.wire; b=q.wire; wa=a.protrusion if a else 0; wb=b.protrusion if b else 0
                # Identical synchronous wires on equal pins are translates; only one outward protrusion contributes to width.
                sync=a and b and p.diameter==q.diameter and (a.diameter,a.overlap,a.pitchLength,a.clockingDeg%360,a.handedness,a.junctionFill)==(b.diameter,b.overlap,b.pitchLength,b.clockingDeg%360,b.handedness,b.junctionFill)
                gap=min(gap,np.linalg.norm(np.asarray(p.center)-q.center)-p.radius-q.radius-(max(wa,wb) if sync else wa+wb))
        return float(gap)

    def _checkZ(self,z):
        if not np.isfinite(z) or not 0<=z<=self.length: raise ValueError('z outside geometry')

    @property
    def bounds(self):
        if self.duct.shape=='circle': R=self.duct.size; return (-R,-R,0.,R,R,self.length)
        a,b,c,d=self.duct.section().bounds; return (a,b,0.,c,d,self.length)

    def section(self,z,chordTolerance=1e-5):
        self._checkZ(z); result=self.duct.section(chordTolerance).difference(unary_union([p.solidSection(z,chordTolerance) for p in self.pins]))
        if result.is_empty or not result.is_valid: raise RuntimeError('Invalid fluid section')
        return result

    def contains(self,xy,z): return self.solidOwners(xy,z)==''

    def solidOwners(self,xy,z):
        """Classify points by solid exclusion ID; empty string denotes fluid."""
        self._checkZ(z); xy=np.asarray(xy,float); out=np.full(xy.shape[:-1],'',dtype=f'U{max(len(c.name) for c in self.components)}')
        out[~self.duct.contains(xy)]=self.duct.name
        for p in self.pins:
            if p.wire: out[p.wire.contains(p,xy,z)]=p.wire.name
            out[np.sum((xy-p.center)**2,axis=-1)<=p.radius**2]=p.name
        return out

    def boundaryOwners(self,xy,z,chordTolerance):
        """Nearest original polygon boundary for exposed fluid-edge midpoints. Bridge belongs to wire."""
        import shapely as sh
        self._checkZ(z); points=sh.points(xy); candidates=[(self.duct.name,self.duct.section(chordTolerance).boundary)]
        for p in self.pins:
            candidates.append((p.name,p.section(z,chordTolerance).boundary))
            if p.wire: candidates.append((p.wire.name,p.wire.section(p,z,chordTolerance).boundary))
        dist=np.stack([sh.distance(points,b) for _,b in candidates]); ix=np.argmin(dist,axis=0)
        if np.any(np.min(dist,axis=0)>max(1e-10,chordTolerance*1e-4)): raise RuntimeError('Unclassified section boundary')
        return np.array([n for n,_ in candidates])[ix]
