"""Immutable, independently identifiable geometry components (SI metres, degrees)."""
from dataclasses import dataclass, replace
import numpy as np
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union
from .lattice import ringPosition
from .shapes import Cylinder, PolygonSurface, HelicalWire
from .secondary import secondaryBridges, bridgeField


def circle(center, radius, tol, extra=None):
    if not np.isfinite(tol) or tol <= 0: raise ValueError('Positive chord tolerance required')
    a=np.arccos(1-min(tol/radius,.5))
    n=max(8,int(np.ceil(np.pi/(4*a))))
    if extra is None: return Point(center).buffer(radius,quad_segs=n)
    # Insert exact bridge endpoints into arc discretization, avoiding artificial tiny tangent slivers.
    center=np.asarray(center); extra=np.unique(np.asarray(extra),axis=0)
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
    junctionFill: float = 0.  # 0 original circles; 1 limiting wire tangent that hits pin

    secondaryGapTolerance: float = 0.  # maximum transverse wire-to-other-pin gap [m]
    secondaryJunctionFill: float = 0.  # 0 disables; 1 limiting wire tangent

    def __post_init__(self):
        if not np.all(np.isfinite([self.secondaryGapTolerance,self.secondaryJunctionFill])) or self.secondaryGapTolerance<0 or not 0<=self.secondaryJunctionFill<=1: raise ValueError("Invalid secondary junction controls")
        if not self.name or not np.all(np.isfinite([self.diameter,self.pitchLength,self.clockingDeg,self.overlap,self.junctionFill])) or not (self.diameter>0 and self.pitchLength>0 and 0<=self.overlap<self.diameter/2 and 0<=self.junctionFill<=1 and self.handedness in (-1,1)):
            raise ValueError('Invalid wire parameters')
        if self.overlap==0 and self.junctionFill==0: raise ValueError('Point contact needs positive overlap or junction fill')

    @property
    def protrusion(self): return self.diameter-self.overlap

    def angle(self, z: float) -> float:
        return HelicalWire(0., self.diameter, self.pitchLength, self.clockingDeg, self.handedness).angle(z)

    def center(self,pin,z):
        shape = HelicalWire(pin.radius + self.diameter / 2 - self.overlap, self.diameter,
                            self.pitchLength, self.clockingDeg, self.handedness, pin.center)
        return shape.center(z)

    def bridge(self,pin,z):
        """Wire-tangent bridge: sweep the wire contact angle, intersect the pin.

        In a local frame the pin is centered at zero and the wire at (d,0).
        For fill > 0 both straight sides are exactly tangent to the wire.
        The pin endpoint is the first hit along the tangent ray. Only at full
        fill is the ray also tangent to the pin. Fill interpolates wire angle,
        not area. All four endpoints rotate with the wire.
        """
        f=self.junctionFill
        if f==0: return None
        R=pin.radius; r=self.diameter/2; d=R+r-self.overlap
        xi=(d*d+R*R-r*r)/(2*d); yi=np.sqrt(max(0.,R*R-xi*xi))
        start=np.arctan2(yi,xi-d)
        limit=np.arccos(np.clip((R-r)/d,-1.,1.))
        beta=(1-f)*start+f*limit
        n=np.array([np.cos(beta),np.sin(beta)])
        t=np.array([-n[1],n[0]])  # tangent ray directed toward pin
        W=np.array([d,0.])+r*n
        h=d*n[0]+r  # signed distance of tangent line from pin center
        # W has tangent coordinate -d*sin(beta); choose the first intersection.
        P=R*n if f==1 else h*n-np.sqrt(max(0.,(R-h)*(R+h)))*t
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
    latticeIndex: tuple[int,int] | None = None  # optional immutable axial (q,r) address

    def __post_init__(self):
        object.__setattr__(self,'center',tuple(self.center))
        if self.latticeIndex is not None:
            index=tuple(self.latticeIndex); ringPosition(index)
            object.__setattr__(self,'latticeIndex',index)
        if not self.name or len(self.center)!=2 or not np.all(np.isfinite([*self.center,self.diameter])) or self.diameter<=0 or (self.wire is not None and self.wire.diameter>self.diameter): raise ValueError('Invalid pin')

    @property
    def ring(self):
        """One-based lattice ring, or None for an explicitly unaddressed pin."""
        return None if self.latticeIndex is None else ringPosition(self.latticeIndex)[0]

    @property
    def position(self):
        """One-based CCW position within ring; first is the upper-right corner."""
        return None if self.latticeIndex is None else ringPosition(self.latticeIndex)[1]

    @property
    def radius(self): return self.diameter/2

    def section(self,z,tol):
        bridge=self.wire.bridge(self,z) if self.wire else None
        if bridge is None:
            return Cylinder(self.radius, self.center).section(tol)
        return circle(self.center, self.radius, tol, bridge[[0,3]])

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
        if self.shape == 'circle':
            return Cylinder(self.size).section(tol)
        return PolygonSurface(self.size, len(self.normals), self.clockingDeg).section()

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
        addresses=[p.latticeIndex for p in self.pins if p.latticeIndex is not None]
        if len(addresses)!=len(set(addresses)): raise ValueError('Duplicate lattice address')
        self.validateClearance()

    def plot(self, *, z: float | None = None, stations: int = 12):
        """Plot a transverse section or an axial geometry preview."""
        from numericalResearch.meshing.plotting import plotGeometry, plotSection
        return plotGeometry(self, stations=stations) if z is None else plotSection(self, z)

    def validateClearance(self):
        if self.minimumOuterGap<=0: raise ValueError('Wire/pin could intersect duct')
        for i,p in enumerate(self.pins):
            for q in self.pins[i+1:]:
                gap=np.linalg.norm(np.asarray(p.center)-q.center)-p.radius-q.radius
                if gap<=0: raise ValueError('Pin-to-pin intersection')
                a,b=p.wire,q.wire
                sync=a and b and p.diameter==q.diameter and (a.diameter,a.overlap,a.pitchLength,a.clockingDeg%360,a.handedness,a.junctionFill)==(b.diameter,b.overlap,b.pitchLength,b.clockingDeg%360,b.handedness,b.junctionFill)
                if a and b and not sync and gap<=a.protrusion+b.protrusion: raise ValueError('Independent wire envelopes may intersect')
                for w in (a,b):
                    if w and gap<=w.protrusion and not (w.secondaryJunctionFill>0 and w.protrusion-gap<=w.secondaryGapTolerance+1e-12):
                        raise ValueError('Potential secondary wire-to-pin contact; enable bounded secondary fill')

    def component(self,name):
        """Find a component by its stable name, independent of mesh resolution."""
        for item in self.components:
            if item.name==name: return item
        raise KeyError(name)

    def withPin(self,pin):
        """Replace one named pin in a new validated assembly."""
        if not isinstance(pin,Pin): raise TypeError('Expected Pin')
        if not any(p.name==pin.name for p in self.pins): raise KeyError(pin.name)
        return replace(self,pins=tuple(pin if p.name==pin.name else p for p in self.pins))

    def withWire(self,pinName,wire):
        """Replace or remove a wire without mutating the original geometry."""
        pin=self.component(pinName)
        if not isinstance(pin,Pin) or wire is not None and not isinstance(wire,Wire): raise TypeError('Expected pin name and Wire or None')
        return self.withPin(replace(pin,wire=wire))

    def pinAt(self,ring,position):
        """Get a pin by one-based ring/position. Raises KeyError if absent."""
        from .lattice import ringCoordinates
        addresses=ringCoordinates(ring)
        from numbers import Integral
        if not isinstance(position,Integral) or isinstance(position,bool) or not 1<=position<=len(addresses):
            raise KeyError((ring,position))
        target=addresses[position-1]
        for pin in self.pins:
            if pin.latticeIndex==target: return pin
        raise KeyError((ring,position))

    def pinsInRing(self,ring):
        """Existing pins of the requested ring, ordered counterclockwise."""
        from .lattice import ringCoordinates
        ringCoordinates(ring)  # validate ring number
        return tuple(sorted((p for p in self.pins if p.ring==ring),key=lambda p:p.position))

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

    def componentSections(self,z,chordTolerance=1e-5):
        """Named solid polygons; bridges belong to the originating wire."""
        self._checkZ(z); extra={c.name:[] for c in self.components}; bridges={c.name:[] for c in self.components}
        def add(p,q,b):
            extra[q.name].extend(b[[0,3]]); extra[p.wire.name].extend(b[[1,2]])
            bridges[p.wire.name].append(Polygon(b))
        for p in self.pins:
            if p.wire:
                b=p.wire.bridge(p,z)
                if b is not None: add(p,p,b)
        for p,q,b in secondaryBridges(self,z): add(p,q,b)
        solids={}
        for p in self.pins:
            solids[p.name]=circle(p.center,p.radius,chordTolerance,extra[p.name] or None)
            if p.wire:
                w=p.wire; shape=circle(w.center(p,z),w.diameter/2,chordTolerance,extra[w.name] or None)
                solids[w.name]=unary_union([shape,*bridges[w.name]])
        return solids

    def section(self,z,chordTolerance=1e-5):
        result=self.duct.section(chordTolerance).difference(unary_union(list(self.componentSections(z,chordTolerance).values())))
        if result.is_empty or not result.is_valid: raise RuntimeError('Invalid fluid section')
        return result

    def clearance(self,xyz):
        """Signed implicit fluid field and controlling component, independent of mesh."""
        from .fields import clearance
        return clearance(self,xyz)

    def contains(self,xy,z): return self.solidOwners(xy,z)==''

    def solidOwners(self,xy,z):
        """Classify points by solid exclusion ID; empty string denotes fluid."""
        self._checkZ(z); xy=np.asarray(xy,float); out=np.full(xy.shape[:-1],'',dtype=f'U{max(len(c.name) for c in self.components)}')
        out[~self.duct.contains(xy)]=self.duct.name
        for p,q,b in secondaryBridges(self,z): out[bridgeField(xy,b)<=0]=p.wire.name
        for p in self.pins:
            if p.wire: out[p.wire.contains(p,xy,z)]=p.wire.name
            out[np.sum((xy-p.center)**2,axis=-1)<=p.radius**2]=p.name
        return out

    def boundaryOwners(self,xy,z,chordTolerance):
        """Nearest original polygon boundary for exposed fluid-edge midpoints. Bridge belongs to wire."""
        import shapely as sh
        self._checkZ(z); points=sh.points(xy); candidates=[(self.duct.name,self.duct.section(chordTolerance).boundary)]
        candidates.extend((name,shape.boundary) for name,shape in self.componentSections(z,chordTolerance).items())
        dist=np.stack([sh.distance(points,b) for _,b in candidates]); ix=np.argmin(dist,axis=0)
        if np.any(np.min(dist,axis=0)>max(1e-10,chordTolerance*1e-4)): raise RuntimeError('Unclassified section boundary')
        return np.array([n for n,_ in candidates])[ix]
