"""Parametric sectioned solid exclusions in a circular or regular polygonal duct.

SI lengths [m], angles [degrees]. Wire circles are defined in transverse planes,
not in planes normal to the helical centerline. The fluid is the Boolean difference.
"""
from dataclasses import dataclass
import numpy as np
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union

@dataclass(frozen=True)
class HelicalBundle:
    pinDiameter: float  # diameter of each large circular exclusion
    pinPitch: float  # center-to-center distance on triangular lattice
    rings: int  # number of complete hexagonal rings around the central pin
    length: float  # axial domain extent, from z=0 to z=length
    outerSize: float  # circle radius or regular polygon apothem (half flat-to-flat)
    outerShape: str = 'circle'  # 'circle', 'triangle', or 'hexagon'
    outerClockingDeg: float = 0.0  # angle of first polygon outward normal, from +x
    latticeClockingDeg: float = 0.0  # rotation of the triangular lattice from +x
    wireDiameter: float = 0.0  # transverse circular attachment diameter; zero disables
    wireOverlap: float = 0.0  # radial penetration into own pin; avoids point tangency
    wrapPitch: float = 1.0  # axial distance per complete turn (positive)
    wireClockingDeg: float = 0.0  # common starting angle at z=0, from +x
    handedness: int = 1  # +1: increasing angle with z; -1: decreasing

    def __post_init__(self):
        values=[self.pinDiameter,self.pinPitch,self.length,self.outerSize,self.outerClockingDeg,self.latticeClockingDeg,self.wireDiameter,self.wireOverlap,self.wrapPitch,self.wireClockingDeg]
        if not np.all(np.isfinite(values)) or min(self.pinDiameter,self.pinPitch,self.length,self.outerSize,self.wrapPitch)<=0:
            raise ValueError('Finite positive dimensions and wrap pitch required')
        if not isinstance(self.rings,int) or self.rings<0 or self.outerShape not in ('circle','triangle','hexagon') or self.handedness not in (-1,1):
            raise ValueError('Invalid lattice rings, enclosure shape or handedness')
        if self.wireDiameter<0 or (self.wireDiameter==0 and self.wireOverlap!=0) or (self.wireDiameter>0 and not 0<self.wireOverlap<self.wireDiameter/2):
            raise ValueError('For a wire require 0 < overlap < wire radius; zero diameter disables wire')
        if self.rings and self.pinPitch-self.pinDiameter-self.protrusion<=0:
            raise ValueError('Wire could close a pin-to-pin gap; increase pitch or overlap')
        if self.minimumOuterGap<=0:
            raise ValueError('Exclusion envelope touches/crosses outer boundary')

    @property
    def protrusion(self):
        return self.wireDiameter-self.wireOverlap

    @property
    def pinCenters(self):
        n=self.rings
        qr=[(q,r) for q in range(-n,n+1) for r in range(-n,n+1) if max(abs(q),abs(r),abs(q+r))<=n]
        qr.sort(key=lambda a:(max(abs(a[0]),abs(a[1]),abs(sum(a))),a))
        p=self.pinPitch*np.array([(q+r/2,np.sqrt(3)*r/2) for q,r in qr]); a=np.deg2rad(self.latticeClockingDeg)
        return p@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])

    @property
    def sideNormals(self):
        if self.outerShape=='circle': return None
        n=3 if self.outerShape=='triangle' else 6
        a=np.deg2rad(self.outerClockingDeg)+np.arange(n)*2*np.pi/n
        return np.column_stack((np.cos(a),np.sin(a)))

    @property
    def minimumOuterGap(self):
        p=self.pinCenters; n=self.sideNormals
        extent=np.linalg.norm(p,axis=1).max() if n is None else (p@n.T).max()
        return self.outerSize-extent-self.pinDiameter/2-self.protrusion

    @property
    def minimumGap(self):
        inner=self.pinPitch-self.pinDiameter-self.protrusion if self.rings else np.inf
        return float(min(inner,self.minimumOuterGap))

    def angle(self,z):
        """Common attachment clocking angle [rad] at axial location z [m]."""
        if not np.isfinite(z) or not 0<=z<=self.length: raise ValueError('z outside domain')
        return np.deg2rad(self.wireClockingDeg)+self.handedness*2*np.pi*z/self.wrapPitch

    def wireCenters(self,z):
        a=self.angle(z)
        return self.pinCenters+(self.pinDiameter/2+self.wireDiameter/2-self.wireOverlap)*np.array([np.cos(a),np.sin(a)])

    @property
    def bounds(self):
        """(xmin,ymin,zmin,xmax,ymax,zmax) [m]."""
        if self.outerShape=='circle':
            R=self.outerSize; return (-R,-R,0.,R,R,self.length)
        p=self.outerPolygon().bounds
        return (p[0],p[1],0.,p[2],p[3],self.length)

    def outerPolygon(self,chordTolerance=1e-5):
        if self.outerShape=='circle': return _circle((0.,0.),self.outerSize,chordTolerance)
        n=len(self.sideNormals); a=np.deg2rad(self.outerClockingDeg)+(np.arange(n)+.5)*2*np.pi/n
        R=self.outerSize/np.cos(np.pi/n)
        return Polygon(R*np.column_stack((np.cos(a),np.sin(a))))

    def section(self,z,chordTolerance=1e-5):
        """Fluid polygon on an xy plane at z; circular arcs approximated to chord tolerance."""
        self.angle(z)
        solids=[_circle(c,self.pinDiameter/2,chordTolerance) for c in self.pinCenters]
        if self.wireDiameter: solids.extend(_circle(c,self.wireDiameter/2,chordTolerance) for c in self.wireCenters(z))
        result=self.outerPolygon(chordTolerance).difference(unary_union(solids))
        if result.is_empty or not result.is_valid: raise RuntimeError('Invalid/empty fluid section')
        return result

    def contains(self,xy,z):
        """Exact circular/polygon membership (strict interior), vectorized over xy points."""
        self.angle(z); xy=np.asarray(xy,dtype=float)
        normals=self.sideNormals
        inside=(np.sum(xy**2,axis=-1)<self.outerSize**2) if normals is None else np.all(xy@normals.T<self.outerSize,axis=-1)
        for c in self.pinCenters: inside &= np.sum((xy-c)**2,axis=-1)>(self.pinDiameter/2)**2
        if self.wireDiameter:
            for c in self.wireCenters(z): inside &= np.sum((xy-c)**2,axis=-1)>(self.wireDiameter/2)**2
        return inside


def _circle(center,radius,tol):
    if not np.isfinite(tol) or tol<=0: raise ValueError('Positive chord tolerance required')
    angle=np.arccos(1-min(tol/radius,0.5))
    return Point(center).buffer(radius,quad_segs=max(8,int(np.ceil(np.pi/(4*angle)))))
