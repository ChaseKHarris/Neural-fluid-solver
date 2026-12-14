"""Triangular-lattice factory for explicit Pin/Wire/Duct objects."""
from dataclasses import dataclass,replace
from functools import cached_property
import numpy as np
from .components import BundleGeometry,Duct,Pin,Wire
from .lattice import RingPositionGrid

@dataclass(frozen=True)
class HelicalBundle:
    pinDiameter: float  # pin diameter [m]
    pinPitch: float  # triangular lattice center spacing [m]
    rings: int  # surrounding rings: 0=1 pin, 1=7, 2=19
    length: float  # axial extent [m]
    outerSize: float  # circle radius or regular polygon apothem [m]
    outerShape: str = 'circle'  # circle, triangle, hexagon
    outerClockingDeg: float = 0.  # first polygon side normal [deg]
    latticeClockingDeg: float = 0.  # rotation of lattice and ring addresses [deg]
    wireDiameter: float = 0.  # transverse wire diameter [m]; zero disables
    wireOverlap: float = 0.  # radial penetration [m]
    wrapPitch: float = 1.  # axial length per complete wire revolution [m]
    wireClockingDeg: float = 0.  # common starting phase [deg]
    handedness: int = 1  # +1 or -1 rotation with z
    junctionFill: float = 0.  # 0 original circular junction; 1 full tangent bridge

    secondaryGapTolerance: float = 0.  # wire-to-other-pin activation gap [m]
    secondaryJunctionFill: float = 0.  # optional neighboring pin bridge

    def __post_init__(self):
        if not np.all(np.isfinite([self.pinDiameter,self.pinPitch,self.length,self.outerSize,self.outerClockingDeg,self.latticeClockingDeg,self.wireDiameter,self.wireOverlap,self.wrapPitch,self.wireClockingDeg,self.junctionFill])) or min(self.pinDiameter,self.pinPitch,self.length,self.outerSize,self.wrapPitch)<=0 or not isinstance(self.rings,int) or self.rings<0 or self.wireDiameter<0 or not 0<=self.junctionFill<=1 or self.handedness not in (-1,1) or (self.wireDiameter==0 and (self.wireOverlap!=0 or self.junctionFill!=0)): raise ValueError('Invalid bundle parameters')
        self.assembly  # validate actual components and clearance

    @cached_property
    def grid(self):
        return RingPositionGrid(self.pinPitch,self.rings,self.latticeClockingDeg)

    @cached_property
    def assembly(self):
        qr=[self.grid.axial(*address) for address in self.grid.addresses()]
        # Keep deterministic component names independent of enumeration order.
        qr.sort(key=lambda a:(max(abs(a[0]),abs(a[1]),abs(sum(a))),a))
        centers=[self.grid.xyFromAxial(address) for address in qr]
        pins=[]
        for i,c in enumerate(centers):
            name=f'pin-{i:03d}'; w=Wire(name+'/wire',self.wireDiameter,self.wrapPitch,self.wireClockingDeg,self.wireOverlap,self.handedness,self.junctionFill,self.secondaryGapTolerance,self.secondaryJunctionFill) if self.wireDiameter else None
            pins.append(Pin(name,tuple(c),self.pinDiameter,w,latticeIndex=qr[i]))
        return BundleGeometry(tuple(pins),Duct(self.outerSize,self.outerShape,self.outerClockingDeg),self.length)

    def component(self,name): return self.assembly.component(name)
    def withPin(self,pin): return self.assembly.withPin(pin)
    def withWire(self,pinName,wire): return self.assembly.withWire(pinName,wire)
    def pinAt(self,ring,position): return self.assembly.pinAt(ring,position)
    def pinsInRing(self,ring): return self.assembly.pinsInRing(ring)

    @property
    def pins(self): return self.assembly.pins
    @property
    def duct(self): return self.assembly.duct
    @property
    def components(self): return self.assembly.components
    @property
    def pinCenters(self): return np.array([p.center for p in self.pins])
    @property
    def sideNormals(self): return self.duct.normals
    @property
    def protrusion(self): return self.wireDiameter-self.wireOverlap
    @property
    def minimumOuterGap(self): return self.assembly.minimumOuterGap
    @property
    def minimumGap(self): return self.assembly.minimumGap
    @property
    def bounds(self): return self.assembly.bounds
    def angle(self,z):
        self.assembly._checkZ(z); return np.deg2rad(self.wireClockingDeg)+self.handedness*2*np.pi*z/self.wrapPitch
    def wireCenters(self,z):
        self.assembly._checkZ(z); return np.array([p.wire.center(p,z) for p in self.pins if p.wire])
    def outerPolygon(self,chordTolerance=1e-5): return self.duct.section(chordTolerance)
    def section(self,z,chordTolerance=1e-5): return self.assembly.section(z,chordTolerance)
    def clearance(self,xyz): return self.assembly.clearance(xyz)
    def contains(self,xy,z): return self.assembly.contains(xy,z)
    def solidOwners(self,xy,z): return self.assembly.solidOwners(xy,z)
    def boundaryOwners(self,xy,z,chordTolerance): return self.assembly.boundaryOwners(xy,z,chordTolerance)
    def withPinWire(self,index,wire):
        """Return explicit BundleGeometry with selected wire replaced or removed (None)."""
        return self.assembly.withWire(self.pins[index].name,wire)
