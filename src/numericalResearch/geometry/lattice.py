"""One-based hexagonal ring addressing in a triangular axial lattice."""
from numbers import Integral
from dataclasses import dataclass
import numpy as np


def ringCoordinates(ring):
    """Axial (q,r) positions, starting at +60 degrees, progressing CCW.

    Ring 1 is the center. Ring k>1 has 6*(k-1) locations.
    Coordinates are independent of the physical pitch and lattice rotation.
    """
    if not isinstance(ring, Integral) or isinstance(ring,bool) or ring<1:
        raise ValueError('Ring must be a positive integer')
    k=ring-1
    if k==0: return ((0,0),)
    q,r=0,k
    result=[]
    for dq,dr in ((-1,0),(0,-1),(1,-1),(1,0),(0,1),(-1,1)):
        for _ in range(k):
            result.append((q,r)); q+=dq; r+=dr
    return tuple(result)


def ringPosition(coordinates):
    """Map integer axial coordinates to (one-based ring, one-based position)."""
    if len(coordinates)!=2 or any(not isinstance(v,Integral) or isinstance(v,bool) for v in coordinates):
        raise ValueError('Expected two integer axial coordinates')
    q,r=coordinates; ring=1+max(abs(q),abs(r),abs(q+r))
    return ring,ringCoordinates(ring).index((q,r))+1


@dataclass(frozen=True)
class RingPositionGrid:
    """One-based triangular lattice: ring 1 is the center, ring 2 has six pins.

    pitch and origin use SI coordinates. clockingDeg rotates the default
    position 1 direction (+60 degrees) counterclockwise about origin.
    The grid can be unbounded (rings=None) or limited to a number of surrounding rings.
    """
    pitch: float
    rings: int | None = None
    clockingDeg: float = 0.
    origin: tuple[float, float] = (0., 0.)

    def __post_init__(self):
        object.__setattr__(self, "origin", tuple(self.origin))
        if len(self.origin)!=2 or not np.isfinite([self.pitch,self.clockingDeg,*self.origin]).all() or self.pitch<=0:
            raise ValueError("Invalid lattice pitch, origin or clocking")
        if self.rings is not None and (not isinstance(self.rings, Integral) or isinstance(self.rings,bool) or self.rings<0):
            raise ValueError("rings must count nonnegative surrounding rings")

    def addresses(self, ring=None):
        """All one-based (ring, position) pairs, in counterclockwise ring order."""
        if ring is None:
            if self.rings is None: raise ValueError("Specify a ring for an unbounded grid")
            return tuple((k,j) for k in range(1,self.rings+2) for j in range(1,len(ringCoordinates(k))+1))
        self._checkRing(ring)
        return tuple((ring,j) for j in range(1,len(ringCoordinates(ring))+1))

    def _checkRing(self, ring):
        ringCoordinates(ring)
        if self.rings is not None and ring>self.rings+1:
            raise ValueError("Ring outside grid")

    def axial(self, ring, position):
        """Convert a one-based ring address to integer axial (q,r)."""
        self._checkRing(ring)
        coords=ringCoordinates(ring)
        if not isinstance(position,Integral) or isinstance(position,bool) or not 1<=position<=len(coords):
            raise ValueError("Position outside ring")
        return coords[position-1]

    def address(self, axial):
        """Convert integer axial coordinates to a one-based address."""
        ring,position=ringPosition(axial)
        self._checkRing(ring)
        return ring,position

    def xyFromAxial(self, axial):
        """Physical XY coordinate for an integer axial address."""
        self.address(axial)
        q,r=axial
        a=np.deg2rad(self.clockingDeg)
        local=self.pitch*np.array([q+r/2,np.sqrt(3)*r/2])
        return tuple(local@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])+self.origin)

    def xy(self, ring, position):
        """Physical XY coordinate from one-based ring and position."""
        return self.xyFromAxial(self.axial(ring,position))

    def addressFromXY(self, xy, tolerance=None):
        """Recover an address from a lattice-center coordinate, rejecting off-grid points."""
        p=np.asarray(xy,float)
        if p.shape!=(2,) or not np.isfinite(p).all(): raise ValueError("Expected finite XY coordinate")
        a=np.deg2rad(self.clockingDeg)
        x,y=(p-self.origin)@np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])/self.pitch
        r=2*y/np.sqrt(3); q=x-r/2
        axial=tuple(np.rint([q,r]).astype(int))
        address=self.address(axial)
        tol=self.pitch*1e-8 if tolerance is None else tolerance
        if not np.isfinite(tol) or tol<0 or np.linalg.norm(p-self.xy(*address))>tol:
            raise ValueError("XY is not a lattice center within tolerance")
        return address

    def plot(self, *, labels=True):
        """Plot the finite ring grid, optionally labelling one-based addresses."""
        import matplotlib.pyplot as plt
        addresses=self.addresses()
        points=np.asarray([self.xy(*address) for address in addresses])*1000
        fig,ax=plt.subplots()
        ax.scatter(*points.T)
        if labels:
            for (x,y),address in zip(points,addresses): ax.annotate(str(address),(x,y),xytext=(4,4),textcoords="offset points")
        ax.set(xlabel="x (mm)",ylabel="y (mm)",aspect="equal")
        return fig
