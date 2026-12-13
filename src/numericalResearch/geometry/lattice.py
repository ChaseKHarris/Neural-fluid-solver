"""One-based hexagonal ring addressing in a triangular axial lattice."""
from numbers import Integral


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
