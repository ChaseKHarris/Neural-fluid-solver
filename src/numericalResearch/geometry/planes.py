"""Physical axis-normal planes and geometry sections, independent of meshing."""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from shapely.ops import unary_union
from contourpy import contour_generator

def planeAxes(axis):
    if axis not in ('x','y','z'): raise ValueError('axis must be x, y or z')
    k='xyz'.index(axis); return k,tuple(i for i in range(3) if i!=k)


def liftPlane(points,axis,coordinate):
    p=np.asarray(points,float); k,uv=planeAxes(axis); xyz=np.empty((*p.shape[:-1],3)); xyz[...,k]=coordinate; xyz[...,list(uv)]=p; return xyz


def planePolygon(geometry,axis,coordinate,chordTolerance=1e-5,sampleSpacing=.0005,maxSampleCells=2_000_000):
    """Z: polygonal Boolean section; X/Y: contour of sampled implicit field.
    Longitudinal sections require independent sample-spacing convergence, especially
    at a wire-to-pin activation threshold. No arbitrary oblique cuts.
    """
    k,uv=planeAxes(axis); bounds=geometry.bounds; lo=np.asarray(bounds[:3]); hi=np.asarray(bounds[3:]);
    if not np.isfinite(coordinate) or not lo[k]<=coordinate<=hi[k] or sampleSpacing<=0: raise ValueError('Invalid plane')
    if axis=='z': return geometry.section(coordinate,chordTolerance)
    counts=np.ceil((hi-lo)/sampleSpacing).astype(int)+1
    if int(counts[uv[0]])*int(counts[uv[1]])>maxSampleCells: raise MemoryError('Plane sampling budget exceeded')
    a,b=[np.linspace(lo[i],hi[i],counts[i]) for i in uv]; X,Y=np.meshgrid(a,b); xyz=liftPlane(np.stack((X,Y),axis=-1),axis,coordinate).reshape(-1,3)
    f,_=geometry.clearance(xyz); f=f.reshape(X.shape)
    if f.max()<=0: raise ValueError('Plane contains no resolved fluid')
    coords,offsets=contour_generator(x=a,y=b,z=f,fill_type='OuterOffset').filled(0,float(f.max()+1))
    polys=[Polygon(p[o[0]:o[1]], [p[i:j] for i,j in zip(o[1:-1],o[2:])]) for p,o in zip(coords,offsets)]
    poly=unary_union([sh.make_valid(p) for p in polys]); parts=[p for p in sh.get_parts(poly) if p.geom_type=='Polygon' and p.area>0]; poly=unary_union(parts)
    if poly.is_empty or not poly.is_valid: raise RuntimeError('Invalid sampled section')
    return poly


@dataclass(frozen=True)
class AxisPlane:
    axis: str = 'z'
    coordinate: float = 0.

    def __post_init__(self):
        planeAxes(self.axis)
        if not np.isfinite(self.coordinate): raise ValueError('Invalid plane coordinate')

    def lift(self,points): return liftPlane(points,self.axis,self.coordinate)

    def project(self,xyz):
        _,uv=planeAxes(self.axis); return np.asarray(xyz)[...,list(uv)]

    def polygon(self,geometry,chordTolerance=1e-5,sampleSpacing=.0005,maxSampleCells=2_000_000):
        return planePolygon(geometry,self.axis,self.coordinate,chordTolerance,sampleSpacing,maxSampleCells)
