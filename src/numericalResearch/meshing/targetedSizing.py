"""Geometry-driven sizing policies for targeted swept meshes; SI units."""
from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree
from scipy.special import erf
import shapely as sh
from shapely.geometry import LineString
from shapely.ops import nearest_points

Array = NDArray[np.float64]


@dataclass(frozen=True)
class AngularDistribution:
    """Monotone periodic angular map; density follows wire and candidate wake."""
    wireBias: float = .42
    wakeBias: float = .16
    wakeOffset: float = .65  # radians, downstream of wire in screw coordinates

    wireWidth: float = .35
    wakeWidth: float = .55

    def __post_init__(self):
        if min(self.wireBias,self.wakeBias,self.wakeOffset)<0 or self.wireBias+self.wakeBias>=.85:
            raise ValueError("Angular map must remain monotone")
        if min(self.wireWidth,self.wakeWidth)<=0:
            raise ValueError("Angular concentration widths must be positive")

    @staticmethod
    def _bump(x: Array,width: float) -> tuple[Array,Array]:
        """Periodic integral of a localized, zero-mean Gaussian concentration.

        Unlike a global sine warp, this moves nodes only a modest angular
        distance from their stationary addresses. That is important when an
        inner ring must connect to a nonrotating multi-pin support ring.
        """
        x=(x+np.pi)%(2*np.pi)-np.pi
        scale=width*np.sqrt(np.pi/2)
        mean=scale*erf(np.pi/(np.sqrt(2)*width))/np.pi
        integral=(scale*erf(x/(np.sqrt(2)*width))-mean*x)/(1-mean)
        derivative=(np.exp(-.5*(x/width)**2)-mean)/(1-mean)
        return integral,derivative

    def map(self,theta: Array,phase: Array,handedness: int=1) -> Array:
        x=theta-phase
        return theta-self.wireBias*self._bump(x,self.wireWidth)[0]-self.wakeBias*self._bump(x+handedness*self.wakeOffset,self.wakeWidth)[0]

    def derivative(self,theta: Array,phase: Array,handedness: int=1) -> Array:
        x=theta-phase
        return 1-self.wireBias*self._bump(x,self.wireWidth)[1]-self.wakeBias*self._bump(x+handedness*self.wakeOffset,self.wakeWidth)[1]


@dataclass(frozen=True)
class GapGrading:
    """Fixed count, physically stretched intervals with independent wall layers."""
    growth: float=1.35

    def __post_init__(self):
        if not np.isfinite(self.growth) or self.growth<1:
            raise ValueError("Gap growth must be >=1")

    def fractions(self,count: int,twoSided: bool=True) -> Array:
        if count<1:raise ValueError("Positive gap count required")
        i=np.arange(count)
        weights=self.growth**(np.minimum(i,count-1-i) if twoSided else i)
        return np.r_[0.,np.cumsum(weights)/weights.sum()]

    def distances(self,gap: Array,first: Array,layers: int,count: int,twoSided: bool=True) -> Array:
        """Prescribed inner layers + graded remainder; clip only if space is insufficient."""
        if not 0<=layers<count:raise ValueError("Inflation must leave at least one gap cell")
        gap=np.asarray(gap,float); first=np.asarray(first,float)
        offsets=np.cumsum(first[...,None]*self.growth**np.arange(layers),axis=-1)
        H=offsets[...,-1] if layers else np.zeros_like(gap)
        scale=np.minimum(1.,.8*gap/np.maximum(H,1e-30))
        offsets=offsets*scale[...,None]; H=H*scale
        f=self.fractions(count-layers,twoSided)
        return np.concatenate((np.zeros_like(gap)[...,None],offsets,H[...,None]+(gap-H)[...,None]*f[1:]),axis=-1)


@dataclass(frozen=True)
class WakeSizing:
    lengthDiameters: float=3.
    widthDiameters: float=1.25
    spacingFactor: float=.65
    phaseSamples: int=9

    def __post_init__(self):
        if min(self.lengthDiameters,self.widthDiameters,self.spacingFactor)<=0 or self.phaseSamples<2:
            raise ValueError("Invalid geometric wake guide")


class CoreGuideField:
    """Stationary envelope of gap probes and candidate wake paths over wire phase.

    Only a meshing prior, not a CFD prediction. A smooth distance ramp avoids
    imposing tiny target spacing across the entire stationary subchannel core.
    """
    def __init__(self,geometry,spacing: float,gapTarget: int,wake: WakeSizing,chordTolerance: float):
        self.spacing=spacing; self.trees=[]
        bins: dict[float,list[Array]]={}
        self.wakePaths=[]; self.gapPaths=[]
        def add(points,h):
            h=max(.35*spacing,min(spacing,float(h)))
            key=round(h/spacing,2)*spacing
            bins.setdefault(key,[]).append(np.asarray(points))
        for z in np.linspace(0.,geometry.length,wake.phaseSamples):
            fluid=geometry.section(float(z),chordTolerance)
            solids=[p.solidSection(float(z),chordTolerance) for p in geometry.pins]
            for i,p in enumerate(geometry.pins):
                if p.wire:
                    w=p.wire; c=np.asarray(w.center(p,float(z)))
                    radial=(c-np.asarray(p.center)); radial/=np.linalg.norm(radial)
                    tangent=w.handedness*np.array([radial[1],-radial[0]])
                    for shift in np.linspace(-.5,.5,3)*wake.widthDiameters*w.diameter:
                        path=c+radial*shift+np.linspace(.55,wake.lengthDiameters,12)[:,None]*w.diameter*tangent
                        path=path[sh.contains_xy(fluid,*path.T)]
                        if len(path):add(path,spacing*wake.spacingFactor);self.wakePaths.append(path.tolist())
                for solid in solids[i+1:]+[geometry.duct.section(chordTolerance).boundary]:
                    a,b=nearest_points(solids[i],solid)
                    a,b=np.asarray(a.coords[0]),np.asarray(b.coords[0]); d=np.linalg.norm(b-a)
                    if d<=1e-12 or not fluid.buffer(2e-10).covers(LineString([a,b])):continue
                    path=a+np.linspace(0.,1.,gapTarget+1)[:,None]*(b-a)
                    add(path,d/gapTarget);self.gapPaths.append(path.tolist())
        self.trees=[(h,cKDTree(np.vstack(points))) for h,points in bins.items()]

    def __call__(self,points: Array) -> Array:
        field=np.full(len(points),np.inf)
        for h,tree in self.trees:
            field=np.minimum(field,h+.7*tree.query(points)[0])
        return field
