"""Reusable mesh-only configuration; no physical solver options."""
from dataclasses import dataclass, asdict, field
from numbers import Integral
import numpy as np
from .seeds import BundleSeeds
from .inflation import InflationZone
from .seededMesh import meshSeededSection, meshSeededVolume
from numericalResearch.geometry.planes import AxisPlane

@dataclass(frozen=True)
class RefinementSettings:
    """Quality-driven bounded passes; maxSizeRatio is an adjacent area/volume ratio.\n\n    Triangles use edge-candidate scoring, coarse-side grading and backtracking\n    smoothing. maxFlips enables quality-improving interior diagonal changes.\n    Inflation strips are reserved separately; only the core is refined.\n    """
    iterations: int = 2
    targetQuality: float = .2
    maxSplitFraction: float = .15
    maxSplits: int = 300
    maxSmooth: int = 1000
    maxFlips: int = 0
    maxCollapses: int = 100
    maxAspectRatio: float = 8.
    maxSizeRatio: float = 12.
    maxElementSize: float = np.inf
    minEdge: float = 1e-7

    def __post_init__(self):
        counts=(self.iterations,self.maxSplits,self.maxSmooth,self.maxFlips,self.maxCollapses)
        if any(not isinstance(x,Integral) or isinstance(x,bool) or x<0 for x in counts) or not 0<=self.targetQuality<=1 or not 0<=self.maxSplitFraction<=1 or not np.isfinite([self.maxAspectRatio,self.maxSizeRatio,self.minEdge]).all() or min(self.maxAspectRatio,self.maxSizeRatio)<1 or self.minEdge<=0 or not self.maxElementSize>0: raise ValueError('Invalid refinement settings')

    def options(self):
        d=asdict(self); d.pop('iterations'); return d

@dataclass(frozen=True)
class SeededMesher:
    """A reusable meshing strategy; holds settings, never geometry or results."""
    seeds: BundleSeeds = field(default_factory=BundleSeeds)
    zones: tuple[InflationZone,...] = ()
    refinement: RefinementSettings = field(default_factory=RefinementSettings)
    chordTolerance: float = 5e-6

    def __post_init__(self):
        object.__setattr__(self,'zones',tuple(self.zones))
        if not isinstance(self.seeds,BundleSeeds) or not isinstance(self.refinement,RefinementSettings) or any(not isinstance(z,InflationZone) for z in self.zones) or not np.isfinite(self.chordTolerance) or self.chordTolerance<=0: raise ValueError('Invalid seeded mesher settings')

    def section(self,geometry,plane=AxisPlane(),sampleSpacing=None,**options):
        if plane.axis=='z':
            return meshSeededSection(geometry,plane.coordinate,self.seeds,self.zones,axis=plane.axis,chordTolerance=self.chordTolerance,coreRefinementIterations=self.refinement.iterations,coreRefinementOptions=self.refinement.options(),**options)
        if self.zones: raise ValueError('Longitudinal sections require a strategy without transverse inflation zones')
        if sampleSpacing is not None: options['sampleSpacing']=sampleSpacing
        return meshSeededSection(geometry,plane.coordinate,self.seeds,axis=plane.axis,chordTolerance=self.chordTolerance,refinementIterations=self.refinement.iterations,refinementOptions=self.refinement.options(),**options)

    def volume(self,geometry,zRange=None,elementType='prism',**options):
        span=(0.,geometry.length) if zRange is None else zRange
        return meshSeededVolume(geometry,span,self.seeds,self.zones,elementType=elementType,chordTolerance=self.chordTolerance,coreRefinementIterations=self.refinement.iterations,coreRefinementOptions=self.refinement.options(),**options)
