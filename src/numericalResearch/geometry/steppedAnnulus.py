"""Concentric sharp-shouldered annulus geometry, SI units."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class StepGeometry:
    a: float=.00762
    b: float=.0127
    c: float=.01016
    length: float=.0254
    z0: float=.01016
    z1: float=.01524
    def __post_init__(self):
        if not 0<self.a<self.c<self.b or not 0<self.z0<self.z1<self.length: raise ValueError('Invalid step geometry')
    @property
    def area(self): return np.pi*(self.b**2-self.a**2)
    @property
    def heatedArea(self): return 2*np.pi*(self.a*(self.length-self.z1+self.z0)+self.c*(self.z1-self.z0)+self.c**2-self.a**2)
    def wallDistance(self,r,z):
        return np.maximum(np.minimum.reduce([self.b-r,r-self.a,np.hypot(np.maximum(r-self.c,0),np.maximum(np.maximum(self.z0-z,z-self.z1),0))]),0)
