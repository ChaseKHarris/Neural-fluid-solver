"""Incompressible eddy-viscosity closures: laminar and SST-2003m.
Reference: https://tmbwg.github.io/turbmodels/sst.html . All rates kinematic.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Laminar:
    turbulentPrandtl: float = .9

    def viscosity(self,nu,k,omega,distance,gradU,gradK,gradOmega):
        return np.zeros(gradU.shape[:-2])


@dataclass(frozen=True)
class SST:
    turbulentPrandtl: float = .9
    kFloor: float = 1e-14
    omegaFloor: float = 1e-10
    betaStar: float = .09
    a1: float = .31

    def __post_init__(self):
        if not np.isfinite([self.turbulentPrandtl,self.kFloor,self.omegaFloor,self.betaStar,self.a1]).all() or min(self.turbulentPrandtl,self.kFloor,self.omegaFloor,self.betaStar,self.a1)<=0: raise ValueError('Invalid SST settings')

    @staticmethod
    def inlet(speed,intensity,lengthScale):
        if min(speed,intensity,lengthScale)<=0: raise ValueError('Positive turbulence inlet scales required')
        k=1.5*(speed*intensity)**2; return k,np.sqrt(k)/(.09**.25*lengthScale)

    def coefficients(self,nu,k,omega,distance,gradU,gradK,gradOmega):
        k=np.maximum(k,self.kFloor); w=np.maximum(omega,self.omegaFloor); y=np.maximum(distance,1e-15)
        dot=np.sum(gradK*gradOmega,axis=-1); cd=np.maximum(2*.856*dot/w,1e-10)
        a=np.sqrt(k)/(self.betaStar*w*y); b=500*nu/(y*y*w)
        f1=np.tanh(np.minimum(np.minimum(np.maximum(a,b),4*.856*k/(cd*y*y)),20.)**4)
        f2=np.tanh(np.minimum(np.maximum(2*a,b),20.)**2)
        strain=(gradU+np.swapaxes(gradU,-1,-2))/2; S=np.sqrt(2*np.sum(strain**2,axis=(-2,-1)))
        nut=self.a1*k/np.maximum(self.a1*w,S*f2); P=np.minimum(nut*S*S,10*self.betaStar*k*w)
        blend=lambda a,b:f1*a+(1-f1)*b
        return dict(nut=nut,F1=f1,F2=f2,production=P,omegaProduction=blend(5/9,.44)*P/nut,beta=blend(.075,.0828),sigmaK=blend(.85,1.),sigmaOmega=blend(.5,.856),cross=2*(1-f1)*.856*dot/w)

    def viscosity(self,*args): return self.coefficients(*args)['nut']


@dataclass(frozen=True)
class PrescribedSST(SST):
    """Algebraic SST eddy-viscosity comparison with prescribed k and omega.

    Uses the SST viscosity limiter on the supplied initialized fields but
    does not solve either turbulence transport equation. It is not a distinct
    standard RANS SST model; SST() is the transported k-omega formulation.
    """
