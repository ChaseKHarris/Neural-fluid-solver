"""Global transient POD and reusable exact-residual sparse factorization.

POD uses full-order quadrature and nonlinear assembly. A single global basis
per variable compresses both transverse and axial DOFs. Training uses only
selected past physical-time snapshots. No reference fields enter online RHS.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.linalg import solve
from scipy.sparse.linalg import splu,gmres,LinearOperator
from .planeGalerkin import fitPlaneBasis

@dataclass(frozen=True)
class ReuseSettings:
    relativeTolerance: float=1e-8
    maxCycles: int=2
    restart: int=25
    reuse: bool=True

class ReusedLinearSystems:
    """Reuse prior LU as a preconditioner; refactor if true residual fails."""
    def __init__(self,settings=ReuseSettings()):
        self.settings=settings;self.cache={};self.factorizations=0;self.reuses=0
        self.factorSeconds=0.;self.solveSeconds=0.
    def projectInitial(self,field,x,fixed,values):
        x=x.copy();x[fixed]=values;return x
    def solve(self,A,b,fixed,values,rtol,*,progress=None,stage="linear",field):
        free=np.ones(len(b),bool);free[fixed]=False;x=np.zeros(len(b));x[fixed]=values
        if not free.any():return x
        B=A[free][:,free].tocsc();rhs=(b-A@x)[free];key=(field,free.tobytes())
        tol=min(rtol,self.settings.relativeTolerance);scale=max(np.linalg.norm(rhs),1e-30)
        start=perf_counter();v=None
        if self.settings.reuse and key in self.cache:
            lu=self.cache[key]
            pre=LinearOperator(B.shape,matvec=lu.solve)
            candidate,info=gmres(B,rhs,M=pre,rtol=tol,atol=1e-12,restart=self.settings.restart,maxiter=self.settings.maxCycles)
            if info==0 and np.linalg.norm(B@candidate-rhs)<=max(tol*scale,1e-12):
                v=candidate;self.reuses+=1
        if v is None:
            t=perf_counter()
            self.cache.pop(key,None)
            lu=splu(B);self.factorSeconds+=perf_counter()-t;self.factorizations+=1
            v=lu.solve(rhs)
            if self.settings.reuse:self.cache[key]=lu
        residual=np.linalg.norm(B@v-rhs)/scale
        if not np.isfinite(v).all() or np.linalg.norm(B@v-rhs)>max(10*tol*scale,1e-11):raise RuntimeError(f"Full-order residual failure {field}: {residual}")
        x[free]=v;self.solveSeconds+=perf_counter()-start
        return x
    def diagnostics(self):
        return dict(factorizations=self.factorizations,reusedSolves=self.reuses,factorSeconds=self.factorSeconds,linearSeconds=self.solveSeconds)

@dataclass(frozen=True)
class GlobalPODSettings:
    velocityFraction: float=.5
    pressureFraction: float=.5
    temperatureFraction: float=.75
    kFraction: float=.5
    omegaFraction: float=.5
    maxModes: int=64
    trainingFraction: float=.75
    positivity: bool=True
    def fraction(self,name):return getattr(self,name+"Fraction")

class GlobalGalerkin:
    """Dense global reduced solves with exact boundary lifting.

    Pressure constant retains the net flux equation; scalar constants retain
    summed equations. Positive turbulence shifts are reported, not concealed.
    """
    def __init__(self,bases,settings):
        self.bases=bases;self.settings=settings;self.stats={};self.cache={}
        self.projectionSeconds=0.;self.factorSolveSeconds=0.
    def projection(self,field,fixed,size):
        key=(field,np.asarray(fixed).tobytes())
        if key in self.cache:return self.cache[key]
        if field=="momentum":
            from scipy.linalg import block_diag
            P=block_diag(self.bases["velocity"].modes,self.bases["pressure"].modes)
        else:P=self.bases[field].modes.copy()
        if len(P)!=size:raise ValueError("Basis dimension mismatch")
        P[fixed]=0.
        u,s,_=np.linalg.svd(P,full_matrices=False)
        P=u[:,s>1e-11];self.cache[key]=P;return P
    def projectInitial(self,field,x,fixed,values):
        P=self.projection(field,fixed,len(x));lift=np.zeros(len(x));lift[fixed]=values
        return lift+P@(P.T@(x-lift))
    def solve(self,A,b,fixed,values,rtol,*,progress=None,stage="linear",field):
        P=self.projection(field,fixed,len(b));lift=np.zeros(len(b));lift[fixed]=values
        start=perf_counter();rhs=b-A@lift;AP=A@P
        Ar=P.T@AP;br=P.T@rhs;self.projectionSeconds+=perf_counter()-start
        start=perf_counter();a=solve(Ar,br,assume_a="gen");x=lift+P@a;self.factorSolveSeconds+=perf_counter()-start
        free=np.ones(len(x),bool);free[fixed]=False
        correction=0.
        if self.settings.positivity and field in ("k","omega"):
            floor=1e-12 if field=="k" else 1e-10
            if x[free].min()<floor:
                correction=float(floor-x[free].min());x[free]+=correction
        residual=float(np.linalg.norm(P.T@(A@x-b))/max(np.linalg.norm(br),1e-30))
        prev=self.stats.get(field,{})
        self.stats[field]=dict(fullUnknowns=int(free.sum()),reducedUnknowns=P.shape[1],relativeProjectedResidual=residual,maxProjectedResidual=max(residual,prev.get("maxProjectedResidual",0.)),maxPositivityShift=max(correction,prev.get("maxPositivityShift",0.)),solves=prev.get("solves",0)+1)
        return x
    def diagnostics(self):
        return dict(bases={k:dict(rank=v.rank,retained=v.retained,enrichment=v.enrichment,dimension=v.modes.shape[1]) for k,v in self.bases.items()},systems=self.stats,projectionSeconds=self.projectionSeconds,factorSolveSeconds=self.factorSolveSeconds)

def trainGlobal(solver,states,settings):
    """Mass-weighted homogeneous basis for each field, with fixed BC lifting."""
    f=solver.fe;n=f.n;mass=f.load(f.shape,np.ones_like(f.W));mass/=mass.sum()
    bases={}
    for field in ("velocity","pressure","temperature","k","omega"):
        d=3 if field=="velocity" else 1;w=np.tile(mass,d)
        X=np.asarray([s[field].T.ravel() if field=="velocity" else s[field].ravel() for s in states])
        if field=="pressure":X=X/solver.liquid.density
        if field=="temperature":X=X-293.15
        if field=="pressure":fixed=np.empty(0,int)
        else:
            ids,_=solver.bc.fixed(field,0.,solver.wallOmega)
            fixed=np.concatenate([ids+i*n for i in range(d)])
        mask=np.zeros(d*n,bool);mask[fixed]=True
        c=np.r_[np.zeros(2*n),np.ones(n)] if d==3 else np.ones(n)
        fraction=min(settings.fraction(field),settings.maxModes/max(len(X),1))
        bases[field]=fitPlaneBasis(X,w,fraction,mask,c)
    return GlobalGalerkin(bases,settings)
