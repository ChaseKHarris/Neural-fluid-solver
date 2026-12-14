"""Memory-efficient rotationally periodic prism assembly and checked sparse solves.

The physical equations are unchanged from PeriodicPrismFlow. Only the central
two angular rows and their six-cell stencil are needed. The full domain can
be reconstructed on request; it is not allocated during compact assembly.
"""
import numpy as np
from scipy.sparse import spmatrix
from scipy.sparse.linalg import spilu, bicgstab, LinearOperator, splu
from .periodicPrismFlow import PeriodicPrismFlow
from numericalResearch.materials import Liquid
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.geometry.annularDomain import AnnularDomain
from numericalResearch.meshing.steppedMesh import PeriodicPrismStencil
from numericalResearch.meshing.quality import prismQuality

class CompactPeriodicPrismFlow(PeriodicPrismFlow):
    """Equivalent two-angular-cell restriction, without allocating full mesh."""
    def __init__(self, g: AnnularDomain, stencil: PeriodicPrismStencil,
                 mode: str, dt: float = .02, heat: float = 20000., speed: float = .05,
                 *, liquid: Liquid = Liquid(), turbulenceIntensity: float = .05,
                 turbulenceLengthScaleFraction: float = .07,
                 turbulentPrandtl: float = .9, pressureStabilization: float = .02,
                 linearTolerance: float = 1e-10, residualTolerance: float = 1e-9,
                 iluDropTolerance: float = 1e-3, iluFillFactor: float = 8,
                 maxLinearIterations: int = 150,
                 progress: SolverProgress | None = None) -> None:
        """Assemble a prebuilt stencil and configure checked iterative linear solves.

        The caller explicitly constructs the stencil before initializing the solver.
        """
        if not 0 < linearTolerance <= residualTolerance < 1:
            raise ValueError('Invalid linear tolerances')
        if iluDropTolerance <= 0 or iluFillFactor < 1 or maxLinearIterations < 1:
            raise ValueError('Invalid iterative solver controls')
        self.linearTolerance = linearTolerance
        self.residualTolerance = residualTolerance
        self.iluDropTolerance = iluDropTolerance
        self.iluFillFactor = iluFillFactor
        self.maxLinearIterations = maxLinearIterations
        # The preferred input is a prebuilt mesh stencil, not a meshing strategy.
        if not isinstance(stencil, PeriodicPrismStencil) or not stencil.compact:
            raise TypeError('Expected a prebuilt PeriodicPrismStencil')
        self.stencil = stencil
        super().__init__(
            g, self.stencil, mode, dt, heat, speed,
            liquid=liquid,
            turbulenceIntensity=turbulenceIntensity,
            turbulenceLengthScaleFraction=turbulenceLengthScaleFraction,
            turbulentPrandtl=turbulentPrandtl,
            pressureStabilization=pressureStabilization,
            progress=progress,
        )
        p=self.e.p
        c=self.e.c
        k=np.rint(np.mod(np.arctan2(p[:,1],p[:,0]),2*np.pi)*self.nt/(2*np.pi)).astype(int)%self.nt
        rep=c[np.all((k[c]>=2)&(k[c]<=4),axis=1)]
        q=prismQuality(p,rep)
        self.fullCount=len(rep)*self.nt//2
        self.fullNodeCount=self.n*self.nt//2
        self.quality=dict(minQ=float(q['quality'].min()),q01=float(np.quantile(q['quality'],.01)),pctBelow005=float(100*np.mean(q['quality']<.05)),minSJ=float(q['scaledJacobian'].min()),minDet=float(q['minimumDeterminant'].min()),maxAspect=float(q['aspect'].max()))
        self.repPoints=p[self.mid]
        self.fullPoints=self.fullCells=self.fullMap=self.fullTheta=None
        self._pre={}
        self.linearResidual=0.
        self.fallbacks=0
        self.solveCalls=0
    def solve(self, A: spmatrix, b: np.ndarray, fixed: np.ndarray, free: np.ndarray, bc: np.ndarray, stage: str) -> np.ndarray:
        """Solve the constrained sparse system and check its algebraic residual."""
        x=bc.copy()
        mat=A[free][:,free].tocsc()
        rhs=b[free]-A[free][:,fixed]@bc[fixed]
        key=self.solveCalls%(4 if self.mode=='sst' else 2)
        self.solveCalls+=1
        if key not in self._pre:
            try:
                self._pre[key]=spilu(mat,drop_tol=self.iluDropTolerance,fill_factor=self.iluFillFactor)
            except RuntimeError:
                self._pre[key]=None
        pre=self._pre[key]
        norm=np.linalg.norm(rhs)
        iterations = 0
        method = 'BiCGSTAB'
        if norm==0:
            method = 'zero RHS'
            v=np.zeros_like(rhs)
            info=0
        elif pre is None:
            v=np.zeros_like(rhs)
            info=1
        else:
            def report(xk: np.ndarray) -> None:
                nonlocal iterations
                iterations += 1
                if self.progress is not None:
                    residual = np.linalg.norm(mat @ xk - rhs) / max(norm, 1e-300)
                    self.progress.emit(stage, 'relative algebraic residual', residual, iterations, method)
            v,info=bicgstab(mat,rhs,M=LinearOperator(mat.shape,matvec=pre.solve),rtol=self.linearTolerance,atol=0.,maxiter=self.maxLinearIterations,callback=report)
        err=np.linalg.norm(mat@v-rhs)/max(norm,1e-300)
        if info!=0 or not np.isfinite(err) or err>self.residualTolerance:
            v=splu(mat).solve(rhs)
            self.fallbacks+=1
            method = 'LU fallback'
            err=np.linalg.norm(mat@v-rhs)/max(norm,1e-300)
        if not np.isfinite(err) or err>self.residualTolerance:
            raise RuntimeError('Sparse linear residual exceeds tolerance')
        self.linearResidual=max(self.linearResidual,err)
        if self.progress is not None:
            self.progress.emit(stage, 'relative algebraic residual', err, iterations if method == 'BiCGSTAB' else None, method)
        x[free]=v
        return x
    def fullMesh(self) -> tuple[np.ndarray, np.ndarray]:
        """Build the full Cartesian mesh only when requested."""
        return self.stencil.fullMesh()
    def fullFields(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return Cartesian full-circle fields in common mesh point order."""
        p,_=self.fullMesh()
        def keys(x):
            angle=np.mod(np.arctan2(x[:,1],x[:,0]),2*np.pi)
            k=np.rint(angle*self.nt/(2*np.pi)).astype(int)%self.nt
            r=np.linalg.norm(x[:,:2],axis=1)
            # Quantization only for exact ring/plane identifiers, not field interpolation.
            ri=np.searchsorted(self.r,r-1e-12)
            zi=np.searchsorted(self.z,x[:,2]-1e-12)
            return (zi*len(self.r)+ri)*2+k%2,angle
        ref,_=keys(self.repPoints)
        ids,theta=keys(p)
        table=np.full(int(ref.max())+1,-1,int)
        table[ref]=np.arange(self.n)
        ix=table[ids]
        if np.any(ix<0):
            raise RuntimeError('Unmatched periodic node')
        u=self.u[ix]
        c=np.cos(theta)
        s=np.sin(theta)
        return np.column_stack((c*u[:,0]-s*u[:,1],s*u[:,0]+c*u[:,1],u[:,2])),self.T[ix],self.p[ix]
