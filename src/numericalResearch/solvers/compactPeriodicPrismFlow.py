"""Memory-efficient rotationally periodic prism assembly and checked sparse solves.

The physical equations are unchanged from PeriodicPrismFlow. Only the central
two angular rows and their six-cell stencil are needed. The full domain can
be reconstructed on request; it is not allocated during compact assembly.
"""
from dataclasses import replace
import numpy as np
from scipy.sparse.linalg import spilu, bicgstab, LinearOperator, splu
from .periodicPrismFlow import PeriodicPrismFlow
from numericalResearch.meshing.quality import prismQuality

class _StencilMesher:
    def __init__(self, mesher):
        self.base=mesher
        self.angularPoints=mesher.angularPoints
        self.symmetricDiagonals=mesher.symmetricDiagonals
    def arrays(self,g,dimension):
        if dimension!=3: raise ValueError('Prism stencil requires dimension 3')
        p,c,kind,r,z=replace(self.base,angularPoints=8).arrays(g,dimension)
        k=np.rint(np.mod(np.arctan2(p[:,1],p[:,0]),2*np.pi)*8/(2*np.pi)).astype(int)%8
        rho=np.linalg.norm(p[:,:2],axis=1)
        theta=k*2*np.pi/self.angularPoints
        p[:,:2]=rho[:,None]*np.column_stack((np.cos(theta),np.sin(theta)))
        return p,c[np.all(k[c]<=6,axis=1)],kind,r,z

class CompactPeriodicPrismFlow(PeriodicPrismFlow):
    """Equivalent two-angular-cell restriction, without allocating full mesh."""
    def __init__(self,g,mesher,mode,dt=.02,heat=20000.,speed=.05):
        self.mesher=mesher
        super().__init__(g,_StencilMesher(mesher),mode,dt,heat,speed)
        p=self.e.p;c=self.e.c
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
    def solve(self,A,b,fixed,free,bc):
        x=bc.copy()
        mat=A[free][:,free].tocsc()
        rhs=b[free]-A[free][:,fixed]@bc[fixed]
        key=self.solveCalls%(4 if self.mode=='sst' else 2)
        self.solveCalls+=1
        if key not in self._pre:
            try: self._pre[key]=spilu(mat,drop_tol=1e-3,fill_factor=8)
            except RuntimeError: self._pre[key]=None
        pre=self._pre[key];norm=np.linalg.norm(rhs)
        if norm==0: v=np.zeros_like(rhs);info=0
        elif pre is None: v=np.zeros_like(rhs);info=1
        else: v,info=bicgstab(mat,rhs,M=LinearOperator(mat.shape,matvec=pre.solve),rtol=1e-10,atol=0.,maxiter=150)
        err=np.linalg.norm(mat@v-rhs)/max(norm,1e-300)
        if info!=0 or not np.isfinite(err) or err>1e-9:
            v=splu(mat).solve(rhs);self.fallbacks+=1
            err=np.linalg.norm(mat@v-rhs)/max(norm,1e-300)
        if not np.isfinite(err) or err>1e-9: raise RuntimeError('Sparse linear residual exceeds tolerance')
        self.linearResidual=max(self.linearResidual,err)
        x[free]=v
        return x
    def fullMesh(self):
        return self.mesher.arrays(self.g,3)[:2]
    def fullFields(self):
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
        ref,_=keys(self.repPoints);ids,theta=keys(p)
        table=np.full(int(ref.max())+1,-1,int);table[ref]=np.arange(self.n)
        ix=table[ids]
        if np.any(ix<0):raise RuntimeError('Unmatched periodic node')
        u=self.u[ix];c=np.cos(theta);s=np.sin(theta)
        return np.column_stack((c*u[:,0]-s*u[:,1],s*u[:,0]+c*u[:,1],u[:,2])),self.T[ix],self.p[ix]
