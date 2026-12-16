"""Linear finite-element quadrature and sparse assembly for existing mesh objects."""
import numpy as np
from numericalResearch.execution import ExecutionSettings
from .assembly import createAssembly
from .linear import solveLinear


def rule(kind):
    tri=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
    gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
    if kind=='triangle': return [(n,gt,1/6) for n in tri]
    if kind=='tetrahedron':
        a=(5+3*np.sqrt(5))/20; b=(5-np.sqrt(5))/20
        g=np.vstack((-np.ones(3),np.eye(3)))
        return [(n,g,1/24) for n in np.eye(4)*(a-b)+b]
    if kind=='prism':
        result=[]
        for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
            for n in tri:
                g=np.column_stack((np.vstack(((1-t)*gt,t*gt)),np.r_[-n,n]))
                result.append((np.r_[(1-t)*n,t*n],g,1/12))
        return result
    raise ValueError('Supported meshes: triangles, tetrahedra and prisms')


class FlowElements:
    """Quadrature snapshot. Coordinates in SI; 2D uses local plane coordinates."""
    def __init__(self,mesh,execution=ExecutionSettings()):
        self.mesh=mesh; self.cells=np.asarray(mesh.cells); self.points=np.asarray(mesh.points,float).copy(); self.xyz=mesh.nodeCoordinates(np.arange(mesh.nodeCount)); self.n=mesh.nodeCount; self.dim=self.points.shape[1]
        self.topology=mesh.faceTopology()
        if mesh.cellType=="prism":
            from numericalResearch.meshing.quality import prismQuality
            if np.any(prismQuality(self.points,self.cells)["minimumDeterminant"]<=0): raise ValueError("Nonpositive prism Jacobian")
        if self.topology.componentCount!=1 or not np.isfinite(self.points).all() or len(np.unique(self.cells))!=self.n: raise ValueError('Expected one connected mesh with all nodes active')
        x=self.points[self.cells]; N=[]; G=[]; W=[]
        for n,g,w in rule(mesh.cellType):
            J=np.einsum('eai,aj->eij',x,g); det=np.linalg.det(J)
            if np.any(det<=0): raise ValueError('Nonpositive quadrature Jacobian')
            N.append(n); G.append(np.einsum('aj,eji->eai',g,np.linalg.inv(J))); W.append(w*det)
        self.N=np.array(N); self.G=np.stack(G,axis=1); self.W=np.stack(W,axis=1); self.measure=self.W.sum(axis=1); self.h=self.measure**(1/self.dim)
        self.assembly=createAssembly(self.cells,self.n,execution)

    def at(self,x): return np.einsum('qa,ea...->eq...',self.N,np.asarray(x)[self.cells])
    def grad(self,x): return np.einsum('eqad,ea...->eq...d',self.G,np.asarray(x)[self.cells])
    def matrix(self,v): return self.assembly.matrix(v)
    def vector(self,v): return self.assembly.vector(v)
    def bilinear(self,a,b): return self.assembly.bilinear(self.W,a,b)
    def diffusion(self,coefficient): return self.assembly.diffusion(self.W,coefficient,self.G)
    def load(self,test,value): return self.assembly.load(self.W,test,value)
    def tau(self,velocity,diffusivity,rate,scale):
        return scale/np.sqrt((2*rate)**2+(2*np.linalg.norm(velocity,axis=-1)/self.h[:,None])**2+(4*diffusivity/self.h[:,None]**2)**2)
    @property
    def shape(self): return np.broadcast_to(self.N,self.G.shape[:-1])

    def ensureLaplacian(self):
        """Physical shape Laplacian for linearly mapped prism elements.

        The trilinear physical map can have nonzero second derivatives even
        though the transverse triangle basis is linear. Differentiate the
        physical gradients in reference coordinates and contract with J^-1.
        """
        if hasattr(self,"Laplacian"):return self.Laplacian
        kind=self.mesh.cellType
        out=np.zeros(self.G.shape[:-1])
        if kind in ("triangle","tetrahedron"):
            self.Laplacian=out;return out
        if kind!="prism":raise NotImplementedError(kind)
        X=self.points[self.cells];gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
        def gradient(r,s,t):
            N=np.array([1-r-s,r,s])
            d=np.column_stack((np.vstack(((1-t)*gt,t*gt)),np.r_[-N,N]))
            J=np.einsum("eai,aj->eij",X,d)
            inv=np.linalg.inv(J)
            return np.einsum("aj,eji->eai",d,inv),inv
        eps=1e-5
        for q,(N,_,_) in enumerate(rule("prism")):
            t=N[3:].sum();tri=N[:3]/(1-t);xi=np.array([tri[1],tri[2],t])
            _,K=gradient(*xi)
            for k in range(3):
                delta=np.eye(3)[k]*eps
                gp=gradient(*(xi+delta))[0];gm=gradient(*(xi-delta))[0]
                out[:,q]+=np.einsum("eaj,ej->ea",(gp-gm)/(2*eps),K[:,k,:])
        self.Laplacian=out;return out

    def faceRule(self,face):
        """Owner-oriented physical quadrature (ids, shape, xyz, outward area vector)."""
        ids=self.topology.faces[face]; ids=np.array(list(dict.fromkeys(ids.tolist())))
        x=self.points[ids]; xyz=self.xyz[ids]; owner=self.points[self.cells[self.topology.owner[face]]].mean(axis=0)
        if len(ids)==2:
            for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                n=np.array([1-t,t]); d=x[1]-x[0]; A=np.array([d[1],-d[0]])/2
                if A@(n@x-owner)<0: A=-A
                yield ids,n,n@xyz,A
        elif len(ids)==3:
            A=np.cross(x[1]-x[0],x[2]-x[0])/6
            if A@(x.mean(axis=0)-owner)<0: A=-A
            for n,_,_ in rule('triangle'): yield ids,n,n@xyz,A
        else:
            for s in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                    n=np.array([(1-s)*(1-t),s*(1-t),s*t,(1-s)*t]); ds=np.array([t-1,1-t,t,-t]); dt=np.array([s-1,-s,s,1-s]); A=np.cross(ds@x,dt@x)/4
                    if A@(n@x-owner)<0: A=-A
                    yield ids,n,n@xyz,A


def constrainedSolve(A,b,fixed,values,rtol=1e-9, *, progress=None, stage='linear'):
    fixed=np.asarray(fixed,int); values=np.asarray(values,float); free=np.ones(len(b),bool); free[fixed]=False; x=np.zeros(len(b)); x[fixed]=values
    if free.any():
        rhs=b[free]-A[free][:,fixed]@values
        result = solveLinear(A[free][:,free],rhs,method='lu',rtol=rtol,atol=1e-11)
        x[free] = result.solution
        if progress is not None:
            progress.emit(stage, 'relative algebraic residual', result.relativeResidual, method='LU')
    return x

