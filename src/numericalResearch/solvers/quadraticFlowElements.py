"""Curved mixed volume quadrature for the existing equal-order 3D flow solver."""
import numpy as np
from .assembly import createAssembly
from ..meshing.quadraticBasis import q8Basis,t6Basis,derivative

def transverseRule(n,order=3):
    if n==8:
        x,w=np.polynomial.legendre.leggauss(order)
        return np.array([(a,b,wa*wb) for a,wa in zip(x,w) for b,wb in zip(x,w)])
    # Positive degree-five triangle rule.
    a=[.05971587178977,.470142064105115,.470142064105115];b=[.797426985353087,.101286507323456,.101286507323456]
    N=np.array([[1/3]*3,*[a[i:]+a[:i] for i in range(3)],*[b[i:]+b[:i] for i in range(3)]])
    return np.column_stack((N[:,1:],np.r_[.225,[.132394152788506]*3,[.125939180544827]*3]/2))

def axial(t):
    return np.array([.5*t*(t-1),1-t*t,.5*t*(t+1)]),np.array([t-.5,-2*t,t+.5])

def cellRule(x,z,pitch,r,s,t):
    """Vectorized map on one group; x=(elements, section-node, XY)."""
    n=x.shape[1];fn=q8Basis if n==8 else t6Basis
    N=fn(r,s);g=derivative(fn,r,s);L,dL=axial(t);z0,z1=z.T;half=(z1-z0)/2;zz=(z1+z0)/2+half*t
    angle=2*np.pi*zz/pitch;c=np.cos(angle);si=np.sin(angle)
    R=np.stack((np.stack((c,-si),axis=-1),np.stack((si,c),axis=-1)),axis=1)
    p=np.einsum("a,eai->ei",N,x);xy=np.einsum("eij,ej->ei",R,p)
    J=np.zeros((len(x),3,3));J[:,:2,:2]=R@np.einsum("eai,aj->eij",x,g)
    J[:,0,2]=-2*np.pi/pitch*xy[:,1]*half;J[:,1,2]=2*np.pi/pitch*xy[:,0]*half;J[:,2,2]=half
    det=np.linalg.det(J)
    if np.any(det<=0):raise ValueError("Nonpositive curved volume Jacobian")
    d=np.concatenate((np.einsum("k,aj->kaj",L,g),np.einsum("k,a->ka",dL,N)[...,None]),axis=2).reshape(-1,3)
    G=np.einsum("aj,eji->eai",d,np.linalg.inv(J));shape=np.outer(L,N).ravel()
    return shape,G,det,np.column_stack((xy,zz)),J

class QuadraticFlowElements:
    def __init__(self,mesh,execution,*,deferMetric=False):
        self.mesh=mesh;self.cells=mesh.cells;self.points=mesh.points;self.xyz=mesh.points;self.n=mesh.nodeCount;self.dim=3;self.topology=mesh.faceTopology()
        # In bounded mode finish the sparse sort before allocating the large
        # dense quadrature caches: neither initialization uses the other.
        if deferMetric:
            print('FE_SETUP: building exact sparse contribution plan before quadrature',flush=True)
            self.assembly=createAssembly(self.cells,self.n,execution)
            if hasattr(self.assembly,'releaseMatrixKeys'):self.assembly.releaseMatrixKeys()
            print('FE_SETUP: sparse plan ready; initializing exact quadrature',flush=True)
        self.N=np.zeros((mesh.cellCount,27,24));self.G=np.zeros((mesh.cellCount,27,24,3));self.W=np.zeros((mesh.cellCount,27));self.scaledJacobian=np.ones(mesh.cellCount);self._metric=None if deferMetric else np.zeros((mesh.cellCount,27,3,3))
        for n,ids in ((8,np.flatnonzero(mesh.widths==8)),(6,np.flatnonzero(mesh.widths==6))):
            if not len(ids):continue
            c=self.cells[ids,:3*n];x=mesh.section["points"][mesh.sectionIds[c[:,:n]]];z=self.points[c[:,[0,2*n]],2]
            it=0
            for r,s,w in transverseRule(n):
                for t,wt in zip(*np.polynomial.legendre.leggauss(3)):
                    N,G,D,_,J=cellRule(x,z,float(mesh.section["pitch"]),r,s,t)
                    if self._metric is not None:
                        K=np.linalg.inv(J);self._metric[ids,it]=K.swapaxes(-1,-2)@K
                    self.N[ids,it,:3*n]=N;self.G[ids,it,:3*n]=G;self.W[ids,it]=D*w*wt
                    self.scaledJacobian[ids]=np.minimum(self.scaledJacobian[ids],D/np.prod(np.linalg.norm(J,axis=1),axis=1));it+=1
        self.measure=self.W.sum(axis=1);self.h=self.measure**(1/3)
        if not deferMetric:self.assembly=createAssembly(self.cells,self.n,execution)
        if deferMetric:print('FE_SETUP: quadrature initialized',flush=True)
    @property
    def metric(self):
        if self._metric is not None:return self._metric
        m=self.mesh
        out=np.zeros((m.cellCount,27,3,3))
        for n,ids in ((8,np.flatnonzero(m.widths==8)),(6,np.flatnonzero(m.widths==6))):
            for group in np.array_split(ids,max(1,(len(ids)+2047)//2048)):
                if not len(group):continue
                cells=self.cells[group,:3*n]; x=m.section['points'][m.sectionIds[cells[:,:n]]]
                bounds=self.points[cells[:,[0,2*n]],2];it=0
                for r,s,_ in transverseRule(n):
                    for t,_ in zip(*np.polynomial.legendre.leggauss(3)):
                        J=cellRule(x,bounds,float(m.section['pitch']),r,s,t)[-1]
                        K=np.linalg.inv(J);out[group,it]=K.swapaxes(-1,-2)@K;it+=1
        self._metric=out
        return out

    def pressureProlongation(self):
        """Continuous Q1/P1 x P1 pressure in the quadratic nodal space.

        Interpolate midside pressure by convex corner weights in reference
        coordinates, not physical distances on curved geometry.
        """
        if hasattr(self, "_pressureP"): return self._pressureP
        from scipy.sparse import coo_matrix
        mapping={}
        for row,n in zip(self.cells,self.mesh.widths):
            c=row[:3*n].reshape(3,n); nc=n//2
            for iz in range(3):
                for j in range(n):
                    axial=(iz,) if iz!=1 else (0,2)
                    transverse=(j,) if j<nc else (j-nc,(j-nc+1)%nc)
                    corners=tuple(sorted(c[k,l] for k in axial for l in transverse))
                    node=c[iz,j]
                    if node in mapping and mapping[node]!=corners:
                        raise ValueError("Inconsistent mixed pressure connectivity")
                    mapping[node]=corners
        ids=np.array(sorted({v for values in mapping.values() for v in values}))
        lookup={v:i for i,v in enumerate(ids)}
        rows=[];cols=[];data=[]
        for node,corners in mapping.items():
            for corner in corners:
                rows.append(node);cols.append(lookup[corner]);data.append(1/len(corners))
        self._pressureP=coo_matrix((data,(rows,cols)),shape=(self.n,len(ids))).tocsr()
        return self._pressureP
    def ensureHessian(self):
        """Physical shape Hessians from derivatives of the exact curved map.

        Central differences differentiate reference-coordinate physical
        gradients; multiplication by inv(J) converts to Cartesian derivatives.
        Only needed for quadratic strong-residual stabilization.
        """
        if hasattr(self,'Hessian'):return self.Hessian
        m=self.mesh;H=np.zeros((*self.G.shape,3));eps=1e-5
        for n,ids in ((8,np.flatnonzero(m.widths==8)),(6,np.flatnonzero(m.widths==6))):
            if not len(ids):continue
            c=self.cells[ids,:3*n];x=m.section['points'][m.sectionIds[c[:,:n]]]
            z=self.points[c[:,[0,2*n]],2];pitch=float(m.section['pitch']);it=0
            for r,q,_ in transverseRule(n):
                for t,_ in zip(*np.polynomial.legendre.leggauss(3)):
                    xi=np.array([r,q,t]);_,_,_,_,J=cellRule(x,z,pitch,*xi)
                    d=[]
                    for k in range(3):
                        shift=np.eye(3)[k]*eps
                        gp=cellRule(x,z,pitch,*(xi+shift))[1]
                        gm=cellRule(x,z,pitch,*(xi-shift))[1]
                        d.append((gp-gm)/(2*eps))
                    h=np.einsum('eajk,eki->eaji',np.stack(d,axis=-1),np.linalg.inv(J))
                    H[ids,it,:3*n]=.5*(h+h.swapaxes(-1,-2));it+=1
        self.Hessian=H
        return H
    def ensureLaplacian(self):
        """Physical shape Laplacian without storing 3x3 Hessians."""
        if hasattr(self,'Laplacian'):return self.Laplacian
        m=self.mesh;out=np.zeros(self.N.shape);eps=1e-5
        for n,ids in ((8,np.flatnonzero(m.widths==8)),(6,np.flatnonzero(m.widths==6))):
            if not len(ids):continue
            # Bound scratch arrays even on large inflated volume meshes.
            for group in np.array_split(ids,max(1,(len(ids)+2047)//2048)):
                c=self.cells[group,:3*n];x=m.section['points'][m.sectionIds[c[:,:n]]]
                z=self.points[c[:,[0,2*n]],2];pitch=float(m.section['pitch']);it=0
                for r,q,_ in transverseRule(n):
                    for t,_ in zip(*np.polynomial.legendre.leggauss(3)):
                        xi=np.array([r,q,t]);_,_,_,_,J=cellRule(x,z,pitch,*xi);K=np.linalg.inv(J)
                        lap=0.
                        for k in range(3):
                            shift=np.eye(3)[k]*eps
                            gp=cellRule(x,z,pitch,*(xi+shift))[1]
                            gm=cellRule(x,z,pitch,*(xi-shift))[1]
                            lap+=np.einsum('eaj,ej->ea',(gp-gm)/(2*eps),K[:,k,:])
                        out[group,it,:3*n]=lap;it+=1
        self.Laplacian=out
        return out
    @property
    def shape(self):return self.N
    def at(self,x):return np.einsum("eqa,ea...->eq...",self.N,np.asarray(x)[self.cells])
    def grad(self,x):return np.einsum("eqad,ea...->eq...d",self.G,np.asarray(x)[self.cells])
    def matrix(self,v):return self.assembly.matrix(v)
    def vector(self,v):return self.assembly.vector(v)
    def bilinear(self,a,b):
        # Batched BLAS reduces cost of 24-node tensor products.
        if type(self.assembly).__name__=="CompiledAssembly":return self.assembly.bilinear(self.W,a,b)
        a,b=np.broadcast_to(a,self.shape.shape),np.broadcast_to(b,self.shape.shape)
        local=np.empty((len(self.cells),24,24))
        for first in range(0,len(self.cells),512):
            part=slice(first,first+512)
            np.matmul(a[part].swapaxes(1,2),self.W[part,...,None]*b[part],out=local[part])
        return self.matrix(local)
    def bilinearScaledLeft(self,a,b,coefficient):
        """Exact original left-product order without a full-grid product."""
        a,b=np.broadcast_to(a,self.shape.shape),np.broadcast_to(b,self.shape.shape)
        coefficient=np.broadcast_to(coefficient,self.W.shape)
        local=np.empty((len(self.cells),24,24))
        for first in range(0,len(self.cells),512):
            part=slice(first,first+512)
            lhs=a[part]*coefficient[part,...,None]
            np.matmul(lhs.swapaxes(1,2),self.W[part,...,None]*b[part],out=local[part])
        return self.matrix(local)
    def diffusion(self,c):
        if type(self.assembly).__name__=="CompiledAssembly":return self.assembly.diffusion(self.W,c,self.G)
        c=np.broadcast_to(c,self.W.shape)
        local=np.empty((len(self.cells),24,24))
        for first in range(0,len(self.cells),512):
            part=slice(first,first+512)
            G=self.G[part]
            a=G.transpose(0,1,3,2).reshape(len(G),-1,24)
            b=(G*(self.W[part]*c[part])[...,None,None]).transpose(0,1,3,2).reshape(len(G),-1,24)
            np.matmul(a.swapaxes(1,2),b,out=local[part])
        return self.matrix(local)
    def load(self,test,value):return self.assembly.load(self.W,test,value)
    def tau(self,velocity,diffusivity,rate,scale):
        return scale/np.sqrt((2*rate)**2+(2*np.linalg.norm(velocity,axis=-1)/self.h[:,None])**2+(4*diffusivity/self.h[:,None]**2)**2)
    def metricTau(self,velocity,diffusivity,rate,scale):
        adv=np.einsum('eqi,eqij,eqj->eq',velocity,self.metric,velocity)
        diffusion=9*diffusivity**2*np.sum(self.metric**2,axis=(-1,-2))
        return scale/np.sqrt((2*rate)**2+adv+diffusion+1e-300)
    def faceRule(self,face,*,derivatives=False,order=3):
        m=self.mesh;i=self.topology.owner[face];local=self.topology.local[face];n=int(m.widths[i]);nc=n//2
        c=self.cells[i,:3*n].reshape(3,n);x=m.section["points"][m.sectionIds[c[0]]][None];z=self.points[c[[0,2],0],2][None]
        pitch=float(m.section["pitch"])
        if local<2:
            t=-1. if local==0 else 1.;ids=c[0 if local==0 else 2]
            fn=q8Basis if n==8 else t6Basis
            for r,s,w in transverseRule(n,order=order):
                shape,grad,_,xyz,J=cellRule(x,z,pitch,r,s,t)
                A=np.cross(J[0,:,0],J[0,:,1])*w*(1 if local==1 else -1)
                yield (c.ravel(),shape,xyz[0],A,grad[0]) if derivatives else (ids,fn(r,s),xyz[0],A)
        else:
            j=local-2;ref=np.array([[-1,-1],[1,-1],[1,1],[-1,1]]) if n==8 else np.array([[0,0],[1,0],[0,1]])
            a,b=ref[j],ref[(j+1)%nc];d=(b-a)/2;ids=c[:,[j,(j+1)%nc,j+nc]].ravel()
            g,w=np.polynomial.legendre.leggauss(order)
            for u,wu in zip(g,w):
                r,s=(a+b)/2+d*u;E=np.array([.5*u*(u-1),.5*u*(u+1),1-u*u])
                for t,wt in zip(g,w):
                    shape,grad,_,xyz,J=cellRule(x,z,pitch,r,s,t)
                    A=np.cross(J[0,:,:2]@d,J[0,:,2])*wu*wt
                    yield (c.ravel(),shape,xyz[0],A,grad[0]) if derivatives else (ids,np.outer(axial(t)[0],E).ravel(),xyz[0],A)
    def wallTriangles(self,wallFaces):
        """Tessellate each nine-node side face for SST distance queries."""
        tri=[]
        for face in wallFaces:
            i=self.topology.owner[face];local=self.topology.local[face];n=int(self.mesh.widths[i]);nc=n//2
            j=local-2
            if j<0:raise ValueError("Axial walls unsupported in quadratic SST distance")
            c=self.cells[i,:3*n].reshape(3,n)[:,[j,j+nc,(j+1)%nc]]
            for a in range(2):
                for b in range(2):tri.extend([[c[a,b],c[a+1,b],c[a+1,b+1]],[c[a,b],c[a+1,b+1],c[a,b+1]]])
        return np.asarray(tri)
