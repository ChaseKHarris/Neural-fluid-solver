"""Direct scalar manufactured diffusion on retained swept geometry.

Transverse P1, independently selectable axial P1/P2/P3. This is a scalar
verification method, not a Navier-Stokes or heat-transfer solver.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from numericalResearch.meshing.cubicSweep import CubicSweep

@dataclass(frozen=True)
class HelicalManufacturedField:
    centers: np.ndarray
    length: float
    pitch: float=.0508
    orbit: float=.00446
    width: float=.0012

    def evaluate(self,x: np.ndarray) -> tuple[np.ndarray,np.ndarray]:
        z=x[:,2]; phase=2*np.pi*z/self.pitch; k=2*np.pi/self.pitch
        w=self.centers[None]+self.orbit*np.stack((np.cos(phase),np.sin(phase)),axis=1)[:,None]
        v=self.orbit*k*np.stack((-np.sin(phase),np.cos(phase)),axis=1)
        d=x[:,None,:2]-w; e=np.exp(-np.sum(d*d,axis=2)/(2*self.width**2))
        a=np.sin(np.pi*z/self.length); da=np.pi/self.length*np.cos(np.pi*z/self.length)
        b=1+.8*e.sum(axis=1); dbxy=-.8*np.sum(e[...,None]*d,axis=1)/self.width**2
        dbz=.8*np.sum(e*np.sum(d*v[:,None],axis=2),axis=1)/self.width**2
        return a*b,np.column_stack((a[:,None]*dbxy,da*b+a*dbz))

def basis(t: float,order: int) -> tuple[np.ndarray,np.ndarray]:
    if order==1:return np.array([1-t,t]),np.array([-1.,1.])
    if order==2:return np.array([(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)]),np.array([4*t-3,4-8*t,4*t-1])
    if order==3:
        x=np.linspace(0,1,4);N=np.ones(4);D=np.zeros(4)
        for i in range(4):
            others=np.delete(x,i);den=np.prod(x[i]-others)
            N[i]=np.prod(t-others)/den
            D[i]=sum(np.prod(t-np.delete(others,j)) for j in range(3))/den
        return N,D
    raise ValueError('Order must be 1, 2 or 3')

class AxialOrderStudy:
    def __init__(self,points: np.ndarray,cells: np.ndarray,field: HelicalManufacturedField,geometry: CubicSweep|None=None):
        self.z=np.unique(points[:,2]); self.nz=len(self.z)-1; self.n=len(points)//len(self.z)
        self.tri=cells.reshape(-1,self.nz,6)[:,0,:3]; self.xyz=points.reshape(len(self.z),self.n,3);self.field=field;self.geometry=geometry
        expected=(np.column_stack((self.tri,self.tri+self.n))[:,None,:]+np.arange(self.nz)[None,:,None]*self.n).reshape(-1,6)
        if not np.array_equal(cells,expected):raise ValueError('Expected triangle-major swept cells')

    def quadrature(self,k: int,quadratureOrder: int=3):
        p=np.concatenate((self.xyz[k,self.tri],self.xyz[k+1,self.tri]),axis=1)
        a,w=np.polynomial.legendre.leggauss(quadratureOrder);g=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
        for t,wt in zip((a+1)/2,w/2):
            for L in (np.array([2/3,1/6,1/6]),np.array([1/6,2/3,1/6]),np.array([1/6,1/6,2/3])):
                N=np.r_[(1-t)*L,t*L];G=np.column_stack((np.vstack(((1-t)*g,t*g)),np.r_[-L,L]));J=p.transpose(0,2,1)@G
                if self.geometry is not None:
                    xz,dxz=self.geometry.evaluate(k,t);vtx=xz[self.tri];vder=dxz[self.tri]
                    J=np.concatenate((vtx.transpose(0,2,1)@g,np.einsum('a,eai->ei',L,vder)[:,:,None]),axis=2)
                    x=np.einsum('a,eai->ei',L,vtx)
                else:x=np.einsum('a,eai->ei',N,p)
                det=np.linalg.det(J)
                if np.any(det<=0):raise ValueError('Invalid geometry quadrature')
                v,dv=self.field.evaluate(x);phase=2*np.pi*x[:,2]/self.field.pitch
                centers=self.field.centers[None]+self.field.orbit*np.stack((np.cos(phase),np.sin(phase)),axis=1)[:,None]
                mask=np.min(np.linalg.norm(x[:,None,:2]-centers,axis=2),axis=1)<=2.25e-3
                yield t,L,g,np.linalg.inv(J),wt*det/6,v,dv,mask

    def rule(self,k: int,start: int,end: int,order: int,quadratureOrder: int=3):
        dz=self.z[k+1]-self.z[k];length=self.z[end]-self.z[start]
        for t,L,g,inv,w,v,dv,mask in self.quadrature(k,quadratureOrder):
            h=(self.z[k]+t*dz-self.z[start])/length;a,da=basis(h,order)
            N=(a[:,None]*L[None]).ravel()
            G=np.column_stack(((a[:,None,None]*g[None]).reshape(-1,2),(da[:,None]*L[None]*dz/length).ravel()))
            yield N,G[None]@inv,w,v,dv,mask

    def run(self,order: int=1,span: int=1,quadratureOrder: int|None=None,errorQuadratureOrder: int|None=None) -> tuple[dict,np.ndarray]:
        """Assemble the reduced matrix directly, solve a weak manufactured load.

        End planes have zero Dirichlet values. RHS = integral grad(v)·grad(u_exact),
        including the implied natural lateral flux. Axial quadrature is independent
        of the field order (minimum three points for P1/P2, four for P3).
        Error integration may use a finer rule. Timing is one scalar sparse LU run.
        """
        if span<1:raise ValueError('Positive geometry interval span required')
        if order not in (1,2,3):raise ValueError('Order must be 1, 2 or 3')
        minimum=max(3,order+1)
        quadratureOrder=minimum if quadratureOrder is None else quadratureOrder
        errorQuadratureOrder=quadratureOrder if errorQuadratureOrder is None else errorQuadratureOrder
        if quadratureOrder<minimum or errorQuadratureOrder<minimum:raise ValueError('Insufficient axial quadrature')
        bounds=np.unique(np.r_[np.arange(0,self.nz,span),self.nz]);nplanes=order*(len(bounds)-1)+1
        nd=3*(order+1);nt=len(self.tri);rhs=np.zeros(nplanes*self.n);clock=perf_counter();conn=[];data=[]
        for j,(a,b) in enumerate(zip(bounds[:-1],bounds[1:])):
            c=np.concatenate([self.tri+(j*order+i)*self.n for i in range(order+1)],axis=1);K=np.zeros((nt,nd,nd));f=np.zeros((nt,nd))
            for k in range(a,b):
                for N,G,w,v,dv,mask in self.rule(k,a,b,order,quadratureOrder):
                    K+=w[:,None,None]*(G@G.transpose(0,2,1));f+=w[:,None]*np.einsum('eai,ei->ea',G,dv)
            conn.append(c);data.append(K);np.add.at(rhs,c.ravel(),f.ravel())
        c=np.vstack(conn);K=np.concatenate(data);row=np.broadcast_to(c[:,:,None],K.shape);col=np.broadcast_to(c[:,None,:],K.shape)
        A=coo_matrix((K.ravel(),(row.ravel(),col.ravel())),shape=(len(rhs),)*2).tocsr();assembly=perf_counter()-clock
        free=slice(self.n,-self.n);F=A[free,free].tocsc();clock=perf_counter();lu=splu(F);setup=perf_counter()-clock
        clock=perf_counter();u=np.zeros(len(rhs));u[free]=lu.solve(rhs[free]);solve=perf_counter()-clock
        residual=np.linalg.norm(F@u[free]-rhs[free])/np.linalg.norm(rhs[free]);err=norm=graderr=gradnorm=0.;peak=0.;exactpeak=0.;ne=nn=ng=ngn=0.
        for j,(a,b) in enumerate(zip(bounds[:-1],bounds[1:])):
            U=u[conn[j]]
            for k in range(a,b):
                for N,G,w,v,dv,mask in self.rule(k,a,b,order,errorQuadratureOrder):
                    uh=U@N;du=np.einsum('ea,eai->ei',U,G)
                    err+=np.sum(w*(uh-v)**2);norm+=np.sum(w*v*v);graderr+=np.sum(w*np.sum((du-dv)**2,axis=1));gradnorm+=np.sum(w*np.sum(dv*dv,axis=1))
                    peak=max(peak,float(uh.max()));exactpeak=max(exactpeak,float(v.max()))
                    ne+=np.sum(w[mask]*(uh[mask]-v[mask])**2);nn+=np.sum(w[mask]*v[mask]**2)
                    ng+=np.sum(w[mask]*np.sum((du[mask]-dv[mask])**2,axis=1));ngn+=np.sum(w[mask]*np.sum(dv[mask]**2,axis=1))
        return dict(curvedGeometry=self.geometry is not None,order=order,span=span,geometryPlanes=len(self.z),fieldPlanes=nplanes,
                    quadratureOrder=quadratureOrder,errorQuadratureOrder=errorQuadratureOrder,
                    nodes=len(u),nnz=A.nnz,assemblySeconds=assembly,factorSeconds=setup,solveSeconds=solve,
                    luNonzeros=lu.L.nnz+lu.U.nnz,residual=float(residual),l2Error=float(np.sqrt(err/norm)),
                    gradientError=float(np.sqrt(graderr/gradnorm)),peakError=float(abs(peak-exactpeak)/exactpeak),
                    nearWireL2Error=float(np.sqrt(ne/nn)) if nn else None,nearWireGradientError=float(np.sqrt(ng/ngn)) if ngn else None),u
