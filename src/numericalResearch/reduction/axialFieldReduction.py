"""Independent axial field resolution on a retained positive swept geometry.

A linear field on a coarse interval is restricted to each fine geometry
slab by a local interpolation operator. Scalar matrices are assembled
directly on coarse DOFs; fine geometry and integration remain unchanged.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix


@dataclass(frozen=True)
class AxialFieldReduction:
    points: np.ndarray
    prisms: np.ndarray
    factor: int = 2

    def __post_init__(self):
        z=np.unique(self.points[:,2]);n=len(self.points)//len(z);nz=len(z)-1
        if self.factor<1 or nz<1 or n*len(z)!=len(self.points):raise ValueError('Invalid sweep or factor')
        tri=self.prisms.reshape(-1,nz,6)[:,0,:3]
        expected=(np.column_stack((tri,tri+n))[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,6)
        if not np.array_equal(self.prisms,expected):raise ValueError('Expected matching triangle-major sweep')
        if not np.all(self.points[:,2].reshape(len(z),n)==z[:,None]):raise ValueError('Unordered axial geometry')
        stations=np.unique(np.r_[np.arange(0,nz,self.factor),nz]);m=len(stations)-1
        cells=(np.column_stack((tri,tri+n))[:,None,:]+np.arange(m)[None,:,None]*n).reshape(-1,6)
        fields=self.points.reshape(len(z),n,3)[stations].reshape(-1,3).copy()
        for key,value in dict(z=z,sectionNodes=n,triangles=tri,geometryIntervals=nz,fieldStations=stations,cells=cells,fieldPoints=fields).items():object.__setattr__(self,key,value)

    def localOperators(self):
        """Six-point linear wedge geometry quadrature, on every fine slab."""
        p=self.points[self.prisms];M=np.zeros((len(p),6,6));K=M.copy()
        Ls=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
        gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
        for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
            for L in Ls:
                N=np.r_[(1-t)*L,t*L];G=np.column_stack((np.vstack(((1-t)*gt,t*gt)),np.r_[-L,L]))
                J=p.transpose(0,2,1)@G;det=np.linalg.det(J)
                if np.any(det<=0):raise ValueError('Nonpositive fine geometry quadrature determinant')
                d=G[None]@np.linalg.inv(J);w=det/12
                M+=w[:,None,None]*(N[:,None]*N[None,:]);K+=w[:,None,None]*(d@d.transpose(0,2,1))
        return M,K

    def restrictLocal(self,local):
        """Accumulate Q^T A_f Q directly into coarse element matrices."""
        nz=self.geometryIntervals;nt=len(self.triangles);m=len(self.fieldStations)-1
        A=local.reshape(nt,nz,6,6);out=np.zeros((nt,m,6,6));I=np.eye(3)
        for j,(a,b) in enumerate(zip(self.fieldStations[:-1],self.fieldStations[1:])):
            for k in range(a,b):
                s,t=(self.z[[k,k+1]]-self.z[a])/(self.z[b]-self.z[a]);Q=np.block([[(1-s)*I,s*I],[(1-t)*I,t*I]])
                out[:,j]+=Q.T@A[:,k]@Q
        return out.reshape(-1,6,6)

    def matrix(self,local):
        c=self.cells;row=np.broadcast_to(c[:,:,None],(len(c),6,6)).ravel();col=np.broadcast_to(c[:,None,:],(len(c),6,6)).ravel()
        return coo_matrix((local.ravel(),(row,col)),shape=(len(self.fieldPoints),)*2).tocsr()

    def prolongation(self):
        """Fine field = P times coarse field, useful for independent checks."""
        n=self.sectionNodes;z=self.z;indices=self.fieldStations;f=np.arange(len(z));j=np.clip(np.searchsorted(indices,f,side='right')-1,0,len(indices)-2)
        t=(z-z[indices[j]])/(z[indices[j+1]]-z[indices[j]])
        row=np.arange(len(self.points));lo=(j[:,None]*n+np.arange(n)).ravel();hi=lo+n
        return coo_matrix((np.r_[np.repeat(1-t,n),np.repeat(t,n)],(np.r_[row,row],np.r_[lo,hi])),shape=(len(row),len(self.fieldPoints))).tocsr()

    def benchmark(self,local=None,repeats=3):
        if local is None:local=self.localOperators()
        times=[]
        for _ in range(repeats):
            start=perf_counter();M,K=(self.matrix(self.restrictLocal(A)) for A in local);times.append(perf_counter()-start)
        one=np.ones(len(self.fieldPoints));z=self.fieldPoints[:,2];volume=float(one@(M@one));energy=float(z@(K@z))
        if not np.isclose(volume,energy,rtol=1e-8,atol=1e-18):raise RuntimeError('Linear axial field patch check failed')
        return dict(factor=self.factor,geometryPlanes=len(self.z),fieldPlanes=len(self.fieldStations),nodes=len(self.fieldPoints),cells=len(self.cells),matrixNonzeros=int(K.nnz),medianRestrictionAssemblySeconds=float(np.median(times)),volume=volume,linearAxialEnergy=energy,quadraturePoints=6*len(self.prisms)),M,K
