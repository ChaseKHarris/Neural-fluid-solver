"""Reusable sparse assembly on fixed element connectivity.

NumpyAssembly is the reference COO path. CSRAssembly caches sorted
contribution groups. CompiledAssembly parallelizes quadrature and grouped
gather without atomics, shared writes or fast-math. No global dense matrix.
"""
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix


class ContributionPlan:
    """Stable grouping of local contributions by global index."""
    def __init__(self, keys):
        order=np.argsort(keys,kind="stable")
        sortedKeys=keys[order]
        starts=np.r_[0,np.flatnonzero(sortedKeys[1:]!=sortedKeys[:-1])+1]
        self.keys=sortedKeys[starts]
        dtype=np.int32 if len(keys)<np.iinfo(np.int32).max else np.int64
        self.order=order.astype(dtype,copy=False)
        self.offsets=np.r_[starts,len(keys)].astype(dtype,copy=False)

    def sum(self,values):
        return np.add.reduceat(values[self.order],self.offsets[:-1],axis=0)

    @property
    def bytes(self):
        return self.order.nbytes+self.offsets.nbytes+(0 if self.keys is None else self.keys.nbytes)


class SparseAssembly:
    def __init__(self,cells,n):
        self.cells=cells
        self.n=n
        self.stats={}
        self.setupSeconds=0.

    def _timed(self,name,func,*args):
        start=perf_counter()
        result=func(*args)
        row=self.stats.setdefault(name,dict(calls=0,seconds=0.))
        row["calls"]+=1
        row["seconds"]+=perf_counter()-start
        return result

    def diagnostics(self):
        return dict(backend=type(self).__name__,setupSeconds=self.setupSeconds,
                    operations={k:v.copy() for k,v in self.stats.items()})

    def _quadratureShape(self,W):
        if W.ndim!=2 or W.shape[0]!=len(self.cells):
            raise ValueError("Weights must have shape (elements, quadrature points)")
        return (*W.shape,self.cells.shape[1])

    def bilinear(self,W,a,b):
        shape=self._quadratureShape(W)
        a,b=np.broadcast_to(a,shape),np.broadcast_to(b,shape)
        return self._timed("bilinear",self._bilinear,W,a,b)

    def diffusion(self,W,c,G):
        shape=self._quadratureShape(W)
        if G.ndim!=4 or G.shape[:3]!=shape:
            raise ValueError("Gradient shape must match weights and element nodes")
        c=np.broadcast_to(c,W.shape)
        return self._timed("diffusion",self._diffusion,W,c,G)

    def load(self,W,test,value):
        shape=self._quadratureShape(W)
        return self._timed("load",self._load,W,np.broadcast_to(test,shape),
                           np.broadcast_to(value,W.shape))

    def _checkMatrix(self,v):
        ne,na=self.cells.shape
        if v.size!=ne*na*na:
            raise ValueError("Local matrix values do not match mesh connectivity")

    def _checkVector(self,v):
        if v.ndim<2 or v.shape[:2]!=self.cells.shape:
            raise ValueError("Local vector values do not match mesh connectivity")

    def _bilinear(self,W,a,b):
        return self.matrix(np.einsum("eq,eqa,eqb->eab",W,a,b))

    def _diffusion(self,W,c,G):
        return self.matrix(np.einsum("eq,eq,eqad,eqbd->eab",W,c,G,G))

    def _load(self,W,test,value):
        return self.vector(np.einsum("eq,eqa,eq->ea",W,test,value))


class NumpyAssembly(SparseAssembly):
    def __init__(self,cells,n):
        super().__init__(cells,n)
        t=perf_counter()
        ne,na=cells.shape
        self.rows=np.broadcast_to(cells[:,:,None],(ne,na,na)).ravel()
        self.cols=np.broadcast_to(cells[:,None,:],(ne,na,na)).ravel()
        self.setupSeconds=perf_counter()-t

    def matrix(self,v):
        self._checkMatrix(v)
        return coo_matrix((v.ravel(),(self.rows,self.cols)),shape=(self.n,self.n)).tocsr()

    def vector(self,v):
        self._checkVector(v)
        out=np.zeros((self.n,*v.shape[2:]))
        np.add.at(out,self.cells.ravel(),v.reshape((-1,*v.shape[2:])))
        return out


class CSRAssembly(SparseAssembly):
    def __init__(self,cells,n):
        super().__init__(cells,n)
        t=perf_counter()
        c=cells.astype(np.int64,copy=False)
        self.matrixPlan=ContributionPlan((c[:,:,None]*n+c[:,None,:]).ravel())
        self.vectorPlan=ContributionPlan(c.ravel())
        row,col=np.divmod(self.matrixPlan.keys,n)
        dtype=np.int32 if max(n,len(row))<np.iinfo(np.int32).max else np.int64
        self.indices=col.astype(dtype)
        self.indptr=np.r_[0,np.cumsum(np.bincount(row,minlength=n))].astype(dtype)
        self.setupSeconds=perf_counter()-t

    def releaseMatrixKeys(self):
        # Index keys are needed only to build CSR indices and pointers.
        self.matrixPlan.keys=None

    def _gather(self,values,plan):
        if not getattr(self,'momentumScratchBounded',False) or plan is not self.matrixPlan:
            return plan.sum(values)
        # Same element contribution order and reduceat groups; gather only
        # a bounded group of complete sparse entries at a time.
        out=np.empty(len(plan.offsets)-1,dtype=values.dtype)
        for first in range(0,len(out),131072):
            end=min(first+131072,len(out))
            startIndex=int(plan.offsets[first]); endIndex=int(plan.offsets[end])
            order=plan.order[startIndex:endIndex]
            out[first:end]=np.add.reduceat(values[order],plan.offsets[first:end]-startIndex)
        return out

    def matrix(self,v):
        self._checkMatrix(v)
        data=self._gather(v.ravel(),self.matrixPlan)
        # Own index arrays: callers may change sparsity in place.
        if getattr(self,'momentumScratchBounded',False):
            # The momentum builder does not mutate block sparsity and packs
            # independent final index storage. Guard the shared scratch views.
            ii,pp=self.indices.view(),self.indptr.view()
            ii.flags.writeable=False;pp.flags.writeable=False
            return csr_matrix((data,ii,pp),shape=(self.n,self.n),copy=False)
        return csr_matrix((data,self.indices.copy(),self.indptr.copy()),shape=(self.n,self.n))

    def vector(self,v):
        self._checkVector(v)
        values=v.reshape((-1,*v.shape[2:]))
        grouped=self._gather(values,self.vectorPlan)
        if len(self.vectorPlan.keys)==self.n:
            return grouped
        out=np.zeros((self.n,*v.shape[2:]))
        out[self.vectorPlan.keys]=grouped
        return out

    def diagnostics(self):
        return dict(super().diagnostics(),planBytes=self.matrixPlan.bytes+self.vectorPlan.bytes+
                    self.indices.nbytes+self.indptr.nbytes,nonzeros=len(self.indices))


class CompiledAssembly(CSRAssembly):
    def __init__(self,cells,n):
        try:
            from . import _assemblyKernels as kernels
        except ImportError as exc:
            raise ImportError("Install the compiled extra: pip install -e '.[compiled]'") from exc
        self.kernels=kernels
        super().__init__(cells,n)

    def _gather(self,values,plan):
        if values.ndim==1 and values.dtype==np.float64:
            return self.kernels.gather(values,plan.order,plan.offsets)
        return super()._gather(values,plan)

    def _bilinear(self,W,a,b):
        return self.matrix(self.kernels.bilinear(W,a,b))

    def _diffusion(self,W,c,G):
        return self.matrix(self.kernels.diffusion(W,c,G))

    def _load(self,W,test,value):
        return self.vector(self.kernels.load(W,test,value))


def createAssembly(cells,n,settings):
    cls={"numpy":NumpyAssembly,"csr":CSRAssembly,"numba":CompiledAssembly}[settings.assemblyBackend]
    return cls(cells,n)

