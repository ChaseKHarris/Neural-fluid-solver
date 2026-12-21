"""Overlapping axial subdomain preconditioner for a full coupled FE system.

This is a linear algebra acceleration only: every pressure and velocity DOF
is retained, and the outer Krylov residual is evaluated on the original
global equations. Subdomain factors include all coupled fields.
"""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu, spilu, LinearOperator

class AxialSchwarz:
    def __init__(self, A, planes, *, blockPlanes=6, overlap=2, localDrop=None, localFill=8., coordinates=None, additive=False, localShift=0.):
        A=A.tocsr()
        planes=np.asarray(planes)
        if planes.shape!=(A.shape[0],) or blockPlanes<2 or overlap<1 or (localDrop is not None and (localDrop<=0 or localFill<1)):
            raise ValueError('Invalid axial decomposition')
        if not np.isfinite(localShift) or localShift<0:raise ValueError('Invalid local ILU recovery shift')
        if coordinates is not None and len(coordinates)!=len(planes):raise ValueError("Invalid Schwarz coordinates")
        unique=np.unique(planes)
        self.shape=A.shape
        self.blocks=[]
        self.additive=bool(additive)
        self.coverage=np.zeros(A.shape[0],dtype=float)
        self.factorNonzeros=0
        self.shiftedBlocks=0
        self.maximumLocalShift=0.
        for start in range(0,len(unique),blockPlanes):
            ids=np.flatnonzero(np.isin(planes,unique[max(start-overlap,0):start+blockPlanes+overlap]))
            local=A[ids][:,ids].tocsc()
            if coordinates is not None:
                from .geometricOrdering import geometricOrdering
                if localDrop is not None:raise ValueError("Geometric ordering currently requires exact local factors")
                perm=geometricOrdering(local,coordinates[ids])
                local=local[perm][:,perm].tocsc();ids=ids[perm]
                factor=splu(local,permc_spec='NATURAL',diag_pivot_thresh=.1)
            else:
                if localDrop is None:
                    factor=splu(local,permc_spec='COLAMD')
                else:
                    # Retry failed incomplete pivots on a perturbed local
                    # preconditioner only. A and the outer residual never change.
                    for shift in ([0.,localShift,10*localShift,100*localShift] if localShift else [0.]):
                        shifted=None
                        try:
                            if shift:
                                scale=np.maximum(np.asarray(abs(local).max(axis=1).toarray()).ravel(),1e-30)
                                sign=np.where(local.diagonal()<0.,-1.,1.)
                                shifted=local+diags(shift*scale*sign,format='csc')
                                factor=spilu(shifted,drop_tol=localDrop,fill_factor=localFill,permc_spec='COLAMD')
                            else:
                                factor=spilu(local,drop_tol=localDrop,fill_factor=localFill,permc_spec='COLAMD')
                            if shift:
                                self.shiftedBlocks+=1
                                self.maximumLocalShift=max(self.maximumLocalShift,shift)
                            break
                        except RuntimeError:
                            if not localShift or shift==100*localShift:raise
                        finally:
                            shifted=None
            self.factorNonzeros+=factor.L.nnz+factor.U.nnz
            self.coverage[ids]+=1.
            # Only store rows affected by this subdomain to avoid multiplying
            # the entire 3D matrix on each local correction.
            if self.additive:
                self.blocks.append((ids,None,None,factor))
            else:
                col=A[:,ids].tocoo()
                touched=np.unique(col.row)
                self.blocks.append((ids,touched,col.tocsr()[touched],factor))
        if not self.blocks:raise ValueError('Empty axial decomposition')
    def apply(self,b):
        x=np.zeros_like(b);r=b.copy()
        if self.additive:
            for ids,_,_,factor in self.blocks:
                dx=factor.solve(b[ids])
                if not np.isfinite(dx).all():raise RuntimeError('Nonfinite additive Schwarz local solve')
                x[ids]+=dx
            x/=self.coverage
            if not np.isfinite(x).all():raise RuntimeError('Nonfinite additive Schwarz output')
            return x
        # Symmetric multiplicative overlap: forward then reverse. The
        # operator is fixed and linear throughout each outer GMRES solve.
        for ids,touched,columns,factor in self.blocks+self.blocks[-2::-1]:
            dx=factor.solve(r[ids])
            if not np.isfinite(dx).all():raise RuntimeError('Nonfinite multiplicative Schwarz local solve')
            x[ids]+=dx
            r[touched]-=columns@dx
            if not np.isfinite(r[touched]).all():raise RuntimeError('Nonfinite multiplicative Schwarz residual')
        return x
    def asPreconditioner(self):
        return LinearOperator(self.shape,matvec=self.apply,dtype=float)

