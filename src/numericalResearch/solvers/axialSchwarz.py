"""Overlapping axial subdomain preconditioner for a full coupled FE system.

This is a linear algebra acceleration only: every pressure and velocity DOF
is retained, and the outer Krylov residual is evaluated on the original
global equations. Subdomain factors include all coupled fields.
"""
import numpy as np
from scipy.sparse.linalg import splu, spilu, LinearOperator

class AxialSchwarz:
    def __init__(self, A, planes, *, blockPlanes=6, overlap=2, localDrop=None, localFill=8.):
        A=A.tocsr()
        planes=np.asarray(planes)
        if planes.shape!=(A.shape[0],) or blockPlanes<2 or overlap<1 or (localDrop is not None and (localDrop<=0 or localFill<1)):
            raise ValueError('Invalid axial decomposition')
        unique=np.unique(planes)
        self.shape=A.shape
        self.blocks=[]
        self.factorNonzeros=0
        for start in range(0,len(unique),blockPlanes):
            ids=np.flatnonzero(np.isin(planes,unique[max(start-overlap,0):start+blockPlanes+overlap]))
            local=A[ids][:,ids].tocsc()
            factor=(splu(local,permc_spec='COLAMD') if localDrop is None else
                    spilu(local,drop_tol=localDrop,fill_factor=localFill,permc_spec='COLAMD'))
            self.factorNonzeros+=factor.L.nnz+factor.U.nnz
            # Only store rows affected by this subdomain to avoid multiplying
            # the entire 3D matrix on each local correction.
            col=A[:,ids].tocoo()
            touched=np.unique(col.row)
            self.blocks.append((ids,touched,col.tocsr()[touched],factor))
        if not self.blocks:raise ValueError('Empty axial decomposition')
    def apply(self,b):
        x=np.zeros_like(b);r=b.copy()
        # Symmetric multiplicative overlap: forward then reverse. The
        # operator is fixed and linear throughout each outer GMRES solve.
        for ids,touched,columns,factor in self.blocks+self.blocks[-2::-1]:
            dx=factor.solve(r[ids])
            x[ids]+=dx
            r[touched]-=columns@dx
        return x
    def asPreconditioner(self):
        return LinearOperator(self.shape,matvec=self.apply,dtype=float)

