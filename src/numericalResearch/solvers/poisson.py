"""Independent scalar elliptic verification, homogeneous Dirichlet boundary."""
import numpy as np
from scipy.sparse import diags, eye, kron
from numericalResearch.solvers.linear import solveLinear, SparseFactorization


def assembleOperator(grid):
    """Return CSR approximation of negative Laplacian [m^-2] on RectangleGrid."""
    def line(n,h):
        return diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csr')/h**2
    ax=line(grid.cellsX,grid.lengthX/(grid.cellsX+1))
    ay=line(grid.cellsY,grid.lengthY/(grid.cellsY+1))
    return (kron(eye(grid.cellsY),ax)+kron(ay,eye(grid.cellsX))).tocsr()


def solvePoisson(grid, source, method='cg', tolerance=1e-10):
    """Solve -laplacian(u)=source; source [U/m²], solution [U], residual [1],
    numerical solve time [s]. U is a consistent scalar unit.
    Source shape (cellsY,cellsX). Time excludes assembly and residual check,
    but includes LU factorization for method='direct'. Preserves legacy API.
    """
    source=np.asarray(source,dtype=float)
    if source.shape != (grid.cellsY,grid.cellsX) or not np.isfinite(source).all():
        raise ValueError('Invalid source array')
    a=assembleOperator(grid); b=source.ravel()
    if method=='cg':
        result=solveLinear(a,b,rtol=tolerance)
        seconds=result.solveSeconds
    elif method=='direct':
        factor=SparseFactorization(a)
        result=factor.solve(b,rtol=tolerance)
        seconds=factor.setupSeconds+result.solveSeconds
    else:
        raise ValueError('method must be cg or direct')
    return result.solution.reshape(source.shape), result.relativeResidual, seconds
