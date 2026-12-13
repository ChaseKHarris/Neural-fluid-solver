"""Independent scalar elliptic verification, homogeneous Dirichlet boundary."""
import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import cg, spsolve
from time import perf_counter


def assembleOperator(grid):
    """Return CSR approximation of negative Laplacian [m^-2] on RectangleGrid."""
    def line(n,h):
        return diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csr')/h**2
    ax=line(grid.cellsX,grid.lengthX/(grid.cellsX+1))
    ay=line(grid.cellsY,grid.lengthY/(grid.cellsY+1))
    return (kron(eye(grid.cellsY),ax)+kron(ay,eye(grid.cellsX))).tocsr()


def solvePoisson(grid, source, method='cg', tolerance=1e-10):
    """Solve -laplacian(u)=source; source [U/m²], solution [U], residual [1], runtime [s]. U is any consistent scalar unit. source shape (cellsY,cellsX)."""
    source=np.asarray(source,dtype=float)
    if source.shape != (grid.cellsY,grid.cellsX) or not np.isfinite(source).all():
        raise ValueError('Invalid source array')
    a=assembleOperator(grid); b=source.ravel(); start=perf_counter()
    if method=='cg':
        u,info=cg(a,b,rtol=tolerance,atol=0)
        if info: raise RuntimeError(f'CG failed: {info}')
    elif method=='direct': u=spsolve(a,b)
    else: raise ValueError('method must be cg or direct')
    seconds=perf_counter()-start
    residual=np.linalg.norm(a@u-b)/max(np.linalg.norm(b),np.finfo(float).tiny)
    return u.reshape(source.shape), residual, seconds
