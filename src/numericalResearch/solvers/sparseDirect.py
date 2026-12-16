"""Sparse direct solves with row/column equilibration and original-system defect correction."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

def equilibratedSolve(A,b):
    """Row/column equilibration and defect correction of the unchanged system.

    Keep the best unscaled residual; the caller still checks the original
    unscaled equations at its original tolerance.
    """
    row=np.asarray(abs(A).max(axis=1).toarray()).ravel()
    if np.any(row<=0):raise ValueError('Zero row in sparse system')
    B=(diags(1/row)@A).tocsc()
    col=np.asarray(abs(B).max(axis=0).toarray()).ravel()
    if np.any(col<=0):raise ValueError('Zero column in sparse system')
    scale=1/col
    factor=splu((B@diags(scale)).tocsc())
    def solve(rhs):return scale*factor.solve(rhs/row)
    x=solve(b)
    residual=b-A@x;best=np.linalg.norm(residual)
    for _ in range(8):
        candidate=x+solve(residual)
        r=b-A@candidate;err=np.linalg.norm(r)
        if not np.isfinite(err) or err>=best:break
        x,residual,best=candidate,r,err
    return x

