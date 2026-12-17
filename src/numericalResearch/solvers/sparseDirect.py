"""Sparse direct solves with row/column equilibration and original-system defect correction."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

def equilibratedSolve(A,b,*,krylovTolerance=None):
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
    if krylovTolerance is not None and best > krylovTolerance*np.linalg.norm(b):
        # Reuse the LU as a right preconditioner, but minimize the original
        # unscaled residual. No refactor or change to the caller's tolerance.
        from scipy.sparse.linalg import LinearOperator, gmres
        op = LinearOperator(A.shape, matvec=lambda y: A@solve(y), dtype=x.dtype)
        direction, _ = gmres(op, residual/best, rtol=.05, atol=0., restart=12, maxiter=2)
        correction = solve(direction)*best
        for fraction in (1.,.5,.25):
            candidate = x + fraction*correction
            err = np.linalg.norm(b - A@candidate)
            if np.isfinite(err) and err < best:
                x = candidate
                break
    return x


def fullDefectCorrection(A, b, x, target, *, maxCorrections=6, restart=24):
    """Correct a near-solution in the original, unrestricted free-row space.

    Right diagonal preconditioning leaves GMRES minimizing the unscaled
    defect. Each increment is accepted only if the explicitly recomputed
    original-row norm decreases. No change to the caller's residual gate.
    A short Krylov basis limits extra memory on the largest volume grids.
    """
    from scipy.sparse.linalg import gmres, LinearOperator
    b=np.asarray(b);x=np.asarray(x).copy()
    defect=b-A@x
    best=float(np.linalg.norm(defect))
    history=[best]
    diagonal=A.diagonal()
    if not np.all(np.isfinite(diagonal)) or np.any(diagonal==0):
        return x,history
    inv=1/diagonal
    operator=LinearOperator(A.shape,matvec=lambda y:A@(inv*y),dtype=A.dtype)
    for _ in range(maxCorrections):
        if best<=target or not np.isfinite(best):break
        # Solve the small defect, rather than the large original RHS. A
        # modest inner tolerance suffices; the original defect decides.
        direction,info=gmres(operator,defect/best,rtol=.05,atol=0.,
                             restart=restart,maxiter=2)
        correction=inv*direction*best
        accepted=False
        for fraction in (1.,.5,.25,2.):
            trial=x+fraction*correction
            remaining=b-A@trial
            norm=float(np.linalg.norm(remaining))
            if np.isfinite(norm) and norm<best:
                x,defect,best=trial,remaining,norm
                history.append(best);accepted=True
                break
        if not accepted:break
    return x,history
