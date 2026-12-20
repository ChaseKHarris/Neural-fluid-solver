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


def fullDefectCorrection(A, b, x, target, *, maxCorrections=6, restart=24, stagnationCycles=0):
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
        accepted=False
        # Retry a stalled direction with more inner cycles, but retain
        # the same Krylov storage and the raw original residual acceptance.
        for cycles in (2,stagnationCycles):
            if cycles<2:continue
            direction,info=gmres(operator,defect/best,rtol=.05 if cycles==2 else .005,atol=0.,
                                 restart=restart,maxiter=cycles)
            correction=inv*direction*best
            for fraction in (1.,.5,.25,2.):
                trial=x+fraction*correction
                remaining=b-A@trial
                norm=float(np.linalg.norm(remaining))
                if np.isfinite(norm) and norm<best:
                    x,defect,best=trial,remaining,norm
                    history.append(best);accepted=True
                    break
            if accepted:break
        if not accepted:break
    return x,history


def widerResidual(A,b,x,*,rows=4096):
    """Original stored coefficients and vector, accumulated in extended precision."""
    result=np.empty(len(b),dtype=np.longdouble)
    xx=np.asarray(x,dtype=np.longdouble)
    for lo in range(0,len(b),rows):
        sl=slice(lo,min(lo+rows,len(b)))
        result[sl]=A[sl].astype(np.longdouble)@xx-np.asarray(b[sl],dtype=np.longdouble)
    return result


def residualRoundoffDiagnostic(A,b,x,*,rows=4096):
    """Compare original float64 row accumulation to wider accumulation.

    This is diagnostic only: the solution, stored matrix coefficients and
    caller's strict residual calculation are not changed. Chunk the cast
    to avoid allocating a second full sparse matrix.
    """
    raw=A@x-b
    wider=np.empty(len(b),dtype=np.longdouble)
    xx=np.asarray(x,dtype=np.longdouble)
    for lo in range(0,len(b),rows):
        sl=slice(lo,min(lo+rows,len(b)))
        wider[sl]=A[sl].astype(np.longdouble)@xx-np.asarray(b[sl],dtype=np.longdouble)
    norm=max(float(np.linalg.norm(b)),1e-30)
    diff=wider-np.asarray(raw,dtype=np.longdouble)
    top=np.argsort(abs(raw))[-8:][::-1]
    return dict(rawRelative=float(np.linalg.norm(raw)/norm),
                widerRelative=float(np.sqrt(np.sum(wider*wider))/norm),
                accumulationDifferenceRelative=float(np.sqrt(np.sum(diff*diff))/norm),
                precisionBits=int(np.finfo(np.longdouble).nmant),
                largestFreeRows=[int(k) for k in top],
                rawValues=[float(raw[k]) for k in top],
                widerValues=[float(wider[k]) for k in top])


def polishDualResidual(A,b,x,target,*,maxCorrections=12,restart=24):
    """Minimize both original-row residual accumulations on one float64 field.

    Near cancellation, an accurate defect correction can reduce the true
    residual while leaving the naive CSR accumulation above target. Search
    along full-space Krylov increments using BOTH norms, with no change to
    stored coefficients, unknown precision, or either acceptance limit.
    """
    from scipy.sparse.linalg import gmres, LinearOperator
    x=np.asarray(x).copy()
    raw=A@x-b;wide=widerResidual(A,b,x)
    norms=lambda a,w:(float(np.linalg.norm(a)),float(np.linalg.norm(w)))
    rn,wn=norms(raw,wide)
    history=[(rn,wn)]
    diagonal=A.diagonal()
    if not np.all(np.isfinite(diagonal)) or np.any(diagonal==0):return x,history
    inv=1/diagonal
    op=LinearOperator(A.shape,matvec=lambda y:A@(inv*y),dtype=A.dtype)
    for _ in range(maxCorrections):
        if max(rn,wn)<=target:break
        best=max(rn,wn);chosen=None
        for defect in (raw,np.asarray(wide,dtype=float),.5*(raw+np.asarray(wide,dtype=float))):
            scale=float(np.linalg.norm(defect))
            if scale==0:continue
            direction,_=gmres(op,-defect/scale,rtol=.05,atol=0.,restart=restart,maxiter=3)
            correction=inv*direction*scale
            for fraction in (1.,.75,.5,.25,.125,1.5,2.):
                trial=x+fraction*correction
                rr=A@trial-b
                nr=float(np.linalg.norm(rr))
                if nr>=best:continue
                ww=widerResidual(A,b,trial)
                nw=float(np.linalg.norm(ww))
                if np.isfinite(nw) and max(nr,nw)<best:
                    chosen=(trial,rr,ww,nr,nw);best=max(nr,nw)
                if best<=target:break
            if best<=target:break
        if chosen is None:break
        x,raw,wide,rn,wn=chosen
        history.append((rn,wn))
    return x,history


def precisionMatvec(A,x,*,rows=4096):
    """Apply stored CSR to the actual state dtype, with bounded allocation."""
    if np.asarray(x).dtype.itemsize<=np.dtype(float).itemsize:return A@x
    result=np.empty(A.shape[0],dtype=np.result_type(A.dtype,x.dtype))
    for lo in range(0,len(result),rows):
        sl=slice(lo,min(lo+rows,len(result)))
        result[sl]=A[sl]@x
    return result
