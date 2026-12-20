"""Experimental conservative local diffusion for an assembled scalar FE operator.

The correction is a symmetric graph Laplacian, not a separate transport
model. The original Galerkin/SUPG operator is retained and both residuals
must be reported. No nodal clipping or boundary-value replacement.
"""
import numpy as np
from scipy.sparse import coo_matrix, diags


def localDiffusion(A, active):
    """Cancel positive off-diagonal entries of active rows conservatively."""
    ids = np.flatnonzero(active)
    rows = A[ids].tocsr()
    ii = np.repeat(ids, np.diff(rows.indptr))
    jj = rows.indices
    mask = (ii != jj) & (rows.data > 0)
    edges = coo_matrix((rows.data[mask], (ii[mask], jj[mask])), shape=A.shape).tocsr()
    # Pairwise fluxes are equal and opposite, including fixed-value rows.
    edges = edges.maximum(edges.T)
    return (diags(np.asarray(edges.sum(axis=1)).ravel(), format='csr') - edges).tocsr()


def solveLocalDiffusion(A, q, initial, free, solve, orbit=None, *,
                        target=1.e-4, maxPasses=8):
    """Re-solve full stabilized FE rows as the active set grows.

    Target is an experimental activation scale (K), ten times smaller than
    the benchmark physical tolerance; it does not replace that tolerance.
    The method is a diagnostic until independent refinement demonstrates
    the added diffusion vanishes and the physical solution is unchanged.
    """
    T = initial
    active = np.zeros(len(T), dtype=bool)
    D = coo_matrix(A.shape).tocsr()
    history = []
    for step in range(maxPasses):
        negative = (T < -target) & free
        if orbit is not None:
            # The same support on every orbit copy keeps the preconditioner
            # usable. The actual full assembled rows are always checked.
            selected = np.zeros(orbit.shape[1], dtype=bool)
            selected[orbit.indices[negative]] = True
            negative = selected[orbit.indices] & free
        new = negative & ~active
        if not new.any():
            break
        active |= negative
        D = localDiffusion(A, active)
        M = A + D
        trial = solve(M)
        del M
        if not np.isfinite(trial).all():
            raise RuntimeError('Nonfinite local diffusion scalar solution')
        T = trial
        entry = dict(passNumber=step+1, activeNodes=int(active.sum()),
                     correctionNnz=int(D.nnz), minimumRise_K=float(T.min()))
        history.append(entry)
        print('LOCAL_DIFFUSION:', entry, flush=True)
    return T, D, dict(targetRise_K=-target, history=history,
                      targetMet=bool(T.min() >= -target))
