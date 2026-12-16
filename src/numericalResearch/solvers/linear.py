"""Real-valued general-purpose linear algebra; independent of physical geometry.

The caller supplies a well-posed A x = b. No physical equation assembly,
boundary conditions, nullspace handling, or coupled physics is provided.
"""
from dataclasses import dataclass
from functools import cached_property
from time import perf_counter
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, aslinearoperator, cg, gmres, splu

@dataclass(frozen=True)
class LinearResult:
    """Solution [X], residual norm [B], relative residual [1], time [s].
    iterations counts CG steps or GMRES inner steps; direct solves report None.
    """
    solution: np.ndarray
    residualNorm: float
    relativeResidual: float
    iterations: int | None
    solveSeconds: float
    converged: bool
    solverInfo: int

def _operator(matrix):
    if not isinstance(matrix, LinearOperator):
        if sparse.issparse(matrix):
            if np.iscomplexobj(matrix.data) or not np.isfinite(matrix.data).all():
                raise ValueError("Only finite real matrices are supported")
            matrix = matrix.astype(float, copy=False)
        else:
            raw = np.asarray(matrix)
            if np.iscomplexobj(raw) or not np.isfinite(raw).all():
                raise ValueError("Only finite real matrices are supported")
            matrix = raw.astype(float, copy=False)
    op = aslinearoperator(matrix)
    if op.shape[0] != op.shape[1] or op.shape[0] == 0:
        raise ValueError("Expected a nonempty square operator")
    if op.dtype is None or np.issubdtype(op.dtype, np.complexfloating):
        raise ValueError("Operator must have a real dtype")
    return op

def _rhs(value, n, label):
    raw = np.asarray(value)
    if np.iscomplexobj(raw):
        raise ValueError(f"{label} must be real")
    result = np.asarray(raw, dtype=float)
    if result.shape != (n,) or not np.isfinite(result).all():
        raise ValueError(f"{label} must be a finite vector of length {n}")
    return result

def _tolerances(rtol, atol):
    if not np.isfinite(rtol) or not np.isfinite(atol) or not 0 <= rtol < 1 or atol < 0:
        raise ValueError("Require 0 <= rtol < 1 and atol >= 0")
    if rtol == 0 and atol == 0:
        raise ValueError("At least one tolerance must be positive")

def _result(op, b, x, iterations, elapsed, info, rtol, atol):
    x = np.asarray(x, dtype=float)
    rn = float(np.linalg.norm(op @ x - b))
    bn = float(np.linalg.norm(b))
    relative = rn / bn if bn else (0.0 if rn == 0 else float("inf"))
    good = info == 0 and np.isfinite(x).all() and np.isfinite(rn) and rn <= max(atol, rtol * bn)
    return LinearResult(x, rn, relative, iterations, elapsed, bool(good), int(info))

def jacobiPreconditioner(matrix, *, requirePositive=True):
    """Return diagonal inverse as LinearOperator [X/B] for explicit A [B/X].
    CG requires a positive diagonal and a symmetric positive definite system.
    """
    if isinstance(matrix, LinearOperator):
        raise TypeError("Provide an explicit matrix to construct Jacobi")
    op = _operator(matrix)
    diagonal = np.asarray(matrix.diagonal(), dtype=float) if sparse.issparse(matrix) else np.diag(np.asarray(matrix, dtype=float))
    if not np.isfinite(diagonal).all() or np.any(diagonal == 0) or (requirePositive and np.any(diagonal <= 0)):
        raise ValueError("Invalid diagonal for requested preconditioner")
    inverse = 1.0 / diagonal
    return LinearOperator(op.shape, matvec=lambda x: inverse * x, dtype=float)

def solveLinear(matrix, rhs, *, method="cg", preconditioner=None, initialGuess=None,
                rtol=1e-9, atol=0.0, maxIterations=None, restart=None,
                raiseOnFailure=True, progress=None, stage: str = 'linear'):
    """Solve a real square A [B/X] x [X] = b [B], with consistent units.
    matrix: dense/sparse array or LinearOperator; rhs and initialGuess: vectors.
    CG requires SPD A and compatible SPD preconditioner; GMRES allows general
    nonsingular A. Caller is responsible for these properties and conditioning.
    preconditioner: inverse-like operator [X/B], not A itself.
    GMRES maxIterations counts restart cycles; CG counts iterations.
    atol [B], rtol [1]. Report final independently recomputed true residual.
    Does not silently accept failed iteration or singular/incompatible systems.
    """
    _tolerances(rtol, atol)
    op = _operator(matrix)
    b = _rhs(rhs, op.shape[0], "rhs")
    guess = None if initialGuess is None else _rhs(initialGuess, op.shape[0], "initialGuess")
    if method not in ("cg", "gmres", "lu"):
        raise ValueError("method must be cg, gmres or lu")
    if maxIterations is not None and (not isinstance(maxIterations, int) or maxIterations < 1):
        raise ValueError("maxIterations must be a positive integer")
    if method == "lu":
        if preconditioner is not None or initialGuess is not None:
            raise ValueError("LU does not accept an initial guess or preconditioner")
        result = SparseFactorization(matrix).solve(b, rtol=rtol, atol=atol, raiseOnFailure=raiseOnFailure)
        if progress is not None:
            progress.emit(stage, 'relative algebraic residual', result.relativeResidual, method='LU')
        return result
    pre = None if preconditioner is None else _operator(preconditioner)
    if pre is not None and pre.shape != op.shape:
        raise ValueError("Preconditioner shape mismatch")
    count = 0
    def callback(value):
        nonlocal count
        count += 1
        if progress is not None:
            if method == 'cg':
                residual = np.linalg.norm(op @ value - b) / max(np.linalg.norm(b), 1e-300)
                progress.emit(stage, 'relative algebraic residual', residual, count, 'CG')
            else:
                progress.emit(stage, 'relative preconditioned residual', float(value), count, 'GMRES')
    start = perf_counter()
    if method == "cg":
        if restart is not None:
            raise ValueError("restart is only valid for GMRES")
        x, info = cg(op, b, x0=guess, M=pre, rtol=rtol, atol=atol,
                     maxiter=maxIterations, callback=callback)
    else:
        x, info = gmres(op, b, x0=guess, M=pre, rtol=rtol, atol=atol,
                        maxiter=maxIterations, restart=restart, callback=callback,
                        callback_type="pr_norm")
    result = _result(op, b, x, count, perf_counter()-start, info, rtol, atol)
    if progress is not None:
        progress.emit(stage, 'relative algebraic residual', result.relativeResidual, count, method.upper())
    if raiseOnFailure and not result.converged:
        raise RuntimeError(f"{method} failed: info={info}, residual={result.relativeResidual:.3e}")
    return result

class SparseFactorization:
    """Reusable SuperLU factorization of a fixed explicit real square A [B/X].
    setupSeconds [s]; storedBytes counts sparse numerical arrays [bytes],
    including a private matrix copy and L/U factors, not process peak memory.
    Rebuild whenever any matrix coefficient changes.
    """
    def __init__(self, matrix):
        if isinstance(matrix, LinearOperator):
            raise TypeError("Sparse LU requires an explicit matrix")
        _operator(matrix)
        start = perf_counter()
        self._matrix = sparse.csc_matrix(matrix, dtype=float, copy=True)
        self._matrix.sum_duplicates()
        self._matrix.sort_indices()
        self._factor = splu(self._matrix)
        self.setupSeconds = perf_counter()-start

    @cached_property
    def storedBytes(self):
        """Count storage only when requested, since SuperLU exports both factors."""
        sparseBytes = sum(a.data.nbytes+a.indices.nbytes+a.indptr.nbytes
                          for a in (self._matrix,self._factor.L,self._factor.U))
        return sparseBytes + self._factor.perm_r.nbytes + self._factor.perm_c.nbytes

    def solve(self, rhs, *, rtol=1e-9, atol=0.0, raiseOnFailure=True):
        """Solve one RHS [B], return LinearResult with solution [X].
        Solve time excludes factorization setup and final residual check.
        """
        _tolerances(rtol, atol)
        b = _rhs(rhs, self._matrix.shape[0], "rhs")
        start = perf_counter()
        x = self._factor.solve(b)
        result = _result(self._matrix, b, x, None, perf_counter()-start, 0, rtol, atol)
        if raiseOnFailure and not result.converged:
            raise RuntimeError(f"LU residual check failed: {result.relativeResidual:.3e}")
        return result
