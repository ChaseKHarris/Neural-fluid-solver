"""Approximate block factorization of a constrained momentum-pressure system."""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import diags, coo_matrix
from scipy.sparse.linalg import LinearOperator, spilu


@dataclass(frozen=True)
class SchurSettings:
    """Controls for the approximate velocity and pressure inverses."""
    velocityDropTolerance: float = 1e-3
    velocityFillFactor: float = 8.
    pressureDropTolerance: float = 1e-3
    pressureFillFactor: float = 8.
    pressureMethod: str = "ilu"
    schurVelocityBlockSize: int = 1

    def __post_init__(self):
        if self.schurVelocityBlockSize not in (1, 2, 3):
            raise ValueError("Expected scalar or same-node velocity block")
        if self.pressureMethod not in ("ilu", "amg"):
            raise ValueError("pressureMethod must be ilu or amg")
        for drop, fill in ((self.velocityDropTolerance, self.velocityFillFactor),
                           (self.pressureDropTolerance, self.pressureFillFactor)):
            if not np.isfinite([drop, fill]).all() or drop <= 0 or fill < 1:
                raise ValueError("Invalid block ILU controls")


def velocityBlockInverse(a, size):
    """Sparse inverse of velocity blocks (component-major, identical masks)."""
    n = a.shape[0]
    if n % size or a.shape != (n, n):
        raise ValueError("Velocity block masks/order incompatible with same-node inverse")
    if size == 1:
        return diags(1. / a.diagonal())
    m = n // size
    block = np.empty((m, size, size))
    for i in range(size):
        for j in range(size):
            block[:, i, j] = a[i*m:(i+1)*m, j*m:(j+1)*m].diagonal()
    inv = np.linalg.inv(block)
    if not np.isfinite(inv).all():
        raise ValueError("Invalid velocity block inverse")
    nodes = np.arange(m)
    rows = (nodes[:,None,None] + m*np.arange(size)[None,:,None])
    cols = (nodes[:,None,None] + m*np.arange(size)[None,None,:])
    r,c = np.broadcast_arrays(rows,cols)
    return coo_matrix((inv.ravel(),(r.ravel(),c.ravel())),shape=a.shape).tocsr()


class BlockSchurPreconditioner:
    """Approximate inverse of [ A G ; D C ] with velocity-first ordering.

    S = C - D A^-1 G is approximated by C - D diag(A)^-1 G.
    The outer Krylov iteration solves the unchanged assembled equations.
    """

    def __init__(self, matrix, velocityUnknowns, settings=SchurSettings()):
        n = matrix.shape[0]
        if matrix.shape != (n, n) or not 0 < velocityUnknowns < n:
            raise ValueError("Expected nonempty velocity and pressure blocks")
        start = perf_counter()
        self.velocityUnknowns = velocityUnknowns
        a = matrix[:velocityUnknowns, :velocityUnknowns].tocsc()
        self.gradient = matrix[:velocityUnknowns, velocityUnknowns:].tocsr()
        self.divergence = matrix[velocityUnknowns:, :velocityUnknowns].tocsr()
        c = matrix[velocityUnknowns:, velocityUnknowns:].tocsr()
        diagonal = a.diagonal()
        if not np.isfinite(diagonal).all() or np.any(diagonal == 0):
            raise ValueError("Invalid velocity diagonal")
        # Stabilization permits C != 0 and D != -G.T. A same-node block
        # retains local component coupling from grad-div/diffusion, which a
        # scalar diagonal drops in highly stretched wall elements. The
        # momentum ordering is component-major with identical fixed nodes.
        blockSize = settings.schurVelocityBlockSize
        inverse = velocityBlockInverse(a, blockSize)
        schur = (c - self.divergence @ inverse @ self.gradient).tocsc()
        schur.sum_duplicates()
        schur.eliminate_zeros()
        self.schurAssemblySeconds = perf_counter() - start
        start = perf_counter()
        self.velocityFactor = spilu(
            a, drop_tol=settings.velocityDropTolerance,
            fill_factor=settings.velocityFillFactor, permc_spec="COLAMD")
        self.velocitySetupSeconds = perf_counter() - start
        start = perf_counter()
        pressureScale = np.asarray(abs(schur).max(axis=1).toarray()).ravel()
        if not np.isfinite(pressureScale).all() or np.any(pressureScale == 0):
            raise ValueError("Schur approximation contains an invalid row")
        self.pressureScale = 1. / pressureScale
        scaledSchur = (diags(self.pressureScale) @ schur).tocsc()
        if settings.pressureMethod == "ilu":
            self.pressureFactor = spilu(
                scaledSchur, drop_tol=settings.pressureDropTolerance,
                fill_factor=settings.pressureFillFactor, permc_spec="COLAMD")
            self.pressureSolve = self.pressureFactor.solve
        else:
            try:
                import pyamg
            except ImportError as exc:
                raise ImportError('Install the optional dependency: pip install -e ".[amg]"') from exc
            self.pressureHierarchy = pyamg.smoothed_aggregation_solver(
                scaledSchur.tocsr(), symmetry="nonsymmetric")
            self.pressureSolve = self.pressureHierarchy.aspreconditioner(cycle="V").matvec
        self.pressureSetupSeconds = perf_counter() - start
        self.shape = matrix.shape
        self.schurNonzeros = int(schur.nnz)

    def apply(self, residual):
        """One fixed linear approximate LDU solve."""
        i = self.velocityUnknowns
        u = self.velocityFactor.solve(residual[:i])
        p = self.pressureSolve(self.pressureScale * (residual[i:] - self.divergence @ u))
        u -= self.velocityFactor.solve(self.gradient @ p)
        return np.concatenate((u, p))

    def asPreconditioner(self):
        return LinearOperator(self.shape, matvec=self.apply, dtype=float)

