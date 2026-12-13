"""Optional adapter to a standard third-party algebraic multigrid library."""
from time import perf_counter
import numpy as np
from scipy import sparse
from numericalResearch.solvers.linear import _operator

class AlgebraicMultigrid:
    """Smoothed aggregation preconditioner for independent explicit SPD matrices.
    A has units [B/X]; returned operator maps [B] to [X].
    setupSeconds [s], operatorComplexity [1], levelSizes [unknown counts].
    Caller must supply a suitable SPD system; no physics-specific hierarchy.
    """
    def __init__(self, matrix):
        if not sparse.issparse(matrix):
            raise TypeError("AMG requires an explicit sparse matrix")
        _operator(matrix)
        try:
            import pyamg
        except ImportError as exc:
            raise ImportError('Install the optional dependency: pip install -e ".[amg]"') from exc
        start = perf_counter()
        a = sparse.csr_matrix(matrix, dtype=float, copy=True)
        a.sum_duplicates()
        self._hierarchy = pyamg.smoothed_aggregation_solver(a, symmetry="hermitian")
        self.setupSeconds = perf_counter()-start
        self.operatorComplexity = float(self._hierarchy.operator_complexity())
        self.levelSizes = tuple(level.A.shape[0] for level in self._hierarchy.levels)

    def asPreconditioner(self):
        """Return a standard V-cycle LinearOperator [X/B] for suitable CG."""
        return self._hierarchy.aspreconditioner(cycle="V")
