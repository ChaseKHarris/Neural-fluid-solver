"""Phase-based nonsymmetric sparse direct solver.

The ordering can persist across solves. Numeric factors never do.
"""
from weakref import finalize

import numpy as np


def balanceCSR(A, passes):
    """Equivalent max-norm scaling, without sparse diagonal products."""
    C = A.tocsr(copy=True).astype(np.float64, copy=False)
    C.sum_duplicates()
    C.eliminate_zeros()
    C.sort_indices()
    ptr, col, data = C.indptr, C.indices, C.data
    counts = np.diff(ptr)
    if np.any(counts == 0):
        raise ValueError("PARDISO matrix contains an empty row")
    if C.nnz >= np.iinfo(np.int32).max:
        raise ValueError("PARDISO matrix exceeds the wrapper's 32-bit index limit")
    rows = np.ones(C.shape[0])
    cols = np.ones(C.shape[1])
    for _ in range(passes):
        maxima = np.zeros(C.shape[1])
        np.maximum.at(maxima, col, np.abs(data))
        cs = 1. / np.sqrt(np.maximum(maxima, 1e-30))
        data *= cs[col]
        cols *= cs
        rs = 1. / np.sqrt(np.maximum(np.maximum.reduceat(np.abs(data), ptr[:-1]), 1e-30))
        data *= np.repeat(rs, counts)
        rows *= rs
    return C, rows, cols


class PardisoSymbolic:
    """Own one bounded MKL context; require exact sorted CSR pattern equality."""

    def __init__(self):
        self.solver = None
        self.release = None
        self.matrix = None
        self.analyses = self.reuses = self.factorizations = 0

    def close(self):
        if self.release is not None:
            self.release()
        self.release = self.solver = self.matrix = None

    def _call(self, phase, matrix, rhs):
        self.solver.set_phase(phase)
        # PyPardiso exposes phase selection publicly, but its high-level
        # factorize/solve calls select their own phases. Isolate the adapter.
        from pypardiso.pardiso_wrapper import PyPardisoError
        try:
            return self.solver._call_pardiso(matrix, np.ascontiguousarray(rhs, dtype=np.float64))
        except PyPardisoError as exc:
            raise RuntimeError(f"PARDISO phase {phase} failed: {exc}") from exc

    def factor(self, A, passes):
        C, self.rows, self.cols = balanceCSR(A, passes)
        old = self.matrix
        same = old is not None and C.shape == old.shape and (
            np.array_equal(C.indptr, old.indptr) and np.array_equal(C.indices, old.indices))
        del old
        if not same:
            self.close()
            try:
                from pypardiso import PyPardisoSolver
            except (ImportError, OSError) as exc:
                raise RuntimeError("PARDISO requires the optional pardiso dependencies and MKL runtime") from exc
            self.solver = PyPardisoSolver(mtype=11)
            self.release = finalize(self, self.solver.free_memory, everything=True)
        self.matrix = C
        zero = np.zeros(C.shape[0])
        try:
            if not same:
                self.solver._check_A(C)
                self._call(11, C, zero)
                self.analyses += 1
            else:
                self.reuses += 1
            self._call(22, C, zero)
            self.factorizations += 1
        except Exception:
            self.close()
            raise

    def solve(self, rhs):
        return self.cols * self._call(33, self.matrix, self.rows * rhs)

    def solveTranspose(self, rhs):
        """Solve A.T with the current factor of diag(rows) A diag(cols)."""
        previous=int(self.solver.iparm[11])
        try:
            self.solver.set_iparm(12,2)
            return self.rows*self._call(33,self.matrix,self.cols*rhs)
        finally:
            self.solver.set_iparm(12,previous)
