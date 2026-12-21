"""Optional disk-backed direct factorization of the unchanged sparse system."""
import numpy as np

class EquilibratedPardiso:
    def __init__(self,A,passes):
        from .sparseSystems import equilibrate
        try:
            from pypardiso import PyPardisoSolver
        except ImportError as exc:
            raise ImportError("Install pypardiso for the optional pardiso-ooc method") from exc
        C,self.rows,self.columns=equilibrate(A,np.ones(A.shape[0]),passes)
        self.matrix=C.tocsr()
        self.matrix.sum_duplicates()
        self.matrix.sort_indices()
        self.solver=PyPardisoSolver(mtype=11)
        # Explicit nonsymmetric configuration; PyPardiso uses one-based
        # iparm indices. Out-of-core storage is an algebraic option only.
        for idx,value in ((1,1),(2,2),(8,2),(10,13),(11,1),(13,1),(60,2)):
            self.solver.set_iparm(idx,value)
        try:
            self.solver.factorize(self.matrix)
        except Exception as exc:
            self.close()
            raise RuntimeError("Out-of-core PARDISO factorization failed") from exc
        print("PARDISO_OOC factorized",self.matrix.shape,self.matrix.nnz,
              "peak symbolic KiB",self.solver.get_iparm(15),
              "permanent symbolic KiB",self.solver.get_iparm(16),
              "OOC extra KiB",self.solver.get_iparm(63),flush=True)

    def solve(self,rhs):
        try:
            return self.columns*np.asarray(self.solver.solve(self.matrix,self.rows*rhs)).reshape(-1)
        except Exception as exc:
            raise RuntimeError("Out-of-core PARDISO solve failed") from exc

    def close(self):
        solver=getattr(self,"solver",None)
        if solver is not None:
            self.solver=None
            solver.free_memory(everything=True)

    def __del__(self):
        try:self.close()
        except Exception:pass
