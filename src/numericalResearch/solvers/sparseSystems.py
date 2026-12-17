"""Constrained sparse linear solver, independent of FE assembly and POD."""
from dataclasses import dataclass
from time import perf_counter
from weakref import finalize
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu, spilu, gmres, lgmres, bicgstab, LinearOperator
from .blockSchur import BlockSchurPreconditioner, SchurSettings
from .axialSchwarz import AxialSchwarz
from .pardisoSymbolic import PardisoSymbolic


DIRECT_METHODS = ("lu", "geometric-lu", "pardiso", "pardiso-symbolic")


@dataclass(frozen=True)
class ReuseSettings:
    relativeTolerance: float = 1e-8
    maxCycles: int = 2
    restart: int = 25
    reuse: bool = True
    method: str = "lu"
    dropTolerance: float = 1e-3
    fillFactor: float = 8.
    allowDirectFallback: bool = False
    console: bool = False
    warmStart: bool = True
    schur: SchurSettings = SchurSettings()
    absoluteTolerance: float = 1e-12
    equilibrationPasses: int = 0
    schwarzBlockPlanes: int = 6
    schwarzOverlap: int = 2
    schwarzLocalDrop: float = 0.
    schwarzLocalFill: float = 8.
    schwarzGeometric: bool = False
    symbolicPreconditioner: bool = False

    def __post_init__(self):
        if self.symbolicPreconditioner and self.method != "pardiso-symbolic":
            raise ValueError("Symbolic preconditioning requires pardiso-symbolic")
        if self.method not in (*DIRECT_METHODS, "ilu-gmres", "schur-gmres", "ilu-bicgstab", "schur-bicgstab", "axial-gmres", "axial-lgmres"):
            raise ValueError("Unknown sparse solution method")
        if (not np.isfinite([self.relativeTolerance, self.dropTolerance, self.fillFactor, self.absoluteTolerance]).all()
                or not 0 < self.relativeTolerance < 1 or self.dropTolerance <= 0
                or self.absoluteTolerance < 0 or self.equilibrationPasses < 0 or self.fillFactor < 1 or self.maxCycles < 1 or self.restart < 1 or self.schwarzBlockPlanes < 2 or self.schwarzOverlap < 1 or self.schwarzLocalDrop < 0 or self.schwarzLocalFill < 1):
            raise ValueError("Invalid linear reuse settings")


def equilibrate(A, rhs, passes):
    """Two-sided max-norm equilibration preserving the physical linear system."""
    C = A.tocsc()
    d = rhs.copy()
    columns = np.ones(C.shape[1])
    for _ in range(passes):
        cs = 1. / np.sqrt(np.maximum(np.asarray(abs(C).max(axis=0).toarray()).ravel(), 1e-30))
        C = (C @ diags(cs)).tocsc()
        columns *= cs
        rs = 1. / np.sqrt(np.maximum(np.asarray(abs(C).max(axis=1).toarray()).ravel(), 1e-30))
        C = (diags(rs) @ C).tocsc()
        d *= rs
    return C, d, columns


class _PardisoFactor:
    """Factor a nonsymmetric sparse matrix through the optional MKL backend."""

    def __init__(self, matrix):
        try:
            from pypardiso import PyPardisoSolver
        except (ImportError, OSError) as exc:
            raise RuntimeError("PARDISO requires the optional pardiso dependencies and MKL runtime") from exc
        self.matrix = matrix.tocsr()
        self.matrix.sort_indices()
        self.solver = PyPardisoSolver(mtype=11, size_limit_storage=0)
        finalize(self, self.solver.free_memory, everything=True)
        self.solver.factorize(self.matrix)

    def solve(self, rhs):
        return self.solver.solve(self.matrix, rhs)


class EquilibratedLU:
    """Factor a balanced matrix, but expose an inverse in physical coordinates."""
    def __init__(self, A, passes, permutation=None, *, pardiso=False):
        C,self.rows,self.columns=equilibrate(A,np.ones(A.shape[0]),passes)
        self.permutation=permutation
        if pardiso:
            self.factor = _PardisoFactor(C)
        elif permutation is None:
            self.factor = splu(C)
        else:
            self.factor = splu(C[permutation][:, permutation].tocsc(),
                               permc_spec="NATURAL", diag_pivot_thresh=.1)
    def solve(self, rhs):
        if self.permutation is None:return self.columns*self.factor.solve(self.rows*rhs)
        p=self.permutation;y=np.empty(len(rhs));y[p]=self.factor.solve((self.rows*rhs)[p]);return self.columns*y


class ReusedLinearSystems:
    """Checked sparse solves with cached preconditioners and initial guesses.

    velocityUnknowns counts velocity DOFs before boundary elimination.
    The component-major FE ordering places pressure after all velocities.
    """

    supportsInexact = True

    def __init__(self, settings=ReuseSettings(), *, velocityUnknowns=None, dofPlanes=None, dofCoordinates=None):
        self.settings = settings
        self.velocityUnknowns = velocityUnknowns
        self.dofPlanes = None if dofPlanes is None else np.asarray(dofPlanes)
        self.dofCoordinates = None if dofCoordinates is None else np.asarray(dofCoordinates)
        self.cache = {}
        self.symbolic = PardisoSymbolic()
        self.symbolicKey = None
        self.guesses = {}
        self.factorizations = 0
        self.reuses = 0
        self.factorSeconds = 0.
        self.solveSeconds = 0.
        self.statistics = {}

    def projectInitial(self, field, x, fixed, values):
        x = x.copy()
        x[fixed] = values
        if self.settings.warmStart:
            free = np.ones(len(x), bool)
            free[fixed] = False
            self.guesses[(field, free.tobytes())] = x[free].copy()
        return x

    def clear(self):
        """Release cached factors and guesses while retaining diagnostics."""
        self.cache.clear()
        self.symbolic.close()
        self.symbolicKey = None
        self.guesses.clear()

    def solve(self, A, b, fixed, values, rtol, *, progress=None, stage="linear", field, inexact=False):
        start = perf_counter()
        free = np.ones(len(b), bool)
        free[fixed] = False
        x = np.zeros(len(b))
        x[fixed] = values
        if not free.any():
            return x
        B = A[free][:, free]
        B = B.tocsr() if self.settings.method == "pardiso-symbolic" else B.tocsc()
        rhs = (b - A @ x)[free]
        key = (field, free.tobytes())
        # Only the explicitly requested inexact path may exceed the final cap.
        tol = rtol if inexact else min(rtol, self.settings.relativeTolerance)
        scale = max(np.linalg.norm(rhs), 1e-30)
        target = max(tol * scale, self.settings.absoluteTolerance)
        method = self.settings.method
        split = None
        if method.startswith("schur-"):
            if field == "momentum":
                if self.velocityUnknowns is None or not 0 < self.velocityUnknowns < len(b):
                    raise ValueError("Schur momentum solve requires original velocity DOF count")
                split = int(free[:self.velocityUnknowns].sum())
                block = self.settings.schur.schurVelocityBlockSize
                if block > 1:
                    masks = free[:self.velocityUnknowns].reshape(block,-1)
                    if not np.all(masks == masks[0]):
                        raise ValueError("Velocity blocks require identical component masks")
                if split == 0 or split == B.shape[0]:
                    method = "ilu-" + method.split("-",1)[1]
            else:
                method = "ilu-" + method.split("-",1)[1]
        stat = self.statistics.setdefault(field, dict(
            solves=0, iterations=0, attempts=0, setups=0, setupSeconds=0.,
            krylovSeconds=0., preparationSeconds=0., maximumResidual=0.,
            reusedSolves=0, warmStarts=0, directFallbacks=0, failedSolves=0,
            strictSolves=0, inexactSolves=0, maximumStrictResidual=0., maximumInexactResidual=0.))
        stat["preparationSeconds"] += perf_counter() - start
        stat["solves"] += 1
        stat["inexactSolves" if inexact else "strictSolves"] += 1
        guess = self.guesses.get(key) if self.settings.warmStart else None
        if guess is not None:
            stat["warmStarts"] += 1
        v = None
        if method == "pardiso-symbolic":
            if self.settings.reuse:
                raise ValueError("Use --no-reuse with pardiso-symbolic: this method reuses only ordering")
            if (self.settings.symbolicPreconditioner and key==self.symbolicKey
                    and self.symbolic.matrix is not None):
                try:
                    pre=LinearOperator(B.shape,matvec=self.symbolic.solve,dtype=float)
                    v=self._gmres(B,rhs,B,rhs,pre,guess,tol,target,stat,progress,stage,"PARDISO reuse-GMRES")
                    if v is not None:
                        self._recordReuse(stat)
                except (RuntimeError,ValueError,TypeError) as exc:
                    stat["symbolicPreconditionerLastError"]=str(exc)
                    v=None
            if v is None:
                t = perf_counter()
                analyzed, reused = self.symbolic.analyses, self.symbolic.reuses
                try:
                    self.symbolic.factor(B, self.settings.equilibrationPasses)
                    self.symbolicKey=key
                    self._recordSetup(stat, perf_counter() - t)
                    v = self.symbolic.solve(rhs)
                    for _ in range(3):
                        correction = rhs - B @ v
                        if np.linalg.norm(correction) <= target:
                            break
                        v += self.symbolic.solve(correction)
                    if not np.isfinite(v).all() or not np.linalg.norm(B @ v - rhs) <= target:
                        v = None
                except (RuntimeError, ValueError, TypeError) as exc:
                    stat["symbolicLastError"] = str(exc)
                    v = None
                stat["symbolicAnalyses"] = stat.get("symbolicAnalyses", 0) + self.symbolic.analyses - analyzed
                stat["symbolicReuses"] = stat.get("symbolicReuses", 0) + self.symbolic.reuses - reused
            if v is None:
                self.symbolic.close()
                self.symbolicKey=None
                stat["directFallbacks"] += 1
                method = "pardiso"
        elif method not in DIRECT_METHODS:
            v = self._iterative(B, rhs, key, target, tol, method, split,
                                guess, stat, progress, stage, planes=(self.dofPlanes[free] if method.startswith("axial-") and self.dofPlanes is not None and len(self.dofPlanes)==len(free) else None), coordinates=(self.dofCoordinates[free] if self.dofCoordinates is not None and len(self.dofCoordinates)==len(free) else None))
            if v is None:
                if not self.settings.allowDirectFallback:
                    stat["failedSolves"] += 1
                    raise RuntimeError(f"{method} failed true residual gate for {field}")
                stat["directFallbacks"] += 1
        elif self.settings.reuse and key in self.cache:
            pre = LinearOperator(B.shape, matvec=self.cache[key].solve, dtype=float)
            v = self._gmres(B, rhs, B, rhs, pre, guess, tol, target,
                            stat, progress, stage, "LU-GMRES")
            if v is not None:
                self._recordReuse(stat)
        if v is None:
            self.cache.pop(key, None)
            if self.settings.console:
                print(f"  {field}: direct LU {B.shape[0]:,} DOF, {B.nnz:,} nonzeros", flush=True)
            t = perf_counter()
            if method=="geometric-lu":
                from .geometricOrdering import geometricOrdering
                if self.dofCoordinates is None or len(self.dofCoordinates)!=len(free):raise ValueError("Geometric LU requires a coordinate for every original DOF")
                permutation=geometricOrdering(B,self.dofCoordinates[free])
                lu=EquilibratedLU(B,self.settings.equilibrationPasses,permutation)
            elif method == "pardiso":
                lu = EquilibratedLU(B, self.settings.equilibrationPasses, pardiso=True)
            else:
                lu = EquilibratedLU(B,self.settings.equilibrationPasses) if self.settings.equilibrationPasses else splu(B)
            self._recordSetup(stat, perf_counter() - t)
            v = lu.solve(rhs)
            # Correct original-system roundoff after factoring the scaled system.
            if self.settings.equilibrationPasses:
                for _ in range(3):
                    correction=rhs-B@v
                    if np.linalg.norm(correction)<=target: break
                    v += lu.solve(correction)
            if method in DIRECT_METHODS and self.settings.reuse:
                self.cache[key] = lu
        residual = np.linalg.norm(B @ v - rhs)
        relative = float(residual / scale)
        if not np.isfinite(v).all() or not np.isfinite(residual) or residual > target:
            stat["failedSolves"] += 1
            raise RuntimeError(f"Full-order residual failure {field}: {relative:.3e}")
        stat["maximumResidual"] = max(stat["maximumResidual"], relative)
        label = "maximumInexactResidual" if inexact else "maximumStrictResidual"
        stat[label] = max(stat[label],relative)
        if self.settings.warmStart:
            self.guesses[key] = v.copy()
        x[free] = v
        self.solveSeconds += perf_counter() - start
        return x

    def _recordSetup(self, stat, elapsed):
        self.factorizations += 1
        self.factorSeconds += elapsed
        stat["setups"] += 1
        stat["setupSeconds"] += elapsed

    def _recordReuse(self, stat):
        self.reuses += 1
        stat["reusedSolves"] += 1

    def _gmres(self, B, rhs, C, d, pre, guess, tol, target,
               stat, progress, stage, label, columnScale=None):
        count = 0

        def callback(value):
            nonlocal count
            count += 1
            if progress is not None:
                progress.emit(stage, "relative preconditioned residual", value, count, label)

        start = perf_counter()
        # Scaled convergence is only a stopping aid. Acceptance checks B.
        v, _ = gmres(C, d, x0=guess, M=pre, rtol=tol * .1, atol=0.,
                     restart=self.settings.restart, maxiter=self.settings.maxCycles,
                     callback=callback, callback_type="pr_norm")
        stat["krylovSeconds"] += perf_counter() - start
        stat["iterations"] += count
        stat["attempts"] += 1
        v = v if columnScale is None else columnScale * v
        residual = np.linalg.norm(B @ v - rhs)
        relative = float(residual / max(np.linalg.norm(rhs), 1e-30))
        if progress is not None:
            progress.emit(stage, "relative algebraic residual", relative, count, label)
        if self.settings.console:
            print(f"  {stage}: {label} {count} iterations, true residual {relative:.3e}", flush=True)
        return v if np.isfinite(v).all() and residual <= target else None

    def _lgmres(self,B,rhs,C,d,pre,guess,tol,target,stat,progress,stage,label,columnScale=None):
        count=0
        def callback(x):
            nonlocal count
            count+=1
            if progress is not None:
                v=x if columnScale is None else columnScale*x
                progress.emit(stage,"LGMRES outer original residual",float(np.linalg.norm(B@v-rhs)/max(np.linalg.norm(rhs),1e-30)),count,label)
        start=perf_counter()
        v,info=lgmres(C,d,x0=guess,M=pre,rtol=tol*.1,atol=0.,inner_m=self.settings.restart,
                     maxiter=self.settings.maxCycles,outer_k=5,callback=callback)
        stat["krylovSeconds"]+=perf_counter()-start
        stat["lgmresOuterIterations"]=stat.get("lgmresOuterIterations",0)+count
        stat["attempts"]+=1
        v=v if columnScale is None else columnScale*v
        residual=np.linalg.norm(B@v-rhs)
        if progress is not None:progress.emit(stage,"relative algebraic residual",float(residual/max(np.linalg.norm(rhs),1e-30)),count,label)
        return v if np.isfinite(v).all() and np.isfinite(residual) and residual<=target else None

    def _bicgstab(self, B, rhs, C, d, pre, guess, tol, target,
                  stat, progress, stage, label, columnScale=None):
        """Short-recurrence Krylov alternative; identical unscaled residual gate."""
        count = 0
        def callback(x):
            nonlocal count
            count += 1
            # Only compute a monitoring residual at the requested interval.
            # Always verify the final unscaled residual independently below.
            if progress is not None and count % progress.every == 0:
                value = np.linalg.norm(B @ (x if columnScale is None else columnScale*x) - rhs) / max(np.linalg.norm(rhs), 1e-30)
                progress.emit(stage, "relative algebraic residual (iteration)", value, count, label)
        start = perf_counter()
        v, info = bicgstab(C,d,x0=guess,M=pre,rtol=tol*.1,atol=0.,
                          maxiter=self.settings.restart*self.settings.maxCycles,callback=callback)
        stat["krylovSeconds"] += perf_counter()-start
        stat["iterations"] += count
        stat["attempts"] += 1
        v = v if columnScale is None else columnScale * v
        residual = np.linalg.norm(B @ v-rhs)
        relative = float(residual/max(np.linalg.norm(rhs),1e-30))
        if progress is not None:
            progress.emit(stage,"relative algebraic residual",relative,count,label)
        if self.settings.console:
            print(f"  {stage}: {label} {count} callbacks, info={info}, true residual {relative:.3e}",flush=True)
        return v if np.isfinite(v).all() and np.isfinite(residual) and residual<=target else None

    def _iterative(self, B, rhs, key, target, tol, method, split,
                   guess, stat, progress, stage, planes=None, coordinates=None):
        start = perf_counter()
        scale = np.maximum(np.asarray(abs(B).max(axis=1).toarray()).ravel(), 1e-30)
        C = (diags(1. / scale) @ B).tocsc()
        d = rhs / scale
        columnScale = None
        if self.settings.equilibrationPasses:
            # C = R B S, d = R rhs, x = S y. Physical residual is
            # always checked on B and x, never the balanced system.
            C, d, columnScale = equilibrate(C, d, self.settings.equilibrationPasses)
            if guess is not None:
                guess = guess / columnScale
        stat["preparationSeconds"] += perf_counter() - start
        label = ("Axial-Schwarz-" if method.startswith("axial-") else "Schur-" if method.startswith("schur-") else "ILU-") + ("BiCGSTAB" if method.endswith("bicgstab") else "LGMRES" if method.endswith("lgmres") else "GMRES")
        for fresh in (False, True):
            if not fresh and (not self.settings.reuse or key not in self.cache):
                continue
            try:
                if fresh:
                    self.cache.pop(key, None)
                    if self.settings.console:
                        print(f"  {stage}: {label} setup {B.shape[0]:,} DOF, {B.nnz:,} nonzeros", flush=True)
                    t = perf_counter()
                    if method.startswith("schur-"):
                        factor = BlockSchurPreconditioner(C, split, self.settings.schur)
                        pre = factor.asPreconditioner()
                        stat.update(velocityUnknowns=split, pressureUnknowns=C.shape[0]-split,
                                    schurNonzeros=factor.schurNonzeros,
                                    pressureMethod=self.settings.schur.pressureMethod)
                        for name in ("schurAssemblySeconds", "velocitySetupSeconds", "pressureSetupSeconds"):
                            stat[name] = stat.get(name, 0.) + getattr(factor, name)
                    elif method.startswith("axial-"):
                        if planes is None:raise ValueError("Axial Schwarz needs plane ID per original DOF")
                        factor=AxialSchwarz(C,planes,blockPlanes=self.settings.schwarzBlockPlanes,overlap=self.settings.schwarzOverlap,localDrop=self.settings.schwarzLocalDrop or None,localFill=self.settings.schwarzLocalFill,coordinates=coordinates if self.settings.schwarzGeometric else None)
                        pre=factor.asPreconditioner()
                        stat.update(schwarzSubdomains=len(factor.blocks),schwarzFactorNonzeros=factor.factorNonzeros,schwarzLocalDrop=self.settings.schwarzLocalDrop,schwarzLocalFill=self.settings.schwarzLocalFill)
                    else:
                        factor = spilu(C, drop_tol=self.settings.dropTolerance,
                                       fill_factor=self.settings.fillFactor, permc_spec="COLAMD")
                        pre = LinearOperator(C.shape, matvec=factor.solve, dtype=float)
                    self._recordSetup(stat, perf_counter() - t)
                    if self.settings.reuse:
                        self.cache[key] = pre
                else:
                    pre = self.cache[key]
                kernel = self._lgmres if method.endswith("lgmres") else self._bicgstab if method.endswith("bicgstab") else self._gmres
                v = kernel(B, rhs, C, d, pre, guess, tol, target,
                           stat, progress, stage, label, columnScale)
                if v is not None:
                    if not fresh:
                        self._recordReuse(stat)
                    return v
            except (RuntimeError, ValueError) as exc:
                stat.setdefault("preconditionerErrors",[]).append(str(exc))
                if self.settings.console:
                    print(f"  {stage}: {label} attempt failed: {exc}", flush=True)
                self.cache.pop(key, None)
        return None

    def diagnostics(self):
        return dict(factorizations=self.factorizations, reusedSolves=self.reuses,
                    factorSeconds=self.factorSeconds, linearSeconds=self.solveSeconds,
                    systems=self.statistics)



