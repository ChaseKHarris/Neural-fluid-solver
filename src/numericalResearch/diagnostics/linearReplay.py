"""Capture successive assembled linear systems for controlled backend comparisons.

The recorder delegates real solves until its requested snapshot count is
reached, then interrupts before solving the final captured system. It does
not manufacture matrices, alter the physical RHS, or advance physical time.
"""
from dataclasses import dataclass
import numpy as np


class ReplayCaptured(Exception):
    """Requested number of systems captured."""


@dataclass(frozen=True)
class LinearSystemSnapshot:
    matrix: object
    rhs: np.ndarray
    fixed: np.ndarray
    values: np.ndarray
    tolerance: float

    @classmethod
    def capture(cls, A, b, fixed, values, rtol):
        return cls(A.copy(), b.copy(), fixed.copy(), values.copy(), float(rtol))

    def solve(self, backend, field):
        return backend.solve(self.matrix, self.rhs, self.fixed, self.values,
                             self.tolerance, field=field, stage=field)

    def relativeResidual(self, solution):
        free = np.ones(len(self.rhs), dtype=bool)
        free[self.fixed] = False
        lift = np.zeros_like(self.rhs)
        lift[self.fixed] = self.values
        rhsNorm = max(np.linalg.norm((self.rhs-self.matrix@lift)[free]), 1e-30)
        return float(np.linalg.norm((self.matrix@solution-self.rhs)[free])/rhsNorm)


class LinearReplayRecorder:
    """Record one field from a genuine nonlinear trajectory.

    Only strict map evaluations are sampled. The delegate remains the normal
    full-order solver; the recorder is benchmark instrumentation, not a
    production linear backend.
    """
    supportsInexact = False

    def __init__(self, delegate, field, count):
        if type(count) is not int or count < 1:
            raise ValueError("Capture count must be a positive integer")
        self.delegate = delegate
        self.field = field
        self.count = count
        self.systems = []
        self.initialGuess = None

    def projectInitial(self, field, x, fixed, values):
        result = self.delegate.projectInitial(field, x, fixed, values)
        if field == self.field and self.initialGuess is None:
            self.initialGuess = result.copy()
        return result

    def solve(self, A, b, fixed, values, rtol, *, progress=None,
              stage="linear", field, inexact=False):
        if inexact:
            raise ValueError("Replay capture requires strict linear solves")
        if field == self.field:
            self.systems.append(LinearSystemSnapshot.capture(A,b,fixed,values,rtol))
            if len(self.systems) == self.count:
                raise ReplayCaptured
        return self.delegate.solve(A,b,fixed,values,rtol,progress=progress,
                                   stage=stage,field=field)
