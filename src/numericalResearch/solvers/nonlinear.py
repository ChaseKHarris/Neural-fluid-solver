"""Reusable fixed-point acceleration policies, independent of FE assembly.

Anderson uses field-normalized least squares with limited memory. Proposals
are not accepted by this class: the caller evaluates the actual fixed-point
map and rolls back rejected trials. A new history is used per physical step.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class AndersonSettings:
    enabled: bool = False
    depth: int = 4
    startIteration: int = 3
    regularization: float = 1e-8
    maxCoefficientNorm: float = 10.
    maxStepRatio: float = 5.
    safeguardGrowth: float = 1.2

    def __post_init__(self):
        if (not isinstance(self.depth, int) or self.depth < 1
                or not isinstance(self.startIteration, int) or self.startIteration < 2
                or not np.isfinite([self.regularization, self.maxCoefficientNorm,
                                    self.maxStepRatio, self.safeguardGrowth]).all()
                or self.regularization <= 0 or self.maxCoefficientNorm <= 0
                or self.maxStepRatio < 1 or self.safeguardGrowth < 1):
            raise ValueError("Invalid Anderson controls")


@dataclass(frozen=True)
class InexactLinearSettings:
    enabled: bool = False
    maximumTolerance: float = 1e-4
    forcingFactor: float = .05
    strictWithin: float = 5.

    def __post_init__(self):
        if (not np.isfinite([self.maximumTolerance, self.forcingFactor, self.strictWithin]).all()
                or not 0 < self.maximumTolerance < 1 or self.forcingFactor <= 0
                or self.strictWithin < 1):
            raise ValueError("Invalid inexact linear controls")

    def tolerance(self, previousUpdate, nonlinearTolerance, strictTolerance):
        """Heuristic forcing schedule, not a Newton residual forcing theorem."""
        if not self.enabled or previousUpdate <= self.strictWithin * nonlinearTolerance:
            return strictTolerance
        return max(strictTolerance, min(self.maximumTolerance,
                                        self.forcingFactor * previousUpdate**2))


@dataclass(frozen=True)
class TemporalPredictorSettings:
    enabled: bool = False
    maximumFactor: float = 1.
    positivityPreserving: bool = False

    def __post_init__(self):
        if not np.isfinite(self.maximumFactor) or not 0 <= self.maximumFactor <= 2:
            raise ValueError("Invalid temporal extrapolation factor")

    def predict(self, current, previous, ratio):
        return current + min(ratio, self.maximumFactor) * (current - previous)

    def positivePrediction(self,current,previous,ratio,floor):
        """Locally limit only inadmissible predictor nodes; never alter old state."""
        candidate=self.predict(current,previous,ratio)
        bad=(~np.isfinite(candidate)) | (candidate<floor)
        candidate[bad]=np.maximum(current[bad],floor)
        return candidate,bad


class FieldLayout:
    """Pack active fields in a consistent order; retain their shapes and units.

    Scaling is by each field's norm with the existing absolute RMS floors.
    The pressure field is in Pa here, not the scaled linear-system unknown.
    """
    floors = dict(velocity=1e-3, pressure=1., k=1e-8, omega=1.)

    def __init__(self, fields):
        self.names = tuple(fields)
        self.shapes = {name: fields[name].shape for name in self.names}
        self.slices = {}
        start = 0
        for name in self.names:
            end = start + fields[name].size
            self.slices[name] = slice(start, end)
            start = end

    def pack(self, fields):
        return np.concatenate([fields[name].ravel() for name in self.names])

    def unpack(self, vector):
        return {name: vector[self.slices[name]].reshape(self.shapes[name]).copy()
                for name in self.names}

    def scales(self, current, mapped):
        scales = {}
        for name, sl in self.slices.items():
            a, b = current[sl], mapped[sl]
            scales[name] = max(np.linalg.norm(a), np.linalg.norm(b),
                               np.sqrt(a.size)*self.floors[name])
        return scales

    def updates(self, current, mapped, scales):
        return {name: float(np.linalg.norm(mapped[sl]-current[sl])/scales[name])
                for name, sl in self.slices.items()}

    def normalize(self, values, scales):
        result = values.copy()
        for name, sl in self.slices.items():
            result[sl] /= scales[name]
        return result


class AndersonAccelerator:
    """Limited-memory type-II Anderson for x = F(x).

    x_A = x + beta*f - (deltaX + beta*deltaF)*gamma,
    f = F(x)-x. Solve a regularized field-weighted least squares problem
    for gamma. Bounds on coefficients and trial size avoid extreme steps.
    """

    def __init__(self, settings, layout):
        self.settings = settings
        self.layout = layout
        self.history = []

    def clear(self):
        self.history.clear()

    def propose(self, current, mapped, scales, relaxation, iteration):
        s = self.settings
        if not s.enabled:
            return None
        residual = mapped-current
        self.history.append((current.copy(), residual.copy()))
        self.history = self.history[-(s.depth+1):]
        if iteration < s.startIteration or len(self.history) < 2:
            return None
        dx = np.column_stack([b[0]-a[0] for a,b in zip(self.history,self.history[1:])])
        df = np.column_stack([b[1]-a[1] for a,b in zip(self.history,self.history[1:])])
        weighted = self.layout.normalize(df, scales)
        rhs = self.layout.normalize(residual, scales)
        # Tikhonov regularization scaled to the sampled differences.
        reg = s.regularization * max(np.linalg.norm(weighted), 1e-15)
        augmented = np.vstack((weighted, reg*np.eye(weighted.shape[1])))
        try:
            gamma = np.linalg.lstsq(augmented, np.r_[rhs, np.zeros(weighted.shape[1])],
                                    rcond=None)[0]
        except np.linalg.LinAlgError:
            self.clear()
            return None
        if np.linalg.norm(gamma) > s.maxCoefficientNorm:
            self.clear()
            return None
        plain = relaxation*residual
        step = plain - (dx+relaxation*df)@gamma
        if (not np.isfinite(step).all()
                or np.linalg.norm(self.layout.normalize(step, scales)) >
                   s.maxStepRatio*max(np.linalg.norm(self.layout.normalize(plain, scales)),1e-15)):
            self.clear()
            return None
        return current+step

