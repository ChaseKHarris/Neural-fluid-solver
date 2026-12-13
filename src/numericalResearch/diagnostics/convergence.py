"""Generic error and refinement metrics on already aligned numerical data."""
import numpy as np

def relativeError(values, reference):
    """Relative Euclidean discrepancy [1] for equal-shaped arrays [U].
    Inputs must use the same grid, sampling times, ordering and units.
    Raises for a zero reference rather than reporting a misleading percentage.
    """
    a, b = np.asarray(values, dtype=float), np.asarray(reference, dtype=float)
    if a.shape != b.shape or a.size == 0 or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Expected matching nonempty finite arrays")
    norm = np.linalg.norm(b.ravel())
    if norm == 0:
        raise ValueError("Zero reference: use absolute error instead")
    return float(np.linalg.norm((a-b).ravel())/norm)

def observedOrder(coarseError, fineError, refinementRatio):
    """Estimate order [1] from positive errors in the same units and hCoarse/hFine [1] > 1."""
    values = (coarseError, fineError, refinementRatio)
    if not all(np.isfinite(v) for v in values) or coarseError <= 0 or fineError <= 0 or refinementRatio <= 1:
        raise ValueError("Require positive finite errors and refinementRatio > 1")
    return float(np.log(coarseError/fineError)/np.log(refinementRatio))
