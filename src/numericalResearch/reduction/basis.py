"""General real-valued snapshot compression; no predictive dynamics."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class SnapshotBasis:
    """Mean [U], orthonormal feature-by-rank basis [1], singular values [U].
    All input features must share compatible units U or be scaled externally.
    """
    mean: np.ndarray
    basis: np.ndarray
    singularValues: np.ndarray

    @property
    def rank(self):
        """Retained coordinate count [1]."""
        return self.basis.shape[1]

    @property
    def retainedEnergyFraction(self):
        """Fraction of centered training squared norm retained [1].
        For an identically zero centered training set, return 1.
        Not a physical energy or a held-out accuracy claim.
        """
        total = np.sum(self.singularValues**2)
        return float(np.sum(self.singularValues[:self.rank]**2)/total) if total else 1.0

    def encode(self, snapshots):
        """Project array (..., feature) [U] into coordinates (..., rank) [U]."""
        data = np.asarray(snapshots, dtype=float)
        if data.ndim < 1 or data.shape[-1] != len(self.mean) or not np.isfinite(data).all():
            raise ValueError("Invalid snapshot shape or values")
        return (data-self.mean) @ self.basis

    def decode(self, coordinates):
        """Reconstruct array (..., feature) [U] from coordinates (..., rank) [U]."""
        coords = np.asarray(coordinates, dtype=float)
        if coords.ndim < 1 or coords.shape[-1] != self.rank or not np.isfinite(coords).all():
            raise ValueError("Invalid coordinates")
        return coords @ self.basis.T + self.mean

    def reconstruct(self, snapshots):
        """Return orthogonal reconstruction [U], not a future-state prediction."""
        return self.decode(self.encode(snapshots))

def fitBasis(snapshots, *, rank=None, energyFraction=None, center=True):
    """Fit thin SVD/POD on real training snapshots (sample, feature) [U].
    Choose exactly one rank [1] or retained squared singular-value fraction [1].
    center=True fits affine POD; False fits an uncentered truncated SVD.
    Returns SnapshotBasis; training energy is not held-out error.
    Uses dense SVD; estimate memory before applying to very large data.
    """
    if np.iscomplexobj(snapshots):
        raise ValueError("Only real snapshots are supported")
    data = np.asarray(snapshots, dtype=float)
    if data.ndim != 2 or min(data.shape) < 1 or not np.isfinite(data).all():
        raise ValueError("Expected finite, nonempty 2D snapshots")
    if (rank is None) == (energyFraction is None):
        raise ValueError("Specify exactly one of rank or energyFraction")
    mean = data.mean(axis=0) if center else np.zeros(data.shape[1])
    _, singular, vh = np.linalg.svd(data-mean, full_matrices=False)
    if energyFraction is not None:
        if not np.isfinite(energyFraction) or not 0 < energyFraction <= 1:
            raise ValueError("energyFraction must be in (0,1]")
        energy = singular**2
        cumulative = np.cumsum(energy)
        rank = min(len(singular), int(np.searchsorted(cumulative, energyFraction*cumulative[-1]))+1) if cumulative[-1] else 1
    if not isinstance(rank, (int, np.integer)) or isinstance(rank, bool) or not 1 <= rank <= len(singular):
        raise ValueError("Invalid rank")
    arrays = [np.array(mean,copy=True), np.array(vh[:rank].T,copy=True), np.array(singular,copy=True)]
    for a in arrays:
        a.setflags(write=False)
    return SnapshotBasis(*arrays)
