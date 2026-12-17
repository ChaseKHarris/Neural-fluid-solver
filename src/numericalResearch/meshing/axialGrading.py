"""Sweep stations and axial surface partitioning for discontinuous wall data."""
import numpy as np


def gradedStations(length, pitch, intervals, order, breaks=(), *, inletRefinements=0):
    """Preserve nominal phase spacing; grade at inlet and both sides of breaks.

    intervals counts field-plane gaps per pitch, not elements. Each break
    must be an element boundary; P2 midside nodes are added by the sweep.
    """
    n = round(length / pitch * intervals / order)
    if n < 1 or not np.isclose(n * pitch * order / intervals, length):
        raise ValueError("Length must be an integer number of nominal elements")
    base = np.linspace(0., length, n + 1)
    frac = np.array([1/64, 1/16, 1/4])
    extra = list(base[1] * frac)
    for b in breaks:
        j = int(np.argmin(abs(base - b)))
        if not 0 < j < n or not np.isclose(b, base[j], rtol=0, atol=1e-12):
            raise ValueError("Break must be an interior element boundary")
        base[j] = b
        extra.extend(b - (b - base[j-1]) * frac)
        extra.extend(b + (base[j+1] - b) * frac)
    stations = np.sort(np.r_[base, extra])
    if inletRefinements < 0:
        raise ValueError("Inlet refinement count cannot be negative")
    if inletRefinements:
        new = stations[1] / 2.**np.arange(1, inletRefinements + 1)
        stations = np.sort(np.r_[stations, new])
    return stations


def partitionAxialFacets(points, facets, station):
    """Return upstream and downstream facets without dividing any face."""
    z = points[facets, 2]
    before = np.max(z, axis=1) <= station + 1e-12
    after = np.min(z, axis=1) >= station - 1e-12
    if not np.all(before ^ after):
        raise ValueError("Axial partition must coincide with element faces")
    if not before.any() or not after.any():
        raise ValueError("Empty axial surface partition")
    return facets[before], facets[after]
