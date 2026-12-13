"""Independent numerical error, timing and storage diagnostics."""
from .convergence import relativeError, observedOrder
from .performance import TimingResult, ProfileResult, arrayStorageBytes, mapIndependent, timeCalls, profileCall
