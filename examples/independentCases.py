"""Independent array-processing example; run from a terminal after installation."""
import numpy as np
from numericalResearch.diagnostics import mapIndependent, timeCalls

def vectorNorm(values):
    """Euclidean norm [U] of a one-dimensional numeric vector [U]."""
    return float(np.linalg.norm(values))

def main():
    rng = np.random.default_rng(2)
    jobs = [rng.normal(size=10_000) for _ in range(8)]
    serial = mapIndependent(vectorNorm, jobs, workers=1, nativeThreads=1)
    parallel = mapIndependent(vectorNorm, jobs, workers=2, nativeThreads=1)
    np.testing.assert_allclose(serial,parallel)
    for workers in (1,2):
        timing=timeCalls(lambda:mapIndependent(vectorNorm,jobs,workers=workers),
                         warmups=0,repeats=2)
        print(f"{workers} process(es): {timing.medianSeconds:.3f} s, including startup/serialization")
    print("Serial and parallel results agree.")

if __name__ == "__main__":
    main()
