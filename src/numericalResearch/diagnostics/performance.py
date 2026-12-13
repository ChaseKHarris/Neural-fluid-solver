"""Timing, numerical array storage and independent batch execution."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from statistics import median
from time import perf_counter
import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

@dataclass(frozen=True)
class TimingResult:
    """Wall-clock seconds for repeated calls; warmups excluded."""
    samplesSeconds: tuple
    medianSeconds: float
    minimumSeconds: float

def timeCalls(function, *, warmups=1, repeats=3, nativeThreads=1):
    """Time a zero-argument callable [s], including whatever work it performs.
    No correctness test is implicit. Warmups and repeats are call counts [1].
    nativeThreads limits supported native threadpools for this process; do not
    concurrently invoke this helper in multiple threads.
    """
    if warmups < 0 or repeats < 1 or nativeThreads < 1:
        raise ValueError("Invalid timing configuration")
    samples = []
    with threadpool_limits(limits=nativeThreads):
        for _ in range(warmups):
            function()
        for _ in range(repeats):
            start = perf_counter()
            function()
            samples.append(perf_counter()-start)
    return TimingResult(tuple(samples), float(median(samples)), float(min(samples)))

def arrayStorageBytes(array):
    """Count numerical array buffers [bytes] for ndarray, CSR or CSC.
    Excludes temporary storage, object overhead, allocator/RSS and sharing.
    Views may double-count shared backing storage when summed.
    """
    if isinstance(array, np.ndarray):
        return int(array.nbytes)
    if sparse.issparse(array) and array.format in ("csr","csc"):
        return int(array.data.nbytes + array.indices.nbytes + array.indptr.nbytes)
    raise TypeError("Supply a NumPy array or an explicit CSR/CSC matrix")

def _runTask(task):
    function, value, nativeThreads = task
    with threadpool_limits(limits=nativeThreads):
        return function(value)

def mapIndependent(function, items, *, workers=1, nativeThreads=1):
    """Evaluate independent picklable jobs in input order.
    workers and nativeThreads are counts [1]. With workers > 1, use a spawn
    process pool; function must be importable, and scripts need a main guard.
    Inputs/results are serialized; memory and communication may dominate.
    This is independent case parallelism, not a distributed numerical solver.
    """
    if workers < 1 or nativeThreads < 1:
        raise ValueError("Invalid worker configuration")
    tasks = [(function,item,nativeThreads) for item in items]
    if workers == 1:
        return [_runTask(task) for task in tasks]
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("spawn")) as pool:
        return list(pool.map(_runTask,tasks))
