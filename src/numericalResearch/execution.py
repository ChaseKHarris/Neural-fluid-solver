"""CPU resource configuration. No numerical imports at module import time.

A script configures the process before importing NumPy/SciPy, then activates
the settings for a run. MPI and accelerator-device execution are not yet
implemented; scheduler launches must use a single rank.
"""
from dataclasses import dataclass, asdict
from contextlib import contextmanager
import os
import platform
import subprocess
import sys


@dataclass(frozen=True)
class ExecutionSettings:
    """Single-process execution, with independent assembly and BLAS limits."""
    assemblyBackend: str = "numpy"
    assemblyThreads: int = 1
    blasThreads: int = 1

    def __post_init__(self):
        if self.assemblyBackend not in ("numpy", "csr", "numba"):
            raise ValueError("Expected numpy, csr or numba CPU assembly")
        if any(type(n) is not int or n<1 for n in (self.assemblyThreads,self.blasThreads)):
            raise ValueError("Thread counts must be positive integers")
        if self.assemblyBackend!="numba" and self.assemblyThreads!=1:
            raise ValueError("Only the numba assembly backend supports assembly threads")

    @classmethod
    def macOS(cls, *, assemblyThreads=4, blasThreads=4):
        return cls("numba",assemblyThreads,blasThreads)

    @classmethod
    def sharedMemory(cls, *, assemblyThreads, blasThreads=1):
        return cls("numba",assemblyThreads,blasThreads)

    def configureEnvironment(self):
        """Set startup thread environment before numerical-library imports.

        Explicit settings take precedence over inherited thread limits.
        VECLIB limits are startup controls, not a runtime guarantee.
        """
        if "numpy" in sys.modules or "scipy" in sys.modules:
            raise RuntimeError("Configure the execution environment before importing NumPy/SciPy")
        self.validateAllocation()
        for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS",
                     "BLIS_NUM_THREADS","OMP_NUM_THREADS"):
            os.environ[name]=str(self.blasThreads)

    @staticmethod
    def validateAllocation():
        for name in ("OMPI_COMM_WORLD_SIZE","PMI_SIZE","PMIX_SIZE","SLURM_NTASKS","MV2_COMM_WORLD_SIZE"):
            if int(os.environ.get(name,"1"))>1:
                raise RuntimeError("Distributed MPI execution is not implemented; request one rank")
        if os.environ.get("SLURM_CPUS_PER_TASK"):
            return int(os.environ["SLURM_CPUS_PER_TASK"])
        if hasattr(os,"sched_getaffinity"):
            return len(os.sched_getaffinity(0))
        return os.cpu_count() or 1

    @contextmanager
    def activate(self):
        """Limit supported BLAS pools and Numba threads for a sequential run.

        Process-global controls: do not concurrently activate different
        configurations in the same process.
        """
        allocation=self.validateAllocation()
        if max(self.assemblyThreads,self.blasThreads)>allocation:
            raise ValueError(f"Requested threads exceed available allocation ({allocation})")
        from threadpoolctl import threadpool_limits
        if self.assemblyBackend=="numba":
            try:
                import numba
            except ImportError as exc:
                raise ImportError("Install the compiled extra: pip install -e '.[compiled]'") from exc
            old=numba.get_num_threads()
            if self.assemblyThreads>numba.config.NUMBA_NUM_THREADS:
                raise ValueError("Requested assembly threads exceed Numba's startup thread pool")
            numba.set_num_threads(self.assemblyThreads)
            try:
                with threadpool_limits(limits=self.blasThreads,user_api="blas"):
                    yield self
            finally:
                numba.set_num_threads(old)
        else:
            with threadpool_limits(limits=self.blasThreads,user_api="blas"):
                yield self

    def diagnostics(self):
        from threadpoolctl import threadpool_info
        import numpy as np
        import scipy
        report=dict(settings=asdict(self),system=platform.system(),machine=platform.machine(),
                    processor=platform.processor(),logicalCPUs=os.cpu_count(),
                    allocatedCPUs=self.validateAllocation(),python=platform.python_version(),
                    numpy=np.__version__,scipy=scipy.__version__,blasPools=threadpool_info(),
                    threadEnvironment={k:os.environ.get(k) for k in
                      ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS",
                       "OMP_NUM_THREADS","NUMBA_NUM_THREADS")})
        if platform.system() in ("Darwin","Linux"):
            import resource
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            report["peakResidentBytes"]=int(peak if platform.system()=="Darwin" else peak*1024)
        if platform.system()=="Darwin":
            for key,name in (("chip","machdep.cpu.brand_string"),("physicalCPUs","hw.physicalcpu"),
                             ("performanceCPUs","hw.perflevel0.physicalcpu"),("memoryBytes","hw.memsize")):
                p=subprocess.run(["sysctl","-n",name],capture_output=True,text=True)
                if p.returncode==0:
                    v=p.stdout.strip()
                    report[key]=int(v) if v.isdigit() else v
        if self.assemblyBackend=="numba":
            import numba
            report.update(numba=numba.__version__,activeAssemblyThreads=numba.get_num_threads(),
                          numbaThreadingLayer=numba.threading_layer())
        return report
