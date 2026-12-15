"""Resume the prior CPU run from its accepted checkpoint prefix."""
from numericalResearch.execution import ExecutionSettings
EXECUTION=ExecutionSettings.macOS(assemblyThreads=4,blasThreads=4)
if __name__=="__main__":
    EXECUTION.configureEnvironment()

from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"localCPUTransientResults"
OUTPUT=HERE/"localConservativeRecoveryTransientResults"
LOCAL=runpy.run_path(str(HERE/"runLocalTransient.py"))

if __name__=="__main__":
    LOCAL["run"](output=OUTPUT,execution=EXECUTION,recoverySource=SOURCE)
