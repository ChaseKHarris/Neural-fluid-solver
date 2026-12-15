"""Explicit later steady solve: half-pitch three-pin triangular lattice cooling reference. Edit controls here; no CLI."""
from numericalResearch.execution import ExecutionSettings
EXECUTION=ExecutionSettings.macOS(assemblyThreads=4,blasThreads=4)
if __name__=="__main__": EXECUTION.configureEnvironment()

from pathlib import Path
from numericalResearch.verification.coolingCase import CoolingCase
from numericalResearch.verification.coolingStudy import ReferenceSettings,run

CASE=CoolingCase(addresses=((1,1),(2,1),(2,2)))
SETTINGS=ReferenceSettings(runTransient=False)
OUTPUT=Path(__file__).resolve().parent/"steadyTargetedResults"

if __name__=="__main__":
    run(CASE,OUTPUT,SETTINGS,EXECUTION)
