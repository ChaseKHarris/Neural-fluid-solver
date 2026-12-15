"""Transient reference on a previously qualified steady mesh; edit settings here."""
from numericalResearch.execution import ExecutionSettings
EXECUTION=ExecutionSettings.macOS(assemblyThreads=4,blasThreads=4)
if __name__=="__main__":EXECUTION.configureEnvironment()

from pathlib import Path
from numericalResearch.verification.coolingCase import CoolingCase
from numericalResearch.verification.coolingStudy import ReferenceSettings,runTransientReference

HERE=Path(__file__).resolve().parent
CASE=CoolingCase(addresses=((1,1),(2,1),(2,2)))
SETTINGS=ReferenceSettings(initializeFromSteady=True,strouhal=.2,samplesPerShedding=50)
STEADY=HERE/"steadyHighHeatResults"
OUTPUT=HERE/"transientHighHeatResults"

if __name__=="__main__":
    runTransientReference(CASE,STEADY,OUTPUT,SETTINGS,EXECUTION)
