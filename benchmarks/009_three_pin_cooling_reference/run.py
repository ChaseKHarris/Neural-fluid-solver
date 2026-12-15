"""Mesh-only targeted refinement for three pins. No CFD solve."""
from pathlib import Path
from numericalResearch.verification.coolingCase import CoolingCase
from numericalResearch.verification.targetMeshStudy import runMeshStudy

CASE=CoolingCase(addresses=((1,1),(2,1),(2,2)))
OUTPUT=Path(__file__).resolve().parent/"targetedMeshResults"

if __name__=="__main__":
    runMeshStudy(CASE,OUTPUT)
