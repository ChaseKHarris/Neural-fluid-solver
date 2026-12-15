"""Run direct axial field reduction against a retained measured L0 archive."""
from pathlib import Path
from time import perf_counter
import json
import numpy as np
from numericalResearch.reduction.axialFieldReduction import AxialFieldReduction

def compare(source: Path,output: Path):
    with np.load(source,allow_pickle=False) as a:p=a["points"];c=a["cells"]
    f=AxialFieldReduction(p,c,1);start=perf_counter();local=f.localOperators();seconds=perf_counter()-start
    rows=[]
    for factor in (1,2,4):
        x=AxialFieldReduction(p,c,factor);r,M,K=x.benchmark(local);r["fineLocalOperatorSeconds"]=seconds
        if factor==1:KF=K
        else:
            P=x.prolongation();D=K-P.T@KF@P
            r["galerkinRelativeError"]=float(np.linalg.norm(D.data)/np.linalg.norm(K.data))
        rows.append(r);print(r,flush=True)
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(rows,indent=2))
    return rows
