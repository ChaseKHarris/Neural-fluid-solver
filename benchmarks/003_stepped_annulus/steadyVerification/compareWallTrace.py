"""Direct full heated-wall traces from completed archived NPZ data."""
import argparse,json
from pathlib import Path
import numpy as np
from numericalResearch.diagnostics.annulusFieldComparison import AnnulusField
from numericalResearch.diagnostics.annulusWallComparison import AxisymmetricWallField,compareHeatedWalls
p=argparse.ArgumentParser();p.add_argument('candidate');p.add_argument('other');p.add_argument('--out',required=True);p.add_argument('--axisymmetric',action='store_true');args=p.parse_args()
with np.load(args.candidate) as a,np.load(args.other) as b:
    A=AnnulusField(a);B=AxisymmetricWallField(b) if args.axisymmetric else AnnulusField(b)
    res={}
    for order in (3,4):
        res[f'candidate-q{order}']=compareHeatedWalls(A,B,order=order)
        if not args.axisymmetric:res[f'other-q{order}']=compareHeatedWalls(B,A,order=order)
Path(args.out).write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
