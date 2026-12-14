"""Run the single-pin helical 2D3C mesh-convergence comparison.

Edit the constants below and run directly with Python (no CLI). The measured
reference section is checked into the benchmark; no 3D solve is required.
"""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from numericalResearch.solvers.helical import HelicalSection, solveHelical

HERE=Path(__file__).resolve().parent
LEVELS={"laminar":4,"prescribed_sst":3,"k_omega_sst":3}
TOLERANCE=2e-4
MAX_ITERATIONS=260
PITCH=.0508
MEAN_SPEED=.8
PIN_HEAT_FLUX=50_000.
OUTPUT=HERE/"helicalResults"


def referenceSection():
    d=json.loads((HERE/"referenceSection.json").read_text())
    return HelicalSection(d["points"],d["cells"],d["edges"],d["tags"])


def plots(section,fields,row,path):
    fig,ax=plt.subplots(figsize=(5,5))
    ax.triplot(section.points[:,0]*1000,section.points[:,1]*1000,section.cells,lw=.35)
    ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)",title=f'{row["triangles"]:,} triangles; min quality {row["minQuality"]:.4f}')
    fig.tight_layout();fig.savefig(path/"mesh.png",dpi=180);plt.close(fig)
    p=fields["velocityPoints"]*1000;t=mtri.Triangulation(p[:,0],p[:,1],fields["thermalCells"])
    fig,axes=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for ax,f,label in zip(axes,[fields["velocity"][:,2],np.linalg.norm(fields["velocity"][:,:2],axis=1),fields["temperature"]-273.15],["Axial velocity (m/s)","Crossflow (m/s)","Developed outlet temperature (°C)"]):
        im=ax.tripcolor(t,f,shading="gouraud");ax.set(aspect="equal",xlabel="x (mm)",ylabel="y (mm)");fig.colorbar(im,ax=ax,label=label,shrink=.7)
    fig.suptitle(row["case"]);fig.savefig(path/"fields.png",dpi=180);plt.close(fig)


def run():
    OUTPUT.mkdir(parents=True,exist_ok=True);rows=[]
    for case,count in LEVELS.items():
        section=referenceSection();initial=None
        for level in range(count):
            row,fields=solveHelical(section,pitch=PITCH,meanSpeed=MEAN_SPEED,heatFlux=PIN_HEAT_FLUX,case=case,tol=TOLERANCE,maxIter=MAX_ITERATIONS,initial=initial)
            row["level"]=level
            row["accepted"]=bool(row["converged"] and row["fluxRelativeError"]<1e-8 and row["thermalAlgebraicResidual"]<1e-8 and row["thermalCompatibility"]<1e-8)
            print("HELICAL_RESULT",json.dumps(row),flush=True)
            path=OUTPUT/case/f"level{level}";path.mkdir(parents=True,exist_ok=True)
            (path/"summary.json").write_text(json.dumps(row,indent=2)+"\n");np.savez_compressed(path/"fields.npz",**fields)
            plots(section,fields,row,path);rows.append(row)
            if not row["accepted"]:break
            initial=fields;section=section.refine()
    (OUTPUT/"comparison.json").write_text(json.dumps(rows,indent=2)+"\n")
    return rows


if __name__=="__main__":run()
