"""Independent screw-invariant fully developed check, NOT developing half-pitch truth."""
import json
from pathlib import Path
import numpy as np
from numericalResearch.meshing.normalContourSection import normalContourSection
from numericalResearch.meshing.quadraticBasis import q8Basis,derivative
from numericalResearch.solvers.quadraticHelical import solveQuadraticHelical
H=Path(__file__).resolve().parent
def run(pin,initial=None,levels=((24,5,4,3),(48,7,6,4),(96,9,10,6),(192,12,16,8)),output=H/'helical_diagnostic.json'):
    rows=[]
    for n,l,c,d in levels:
        s=normalContourSection(pin,.00561,sectors=n,layers=l,coreRows=c,ductLayers=d)
        r,f=solveQuadraticHelical(s,.0508,.0254,.8,5000,initial=initial,tol=2e-4,maxIter=60,robust=True)
        edges={tuple(sorted(e[:2])) for e in s['edges'][s['tags']=='pin']}
        g=[];w=[];T=[]
        for cell in s['quads'][:n]:
            if tuple(sorted(cell[[0,3]])) not in edges:continue
            X=s['points'][cell]
            for a,ww in zip(*np.polynomial.legendre.leggauss(5)):
                N=q8Basis(-1,a);D=derivative(q8Basis,-1,a);J=X.T@D;p=N@X;dy=f['temperature'][cell]@D@np.linalg.inv(J)
                g.append(-dy@p/np.linalg.norm(p));w.append(ww*np.linalg.norm(J[:,1]));T.append(N@f['temperature'][cell])
        g,w,T=map(np.asarray,(g,w,T));target=5000/.6
        r.update(sectors=n,layers=l,gradientRelativeL2=float(np.sqrt(np.average((g-target)**2,weights=w))/target),wallPeakRise=float(T.max()-293.15))
        rows.append(r);Path(output).write_text(json.dumps(rows,indent=2));print(r,flush=True)
        np.savez_compressed(H/f'helical_{n}_fields.npz',**f,quads=s['quads'],edges=s['edges'],tags=s['tags'])
        if r['converged']:initial=f
if __name__=='__main__':
    from numericalResearch.geometry.components import Pin,Wire
    run(Pin('pin',(0.,0.),.00762,Wire('wire',.0015,.0508,overlap=.0001,junctionFill=.7)))
