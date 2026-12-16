"""Measure and plot actual quadratic node-plane geometry before CFD."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
from numericalResearch.meshing.normalContourSection import normalContourSection
from numericalResearch.meshing.quadraticBasis import auditQ8,certifyQ8,edgeCurve
H=Path(__file__).resolve().parent
def run(pin=None):
    if pin is None:
        from numericalResearch.geometry.components import Pin,Wire
        pin=Pin("pin",(0.,0.),.00762,Wire("wire",.0015,.0508,overlap=.0001,junctionFill=.7))
    rows=[];fig,axs=plt.subplots(2,4,figsize=(18,8),layout='constrained')
    for i,(n,l,c,d) in enumerate([(24,5,4,3),(48,7,6,4),(96,9,10,6),(192,12,16,8)]):
        s=normalContourSection(pin,.00561,sectors=n,layers=l,coreRows=c,ductLayers=d);p=s['points'];q=s['quads'];a=auditQ8(p,q)['scaled'];cert=certifyQ8(p,q)
        walls=a.reshape(-1,n);ratio=np.linalg.norm(p[q[:,1]]-p[q[:,0]],axis=1)/np.linalg.norm(p[q[:,3]]-p[q[:,0]],axis=1);ratio=np.maximum(ratio,1/ratio)
        row=dict(sectors=n,innerLayers=l,coreRows=c,ductLayers=d,sectionNodes=len(p),sectionCells=len(q),firstInner_um=s['distances'][1]*1e6,firstDuct_um=s['ductDistances'][1]*1e6,minimumSJ=a.min(),innerMinimumSJ=walls[:l].min(),ductMinimumSJ=walls[-d:].min(),coreMinimumSJ=walls[l:l+c].min(),p01SJ=np.quantile(a,.01),minimumCertifiedJacobian=cert.min(),maxCornerAspectRatio=ratio.max())
        rows.append(row);print(row)
        polys=[edgeCurve(p,np.array([[cell[j],cell[(j+1)%4],cell[j+4]] for j in range(4)]),10).reshape(-1,2)*1000 for cell in q]
        for j,ax in enumerate(axs[:,i]):
            coll=PolyCollection(polys,array=a,cmap='viridis',clim=(0,1),edgecolor='#202b35',linewidth=.2);ax.add_collection(coll);ax.autoscale();ax.set_aspect('equal');ax.set_title(f'{n} sectors / {l} inner layers • min SJ {a.min():.3f}');ax.set(xlabel='x (mm)',ylabel='y (mm)')
            if j:ax.set(xlim=(3.55,5.65),ylim=(-1.3,1.3))
    fig.colorbar(coll,ax=axs,label='Scaled Jacobian');fig.savefig(H/'normal_contour_mesh.png',dpi=160)
    (H/'mesh_results.json').write_text(json.dumps(rows,indent=2,default=float))
if __name__=='__main__':run()
