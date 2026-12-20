"""Diagnostic comparison of actual full-volume quadratic pilot fields; not a qualification gate."""
import json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from numericalResearch.diagnostics.steppedComparison import compareSteppedFields
H=Path(__file__).parent/'results'
ref,tag=sys.argv[1:];path,=H.glob('*_'+tag+'.json')
r=json.loads(path.read_text())
if r.get('sector') or 'error' in r or r.get('status')!='solved':raise ValueError('Expected a solved complete 360-degree mesh')
with np.load(ref) as two,np.load(path.with_suffix('.npz')) as three:
    result=compareSteppedFields(two,three,a=.00762,c=.01016,b=.0127,z0=.01016,z1=.01524,L=.0762,nr=r['nr'],nz=r['nz'],nt=r['nt'],stretch=r['stretch'],radialStretch=r['radialStretch'],axialStretch=r['axialStretch'],downstreamSplit=r['downstreamSplit'],cornerLayers=r['cornerLayers'],cornerRatio=r['cornerRatio'],sector=False,collarAxialExtra=r.get('collarAxialExtra',0),collarFromInlet=r.get('collarFromInlet',0),midOutletFromInlet=r.get('midOutletFromInlet',0),shoulderOutletFromInlet=r.get('shoulderOutletFromInlet',0),outerRadialBias=r.get('outerRadialBias',0.),inletShoulderShift=r.get('inletShoulderShift',0),inletShoulderWindow=r.get('inletShoulderWindow',.00216),coldPocketRadius=r.get('coldPocketRadius'),downstreamCornerRatio=r.get('downstreamCornerRatio'),radialCornerRatio=r.get('radialCornerRatio'),coldPocketZ=r.get('coldPocketZ'),secondPocketRadial=r.get('secondPocketRadial',False),radialRefineAt=r.get('radialRefineAt'),cornerTipRatio=r.get('cornerTipRatio'))
    print('FULL_DOMAIN_COMPARISON',result,flush=True)
    (H/(path.stem+'_comparison.json')).write_text(json.dumps(result,indent=2))
    p=three['points']*1000;cells=three['cells'];width=three['widths']
    fig=plt.figure(figsize=(10,6),layout='constrained');ax=fig.add_subplot(projection='3d')
    # Deterministic display subsampling only; actual fields and mesh are untouched.
    lines=[]
    for i in np.linspace(0,len(cells)-1,min(3500,len(cells)),dtype=int):
        n=width[i];c=cells[i,:3*n].reshape(3,n);k=n//2
        for j in range(k):
            for l in (0,2):lines.append(p[c[l,[j,j+k,(j+1)%k]]])
            lines.append(p[c[:,j]])
    ax.add_collection3d(Line3DCollection(lines,colors='#356a9b',linewidths=.19,alpha=.25))
    ax.auto_scale_xyz(*p.T);ax.set_box_aspect((25.4,25.4,76.2));ax.set(xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title=f'Full 360° quadratic pilot, {r["nodes"]:,} nodes (display subsampled)')
    fig.savefig(H/(path.stem+'_mesh.png'),dpi=150);plt.close(fig)
    rr=np.linalg.norm(p[:,:2],axis=1);theta=np.arctan2(p[:,1],p[:,0]);mask=np.abs(theta)<1e-8
    fig,ax=plt.subplots(2,1,figsize=(10,5),layout='constrained')
    for a,val,label in [(ax[0],three['velocity'][:,2],'Axial velocity (m/s)'),(ax[1],three['temperature'],'Temperature rise (K)')]:
        im=a.scatter(p[mask,2],rr[mask],c=np.asarray(val[mask],dtype=float),s=2,cmap='viridis');fig.colorbar(im,ax=a,label=label);a.set(xlabel='Axial distance (mm)',ylabel='Radius (mm)',title=label+' — physical 0° slice')
    fig.suptitle(f'Full-domain diagnostic, physical gate: {r["physicalPassed"]}');fig.savefig(H/(path.stem+'_fields.png'),dpi=150);plt.close(fig)
