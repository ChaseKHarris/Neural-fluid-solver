"""Field slices and wall profiles for measured long-outlet comparison."""
import json,argparse
from pathlib import Path
import numpy as np
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

def triangles(grid):
    """Subdivide each Q2 3x3 nodal lattice for plotting, not solving."""
    return np.vstack([grid[:,[i,j,k]] for a in (0,1) for b in (0,1) for i,j,k in ((3*a+b,3*a+b+1,3*a+b+4),(3*a+b,3*a+b+4,3*a+b+3))])

def plot(two,three,output):
    two=np.load(two);r=json.loads(Path(three).with_suffix('.json').read_text());three=np.load(three)
    m,_,_=steppedQuadraticMesh(.00762,.01016,.0127,.01016,.01524,.0762,nr=r['nr'],nz=r['nz'],nt=r['nt'],stretch=r['stretch'],radialStretch=r.get('radialStretch'),axialStretch=r.get('axialStretch'),downstreamSplit=r.get('downstreamSplit'),cornerLayers=r.get('cornerLayers',0),cornerRatio=r.get('cornerRatio',.25),sector=True)
    assert np.allclose(m.points,three['points'])
    # Cyclic start faces are radial×axial Q2 lattices; order each face by r,z.
    faces=m.surface('cyclicStart').facets
    grid=np.array([f[np.lexsort((m.points[f,2],m.points[f,0]))] for f in faces])
    t2=mtri.Triangulation(two['points'][:,1]*1e3,two['points'][:,0]*1e3,triangles(two['cells']))
    used=np.unique(grid);inv=np.full(m.nodeCount,-1,int);inv[used]=np.arange(len(used));t3=mtri.Triangulation(m.points[used,2]*1e3,m.points[used,0]*1e3,inv[triangles(grid)])
    fig,axs=plt.subplots(2,2,figsize=(11,6),layout='constrained')
    for i,(a,b,label) in enumerate([(two['velocity'][:,1],three['velocity'][used,2],'Axial velocity (m/s)'),(two['temperature'],three['temperature'][used],'Temperature rise (K)')]):
        lo=min(a.min(),b.min());hi=max(a.max(),b.max())
        for j,(t,v) in enumerate(((t2,a),(t3,b))):
            ax=axs[i,j];im=ax.tripcolor(t,v,shading='gouraud',cmap='coolwarm',vmin=lo,vmax=hi)
            ax.set(title=('Independent 2D' if j==0 else '3D cyclic meridional slice'),xlabel='Axial position (mm)',ylabel='Radius (mm)')
        fig.colorbar(im,ax=axs[i,:],label=label)
    fig.suptitle('Measured long-outlet fields — diagnostic until both meshes qualify')
    fig.savefig(output,dpi=150);plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(11,6),layout='constrained')
    for j,(t,title) in enumerate(((t2,'Independent 2D'),(t3,'3D cyclic meridional slice'))):
        for i,(xlim,ylim) in enumerate((((0,76.2),(7.62,12.7)),((14.95,15.53),(9.9,10.42)))):
            ax=axs[i,j];ax.triplot(t,color='#25466a',lw=.24,alpha=.65)
            ax.set(xlim=xlim,ylim=ylim,xlabel='Axial position (mm)',ylabel='Radius (mm)',title=title+(' — downstream corner detail' if i else ' — full length'))
    fig.suptitle('Verified mesh partitions and wall-normal / axial grading (Q2 plotting subdivisions)')
    fig.savefig(Path(output).with_name('long_mesh_grading.jpg'),dpi=160);plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('two');p.add_argument('three');p.add_argument('output');a=p.parse_args();plot(a.two,a.three,a.output)
