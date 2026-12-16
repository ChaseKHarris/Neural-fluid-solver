"""Measured rejected 2D fields and actual mixed volume mesh; not reference data."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh
H=Path(__file__).parent
def plot():
    fig,ax=plt.subplots(2,2,figsize=(12,7),layout='constrained')
    for j,(name,label) in enumerate([('2d_r8_z12_t8_ptc','Original 25.4 mm'),('2d_r8_z20_t8_extended','Extended 76.2 mm (different geometry)')]):
        d=np.load(H/'results'/(name+'.npz'));p=d['points']*1e3;cells=d['cells']
        tri=np.vstack([cells[:,[a,b,c]] for i in (0,1) for k in (0,1) for a,b,c in ((3*i+k,3*i+k+1,3*i+k+4),(3*i+k,3*i+k+4,3*i+k+3))])
        t=mtri.Triangulation(p[:,1],p[:,0],tri)
        for i,(val,unit) in enumerate([(d['velocity'][:,1],'Axial velocity (m/s)'),(d['temperature'],'Temperature rise (K)')]):
            a=ax[i,j];im=a.tripcolor(t,val,shading='gouraud',cmap='coolwarm');fig.colorbar(im,ax=a,label=unit)
            a.set(xlabel='Axial distance (mm)',ylabel='Radius (mm)',title=label);a.set_aspect('auto')
    fig.suptitle('Rejected thermal diagnostics: downstream backflow and outlet extension (radial scale enlarged)')
    fig.savefig(H/'outlet_diagnostics.jpg',dpi=150);plt.close(fig)
    m,_,_=steppedQuadraticMesh(.00762,.01016,.0127,.01016,.01524,.0254,nr=3,nz=4,nt=8)
    fig=plt.figure(figsize=(10,6),layout='constrained');a=fig.add_subplot(projection='3d')
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    lines=[]
    for c,n in zip(m.cells,m.widths):
        q=c[:3*n].reshape(3,n);k=n//2
        # show full 3D grid corner-edge polylines, including curved midsides
        for i in range(k):
            for j in (0,2):lines.append(m.points[q[j,[i,i+k,(i+1)%k]]]*1e3)
            lines.append(m.points[q[:,i]]*1e3)
    a.add_collection3d(Line3DCollection(lines,colors='#356a9b',linewidths=.28,alpha=.35))
    a.auto_scale_xyz(*((m.points*1e3).T));a.set_box_aspect((25.4,25.4,25.4));a.set(xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='Actual 3D pilot mesh: 3,288 nodes; 368 hex24 + 128 wedge18')
    fig.savefig(H/'mixed_mesh.jpg',dpi=150);plt.close(fig)
if __name__=='__main__':plot()
