"""Plots actual saved qualified meshes/fields, not reconstructed solver data."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.tri import Triangulation
from matplotlib.colors import Normalize

def meridional(path,dim):
    with np.load(path) as d:
        p=d['points']; cells=d['cells']
        if dim==2:
            q=p[:,[1,0]]*1000
            face=cells
            vals=[d['velocity'][:,1],d['temperature'],d['pressure']]
        else:
            # Actual complete radial-axial Q2 face at physical azimuth zero.
            ok=(abs(p[:,1])<1e-12)&(p[:,0]>0)
            valid=cells>=0
            mask=valid&ok[cells.clip(min=0)]
            idx=np.flatnonzero(mask.sum(1)==9)
            face=cells[idx][mask[idx]].reshape(-1,9)
            face=np.unique(np.sort(face,axis=1),axis=0)
            # Sort into radial rows, axial columns.
            pos=p[face]
            order=np.lexsort((pos[:,:,2],pos[:,:,0]),axis=1)
            face=np.take_along_axis(face,order,axis=1)
            ids,inv=np.unique(face,return_inverse=True)
            face=inv.reshape(-1,9); q=p[ids][:,[2,0]]*1000
            vals=[d['velocity'][ids,2],d['temperature'][ids],d['pressure'][ids]]
        print(dim,len(q),len(face),[float(np.min(v)) for v in vals],[float(np.max(v)) for v in vals])
    # Every original quadratic edge through midpoint, plus four triangles per two subrows.
    edges=np.array([[0,1,2],[2,5,8],[8,7,6],[6,3,0]])
    tri=np.array([[0,1,4],[0,4,3],[1,2,5],[1,5,4],[3,4,7],[3,7,6],[4,5,8],[4,8,7]])
    return q,face,vals,q[face[:,edges].reshape(-1,3)],face[:,tri].reshape(-1,3)

def axes(a,zoom=False):
    a.set_xlim((8.5,17) if zoom else (0,76.2)); a.set_ylim(7.55,12.78)
    a.set_aspect('equal'); a.set_xlabel('Axial distance (mm)'); a.set_ylabel('Radius (mm)')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('two');ap.add_argument('three');ap.add_argument('convergence');ap.add_argument('out');args=ap.parse_args()
    out=Path(args.out);out.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'font.size':10,'figure.dpi':130,'axes.spines.top':False,'axes.spines.right':False})
    data=[meridional(args.two,2),meridional(args.three,3)]
    names=['2D axisymmetric Q2/Q1','3D full 360° Q8×P2 / T6×P2']
    fig,axs=plt.subplots(2,2,figsize=(13,5.8),layout='constrained',gridspec_kw={'height_ratios':[1,2]})
    for j,(q,f,v,e,t) in enumerate(data):
        for i in range(2):
            a=axs[i,j];a.add_collection(LineCollection(e,colors='#24577c',linewidths=.18 if i==0 else .28,alpha=.8));axes(a,i==1)
            a.set_title(names[j] + (' — step detail' if i else ' — full length'))
    fig.savefig(out/'selected_meridional_meshes.png',dpi=180);plt.close(fig)
    with np.load(args.three) as d:
        p=d['sectionPoints']*1000;quad=d['quads'];tri=d['tri']
        # Curved boundaries represented through actual midpoint nodes.
        eq=np.array([[0,4,1],[1,5,2],[2,6,3],[3,7,0]])
        et=np.array([[0,3,1],[1,4,2],[2,5,0]])
        fig,ax=plt.subplots(figsize=(6,6),layout='constrained')
        ax.add_collection(LineCollection(np.concatenate([p[quad[:,eq].reshape(-1,3)],p[tri[:,et].reshape(-1,3)]]),colors='#24577c',linewidths=.3));ax.autoscale()
        ax.set_aspect('equal');ax.set(xlabel='x (mm)',ylabel='y (mm)',title='Full 360° quadratic transverse section (40 angular cells)')
        fig.savefig(out/'selected_transverse_mesh.png',dpi=180);plt.close(fig)
    fig,axs=plt.subplots(3,2,figsize=(13,6.3),layout='constrained')
    labels=['Axial velocity (m/s)','Temperature rise (K)','Pressure (Pa; color range −1 to 6)']
    for i,(label,cmap) in enumerate(zip(labels,['coolwarm','inferno','viridis'])):
        vals=[m[2][i] for m in data]
        norm=Normalize(-1,6,clip=True) if i==2 else Normalize(min(float(np.min(v)) for v in vals),max(float(np.max(v)) for v in vals))
        for j,(q,f,v,e,t) in enumerate(data):
            a=axs[i,j];im=a.tripcolor(Triangulation(q[:,0],q[:,1],t),v[i],shading='gouraud',cmap=cmap,norm=norm,rasterized=True)
            axes(a);a.set_aspect('auto');a.set_title((names[j]+' — ' if i==0 else '')+label)
        fig.colorbar(im,ax=axs[i,:],shrink=.85,pad=.025,label='Pressure (Pa)' if i==2 else label,extend='both' if i==2 else 'neither')
    fig.suptitle('Physical meridional slices — radial scale enlarged for visibility; pressure colors clipped only for display');fig.savefig(out/'selected_fields.png',dpi=180);plt.close(fig)
    rows=json.loads(Path(args.convergence).read_text())
    fig,ax=plt.subplots(figsize=(10,4.8),layout='constrained')
    x=np.arange(len(rows));w=.23
    for i,(key,label,color) in enumerate([('velocityPct','Velocity L2','#477ca8'),('temperaturePct','Temperature-rise L2','#df8a36'),('scalarPct','Maximum scalar change','#579578')]):
        ax.bar(x+(i-1)*w,[r[key] for r in rows],width=w,label=label,color=color)
    ax.axhline(1,color='#ac2430',ls='--',label='1% acceptance');ax.set_yscale('log');ax.set_ylim(1e-7,2)
    ax.set_ylabel('Relative change (%)');ax.set_xticks(x,[r['family']+'\n'+r['direction'].capitalize() for r in rows]);ax.legend(ncol=2);ax.grid(axis='y',alpha=.2)
    fig.savefig(out/'independent_convergence.png',dpi=180);plt.close(fig)
if __name__=='__main__':main()
