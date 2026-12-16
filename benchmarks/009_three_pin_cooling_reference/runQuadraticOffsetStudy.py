"""Independent Q8 helical patches and conforming T6 transverse sections."""
import argparse,io,json,zipfile
from pathlib import Path
import numpy as np
from numericalResearch.meshing.offsetContourMesh import (
    OffsetPolicy,buildPatch,buildSweptPatch,auditQ8,auditScrew,certifyQ8,certifyT6,
    screw,wallError,chordError,edgeCurve,
)
from numericalResearch.meshing.quadraticCore import buildCore,assembleSection

def run(archive,output):
    output.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        with np.load(io.BytesIO(z.read('L0/mesh.npz'))) as a:
            points=a['points'];zz=np.unique(points[:,2]);p=points.reshape(len(zz),-1,3)
            rings=tuple(a['ringNodes_'+str(i)] for i in range(3))
            centers=np.stack([p[0,r[-1],:2].mean(0) for r in rings])
            wall=p[0,rings[0][0],:2]-centers[0]
            duct=p[0,np.unique(a['surface_duct']%p.shape[1]),:2]
    duct=duct[np.argsort(np.arctan2(duct[:,1],duct[:,0]))]
    e=np.roll(duct,-1,axis=0)-duct;f=np.roll(e,1,axis=0)
    turn=np.arctan2(f[:,0]*e[:,1]-f[:,1]*e[:,0],np.sum(f*e,axis=1));corn=duct[abs(turn)>.1];d=[]
    for a,b in zip(corn,np.roll(corn,-1,axis=0)):
        count=int(np.ceil(np.linalg.norm(b-a)/.0012));d.extend(np.linspace(a,b,count,endpoint=False))
    duct=np.asarray(d)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    from mpl_toolkits.mplot3d.art3d import Line3DCollection,Poly3DCollection
    norm=Normalize(0,1);cmap=plt.get_cmap('viridis')
    def polygon(p,t,quad):
        e=[(0,1,4),(1,2,5),(2,3,6),(3,0,7)] if quad else [(0,1,3),(1,2,4),(2,0,5)]
        return np.concatenate([edgeCurve(p,t[:,v],12)[:,:-1] for v in e],axis=1)*1e3
    def draw(ax,p,t,q,quad):
        c=PolyCollection(polygon(p,t,quad),array=q,cmap=cmap,norm=norm,edgecolors=(0,0,0,.45),linewidths=.3)
        ax.add_collection(c);ax.autoscale();ax.set_aspect('equal');ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)');return c
    report=[]
    for name,policy in [
        ('uniform32',OffsetPolicy(sectors=32,featureAligned=False,supportRadius=.005951)),
        ('offset48',OffsetPolicy(sectors=48,anchorTurn=.5,supportRadius=.005951)),
        ('graded48',OffsetPolicy(sectors=48,layers=3,anchorTurn=.5,supportRadius=.005951,transitionRows=3,gradedTransition=True)),
    ]:
        folder=output/name;folder.mkdir(exist_ok=True)
        m=buildPatch(wall,policy);q=auditQ8(m['points'],m['quads']);b=certifyQ8(m['points'],m['quads'])
        s=auditScrew(m['points'],m['quads'],.0508,(zz[-1]-zz[0])/6)
        zField=np.linspace(zz[0],zz[-1],7)
        patches3=[buildSweptPatch(m,zField,.0508,c) for c in centers]
        np.savez_compressed(folder/'patches.npz',points=np.vstack([a['points'] for a in patches3]),
            cells=np.vstack([a['cells']+i*len(patches3[0]['points']) for i,a in enumerate(patches3)]),
            referencePoints=m['points'],referenceQuads=m['quads'],centers=centers,pitch=.0508,elementZ=zField)
        fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
        for ax in axs:
            col=draw(ax,m['points'],m['quads'],q['scaled'],True);ax.scatter(*m['points'].T*1e3,s=2,c='black')
        axs[1].set_xlim(3.2,6.05);axs[1].set_ylim(-1.8,1.8);fig.colorbar(col,ax=axs,label='Minimum transverse scaled Jacobian')
        fig.savefig(folder/'referencePatch.png',dpi=160);plt.close(fig)
        selected=(0,len(zz)//2,len(zz)-1);fig,axs=plt.subplots(1,3,figsize=(15,6),layout='constrained')
        rows=[];sectionCores={}
        for i,z in enumerate(zz):
            local=[dict(m,points=screw(m['points'],[z],.0508,c)[0,:,:2]) for c in centers]
            core=buildCore(duct,local,.0018);cert=certifyT6(core['points'],core['tri']);merged=assembleSection(local,core)
            np.savez_compressed(folder/f'section_{i:02}.npz',**merged)
            rows.append(dict(z=float(z),nodes=len(merged['points']),quads=len(merged['quads']),triangles=len(merged['tri']),
                sharedNodes=merged['sharedNodes'],coreBound=float(cert.min()),coreNonpositive=int((cert<=0).sum()),coreMinSJ=float(core['scaled'].min())))
            if i in selected:
                ax=axs[selected.index(i)];col=draw(ax,core['points'],core['tri'],core['scaled'],False)
                for a in local:draw(ax,a['points'],a['quads'],q['scaled'],True)
                ax.set_title(f'z={z*1e3:.2f} mm');sectionCores[i]=core
        fig.colorbar(col,ax=axs,label='Minimum transverse scaled Jacobian');fig.savefig(folder/'transverseSections.png',dpi=160);plt.close(fig)
        fig=plt.figure(figsize=(10,8));ax=fig.add_subplot(projection='3d')
        for center in centers:
            x=screw(m['points'],np.linspace(zz[0],zz[-1],100),.0508,center)*1e3
            ids=np.r_[m['wall'],m['outer']]
            ax.add_collection3d(Line3DCollection(x[:,ids].transpose(1,0,2),colors='0.35',linewidths=.4))
            for z in zField:
                pp=screw(m['points'],[z],.0508,center)[0,:,:2];poly=polygon(pp,m['quads'],True)
                xyz=np.concatenate((poly,np.full((*poly.shape[:2],1),z*1e3)),axis=2)
                ax.add_collection3d(Poly3DCollection(xyz,facecolors=cmap(norm(s['scaled3D'])),edgecolors='0.35',linewidths=.2,alpha=.7))
        for i,core in sectionCores.items():
            poly=polygon(core['points'],core['tri'],False);xyz=np.concatenate((poly,np.full((*poly.shape[:2],1),zz[i]*1e3)),axis=2)
            ax.add_collection3d(Poly3DCollection(xyz,facecolors=cmap(norm(core['scaled'])),edgecolors='0.35',linewidths=.2,alpha=.2))
        lo=duct.min(0)*1e3;hi=duct.max(0)*1e3
        ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1]);ax.set_zlim(zz[0]*1e3,zz[-1]*1e3)
        ax.set_box_aspect([*(hi-lo),(zz[-1]-zz[0])*1e3]);ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)');ax.set_zlabel('z (mm)')
        ax.set_title('Exact helical patches; core shown at discrete transverse sections only')
        fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,label='Scaled Jacobian (3D patches, 2D core)',shrink=.7)
        fig.savefig(folder/'spatialMesh.png',dpi=160);plt.close(fig)
        r=dict(name=name,patchNodes=len(m['points']),patchQuads=len(m['quads']),patchMinSJ=float(q['scaled'].min()),
            patchMin3DSJ=float(s['scaled3D'].min()),patchBound=float(b.min()),chordError=chordError(m,wall),**wallError(m,wall),sections=rows)
        report.append(r);(output/'study.json').write_text(json.dumps(report,indent=2));print(json.dumps(r),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    a=parser.parse_args();run(a.archive,a.output)
