"""Local helical-frame column optimization with frozen metric and wall-distance guard."""
import numpy as np
from .helicalRadialMesh import pointDistance

def localQuality(points,tri,metric):
    x=points[:,tri].transpose(1,0,2,3);lo=x[:,:-1];d=x[:,1:]-lo
    q=np.ones(lo.shape[:2]);sj=q.copy()
    for f in (0.,.25,.5,.75,1.):
        x=lo+f*d;u=x[:,:,1]-x[:,:,0];v=(2*(x[:,:,2]-x[:,:,0])-u)/np.sqrt(3)
        for j in range(3):
            J=np.stack((u,v,d[:,:,j]),axis=-1);B=metric@J;det=np.linalg.det(J);db=np.linalg.det(B)
            q=np.minimum(q,3*np.maximum(db,0)**(2/3)/np.maximum(np.sum(B*B,axis=(-1,-2)),1e-30));sj=np.minimum(sj,det/np.maximum(np.prod(np.linalg.norm(J,axis=-2),axis=-1),1e-30))
    return q,sj

def improveColumns(seed,reference,tri,metric,rings,steps=(30e-6,15e-6,7.5e-6),threshold=.08,scaledFloor=.35,heightBounds=(.7,1.5)):
    """Optimize only first/second interior columns. Caller must certify full swept determinant and volume."""
    out=seed.copy();q,sj=localQuality(out,tri,metric);history=[];candidates={}
    for r in rings:
        c=reference[:,r[-1],:2].mean(axis=1)
        for row in r[1:3]:
            for node in row:candidates[int(node)]=(r[0],c)
    for step in steps:
        active=sorted(set(tri[(q<threshold).any(axis=1)].ravel())&set(candidates));moves=0
        for node in active:
            inc=np.flatnonzero(np.any(tri==node,axis=1));old=q[inc];wall,c=candidates[node]
            if not np.any(old<threshold):continue
            radial=out[:,node,:2]-c;radial/=np.linalg.norm(radial,axis=1)[:,None];tan=np.stack((-radial[:,1],radial[:,0]),axis=1)
            w=np.max(np.maximum(np.log(threshold/np.maximum(old,1e-12)),0),axis=0);w=np.r_[w[0],np.maximum(w[:-1],w[1:]),w[-1]];w=w/max(w.max(),1e-12);w=np.maximum(w,np.r_[0,w[:-1]]*.5);w=np.maximum(w,np.r_[w[1:],0]*.5)
            before=out[:,node,:2].copy();base=np.array([pointDistance(reference[k,node,None,:2],reference[k,wall,:2])[0] for k in range(len(out))])
            def score(v):return (int((v<threshold).sum()),float(np.sum(np.maximum(np.log(threshold/np.maximum(v,1e-12)),0)**2)))
            best=score(old);chosen=None
            for weights in (np.ones_like(w),w):
                for direction in (radial,-radial,tan,-tan,(radial+tan)/np.sqrt(2),(radial-tan)/np.sqrt(2),(-radial+tan)/np.sqrt(2),(-radial-tan)/np.sqrt(2)):
                    out[:,node,:2]=before+step*weights[:,None]*direction
                    dist=np.array([pointDistance(out[k,node,None,:2],reference[k,wall,:2])[0] for k in range(len(out))]);ratio=dist/np.maximum(base,1e-15)
                    if ratio.min()<heightBounds[0] or ratio.max()>heightBounds[1]:continue
                    qq,ss=localQuality(out,tri[inc],metric[inc]);key=score(qq)
                    if ss.min()<scaledFloor or qq.min()<old.min()-1e-10:continue
                    if key<best:best=key;chosen=(out[:,node,:2].copy(),qq,ss)
            out[:,node,:2]=before
            if chosen is not None:out[:,node,:2],q[inc],sj[inc]=chosen;moves+=1
        history.append(dict(step=step,moves=moves,failures=int((q<threshold).sum()),minMetric=float(q.min()),minSJ=float(sj.min())))
    return out,history
