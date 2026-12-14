"""Improve cut-tetrahedron quality by moving near-interface background nodes.

Snap only to an existing edge intersection, keep box faces fixed, and accept
moves only when the entire incident background star retains its orientation and
at least the requested fraction of its initial volume. The zero field after
snapping is an approximation to the physical geometry; report the displacement
and physical wall residual independently of element quality.
"""
import numpy as np
from scipy.sparse import coo_matrix


def snapInterface(points,tets,field,bounds,fraction=.15,minVolumeRatio=.3,lockedNodes=None,pairedNodes=None):
    if not 0<=fraction<.5 or not 0<minVolumeRatio<=1:
        raise ValueError('Invalid interface snapping controls')
    p=points.copy(); f=field.copy()
    if not fraction: return p,f,dict(snappedNodes=0,maximumSnapDistance=0.)
    pairs=np.array([(i,j) for i in range(4) for j in range(i)])
    edges=np.unique(np.sort(tets[:,pairs].reshape(-1,2),axis=1),axis=0)
    a,b=edges.T; cross=(f[a]*f[b]<0); a,b=a[cross],b[cross]
    s=f[a]/(f[a]-f[b]); near=np.minimum(s,1-s)<fraction
    a,b,s=a[near],b[near],s[near]
    v=np.where(s<.5,a,b); u=np.where(s<.5,b,a); frac=np.minimum(s,1-s)
    incidence=coo_matrix((np.ones(tets.size),(tets.ravel(),np.repeat(np.arange(len(tets),dtype=int),4))),shape=(len(p),len(tets))).tocsr()
    def determinant(q):
        return np.einsum('ij,ij->i',q[:,1]-q[:,0],np.cross(q[:,2]-q[:,0],q[:,3]-q[:,0]))
    ref=determinant(p[tets]); fixed=np.isclose(p,np.asarray(bounds[:3]),rtol=0,atol=1e-13)|np.isclose(p,np.asarray(bounds[3:]),rtol=0,atol=1e-13)
    if lockedNodes is not None: fixed[np.asarray(lockedNodes,int)]=True
    pairsMap={} if pairedNodes is None else dict(pairedNodes)
    seamStars={}
    if pairsMap:
        faces=np.unique(np.sort(tets[:,np.array([(0,1,2),(0,1,3),(0,2,3),(1,2,3)])].reshape(-1,3),axis=1),axis=0)
        mask=np.all(np.isin(faces,np.fromiter(pairsMap,dtype=int)),axis=1)
        faces=faces[mask]; faces=faces[np.ptp(p[faces,2],axis=1)==0.]
        for face in faces:
            for v0 in face: seamStars.setdefault(int(v0),[]).append(face)
    count=0; maxMove=0.; moved=set()
    for j in np.argsort(frac,kind='stable'):
        i,k=int(v[j]),int(u[j])
        if i in moved or k in moved: continue
        if i in pairsMap:
            if k not in pairsMap or not np.isclose(p[i,2],p[k,2],rtol=0,atol=1e-13):
                continue
            partner,other=pairsMap[i],pairsMap[k]
            if partner in moved or other in moved: continue
            if not np.isclose(f[i],f[partner],rtol=1e-8,atol=1e-12) or not np.isclose(f[k],f[other],rtol=1e-8,atol=1e-12):
                continue
            ids=np.array([i,partner]); neighbors=np.array([k,other])
        else:
            ids=np.array([i]); neighbors=np.array([k])
        # A whole zero-valued seam triangle is ambiguous: the two adjacent
        # volume stars can classify that face differently. Preserve at least
        # one strict sign on each seam triangle.
        if any(np.all((f[face]==0.)|np.isin(face,ids)) for v0 in ids for face in seamStars.get(int(v0),())):
            continue
        old=p[ids].copy(); target=old+frac[j]*(p[neighbors]-old)
        if np.any(fixed[ids] & (np.abs(target-old)>1e-13)): continue
        star=np.unique(np.concatenate([incidence.indices[incidence.indptr[v]:incidence.indptr[v+1]] for v in ids]))
        p[ids]=target; ratio=determinant(p[tets[star]])/ref[star]
        if np.min(ratio)<minVolumeRatio:
            p[ids]=old; continue
        f[ids]=0.; moved.update(ids.tolist()); count+=len(ids)
        maxMove=max(maxMove,float(np.linalg.norm(target-old,axis=1).max()))
    return p,f,dict(snappedNodes=count,maximumSnapDistance=maxMove)
