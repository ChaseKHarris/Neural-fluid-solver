"""Phase-specific quadratic core sections. Not a conforming volume mesh."""
import numpy as np
import shapely as sh
from shapely.geometry import Polygon,Point
from scipy.spatial import Delaunay
from .offsetContourMesh import auditT6

def buildCore(duct,patches,spacing):
    boundaries=[np.asarray(duct)]+[p['points'][p['outer']] for p in patches];domain=Polygon(boundaries[0],holes=boundaries[1:]);assert domain.is_valid
    p=np.concatenate(boundaries);nBoundary=len(p);edges={};start=0
    for i,b in enumerate(boundaries):
        ids=start+np.arange(len(b));mid=(b+np.roll(b,-1,axis=0))/2 if i==0 else patches[i-1]['points'][patches[i-1]['outermid']]
        for u,v,m in zip(ids,np.roll(ids,-1),mid):edges[tuple(sorted((int(u),int(v))))]=m
        start+=len(b)
    lo=np.min(duct,axis=0);hi=np.max(duct,axis=0);xs=np.arange(lo[0],hi[0]+spacing,spacing);ys=np.arange(lo[1],hi[1]+spacing,spacing*np.sqrt(3)/2);X,Y=np.meshgrid(xs,ys);X[1::2]+=spacing/2;seeds=np.column_stack((X.ravel(),Y.ravel()));pts=sh.points(seeds);keep=sh.contains(domain,pts)&(sh.distance(domain.boundary,pts)>.35*spacing);seeds=seeds[keep]
    def verify(p,t):
        ee,counts=np.unique(np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),axis=1),axis=0,return_counts=True)
        outer={tuple(x) for x in ee[counts==1]};polys=sh.polygons(p[t]);area=sh.area(sh.union_all(polys));return outer==set(edges) and abs(area-domain.area)<1e-10*domain.area and not np.any(counts>2)
    q=np.vstack((p,seeds));t=Delaunay(q).simplices;t=t[sh.covered_by(sh.polygons(q[t]),domain.buffer(1e-12))];method='Delaunay'
    if not verify(q,t):
        tris=sh.get_parts(sh.constrained_delaunay_triangles(domain));coords={tuple(x):i for i,x in enumerate(p)};t=np.array([[coords[tuple(x)] for x in np.array(g.exterior.coords)[:3]] for g in tris]);q=p.copy();method='constrained + seed insertion'
        for s in seeds:
            hit=np.flatnonzero(sh.contains(sh.polygons(q[t]),Point(s)))
            if not len(hit):continue
            j=hit[0];a,b,c=t[j];k=len(q);q=np.vstack((q,s));t=np.vstack((np.delete(t,j,axis=0),[[a,b,k],[b,c,k],[c,a,k]]))
        for _ in range(12):
            inc={}
            for i,tr in enumerate(t):
                for j in range(3):
                    a,b,c=np.roll(tr,-j);inc.setdefault(tuple(sorted((a,b))),[]).append((i,a,b,c))
            used=set();flips=0
            def qual(x):
                d=q[x[1]]-q[x[0]];e=q[x[2]]-q[x[0]];cr=abs(d[0]*e[1]-d[1]*e[0]);return cr/(d@d+e@e+(d-e)@(d-e))
            for key,pair in inc.items():
                if len(pair)!=2 or key in edges:continue
                (i,a,b,c),(j,_,__,d)=pair
                if i in used or j in used or c==d:continue
                v=q[d]-q[c];u=q[a]-q[c];w=q[b]-q[c]
                if (v[0]*u[1]-v[1]*u[0])*(v[0]*w[1]-v[1]*w[0])>=0:continue
                t1=[c,d,a];t2=[d,c,b]
                if min(qual(t1),qual(t2))>min(qual(t[i]),qual(t[j]))+1e-10:t[i]=t1;t[j]=t2;used.update([i,j]);flips+=1
            if not flips:break
        if not verify(q,t):raise ValueError('Core failed edge/area conformity')
    d=q[t[:,1]]-q[t[:,0]];e=q[t[:,2]]-q[t[:,0]];neg=d[:,0]*e[:,1]-d[:,1]*e[:,0]<0;t[neg]=t[neg][:,[0,2,1]]
    nodes=list(q);midIds={};T=[]
    for a,b,c in t:
        m=[]
        for u,v in ((a,b),(b,c),(c,a)):
            key=tuple(sorted((u,v)))
            if key not in midIds:midIds[key]=len(nodes);nodes.append(edges[key] if key in edges else (q[u]+q[v])/2)
            m.append(midIds[key])
        T.append([a,b,c,*m])
    points=np.array(nodes);T=np.array(T);audit=auditT6(points,T)
    return dict(points=points,tri=T,method=method,boundaryCorners=nBoundary,boundaryNodes=2*nBoundary,**audit)

def assembleSection(patches,core):
    """Merge exactly matching Q8/T6 corner and midside interface nodes."""
    points=[];quads=[];index={}
    for patch in patches:
        offset=len(points);points.extend(patch['points']);quads.extend(patch['quads']+offset)
        for i in np.r_[patch['outer'],patch['outermid']]:
            key=tuple(patch['points'][i])
            if key in index:raise ValueError('Overlapping patch interfaces')
            index[key]=offset+int(i)
    ids=[];matched=0
    for p in core['points']:
        key=tuple(p)
        if key in index:ids.append(index[key]);matched+=1
        else:ids.append(len(points));points.append(p)
    if matched!=len(index):raise ValueError('Missing quadratic interface nodes')
    return dict(points=np.asarray(points),quads=np.asarray(quads),tri=np.asarray(ids)[core['tri']],sharedNodes=matched)
