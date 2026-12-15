"""Stationary core triangulation after the radial strips are built."""
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from scipy.spatial import Delaunay

def coarseCore(duct,supports,spacing,clearance=.35):
    """Triangulate the perforated domain and verify every interface edge.
    A failed Delaunay candidate is rejected, never silently clipped.
    """
    domain=Polygon(duct,holes=list(supports));boundary=np.concatenate((duct,*supports));counts=[len(duct),*[len(r) for r in supports]];segments=[];i=0
    for m in counts:
        ids=np.arange(i,i+m);segments.extend(zip(ids,np.roll(ids,-1)));i+=m
    seg={tuple(sorted(x)) for x in segments};lo=np.min(duct,axis=0);hi=np.max(duct,axis=0)
    xs=np.arange(lo[0],hi[0]+spacing,spacing);ys=np.arange(lo[1],hi[1]+spacing,spacing*np.sqrt(3)/2);X,Y=np.meshgrid(xs,ys);X[1::2]+=spacing/2
    seed=np.column_stack((X.ravel(),Y.ravel()));pts=sh.points(seed);keep=sh.contains(domain,pts)&(sh.distance(domain.boundary,pts)>clearance*spacing);p=np.vstack((boundary,seed[keep]))
    t=Delaunay(p).simplices;polys=sh.polygons(p[t]);t=t[sh.covered_by(polys,domain.buffer(1e-11))]
    a=p[t[:,1]]-p[t[:,0]];b=p[t[:,2]]-p[t[:,0]];area=a[:,0]*b[:,1]-a[:,1]*b[:,0];t[area<0]=t[area<0][:,[0,2,1]]
    edges,counts=np.unique(np.sort(np.concatenate((t[:,[0,1]],t[:,[1,2]],t[:,[2,0]])),axis=1),axis=0,return_counts=True)
    external={tuple(x) for x in edges[counts==1]};err=abs(sh.area(sh.union_all(sh.polygons(p[t])))-domain.area)/domain.area
    if external!=seg or err>1e-9 or np.any(counts>2):raise ValueError(f'Nonconforming core: missing={len(seg-external)}, extra={len(external-seg)}, areaError={err:g}')
    return p,t,dict(coreNodes=len(p),coreTriangles=len(t),relativeAreaError=float(err),spacing=spacing)
