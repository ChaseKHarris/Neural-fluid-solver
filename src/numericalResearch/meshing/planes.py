"""Axis-normal section sampling and interpolation between intersecting meshes."""
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from shapely.ops import unary_union
from contourpy import contour_generator
from numericalResearch.geometry.fields import clearance


def planeAxes(axis):
    if axis not in ('x','y','z'): raise ValueError('axis must be x, y or z')
    k='xyz'.index(axis); return k,tuple(i for i in range(3) if i!=k)


def liftPlane(points,axis,coordinate):
    p=np.asarray(points,float); k,uv=planeAxes(axis); xyz=np.empty((*p.shape[:-1],3)); xyz[...,k]=coordinate; xyz[...,list(uv)]=p; return xyz


def planePolygon(geometry,axis,coordinate,chordTolerance=1e-5,sampleSpacing=.0005,maxSampleCells=2_000_000):
    """Z: polygonal Boolean section; X/Y: contour of sampled implicit field.
    Longitudinal sections require independent sample-spacing convergence, especially
    at a wire-to-pin activation threshold. No arbitrary oblique cuts.
    """
    k,uv=planeAxes(axis); bounds=geometry.bounds; lo=np.asarray(bounds[:3]); hi=np.asarray(bounds[3:]);
    if not np.isfinite(coordinate) or not lo[k]<=coordinate<=hi[k] or sampleSpacing<=0: raise ValueError('Invalid plane')
    if axis=='z': return geometry.section(coordinate,chordTolerance)
    counts=np.ceil((hi-lo)/sampleSpacing).astype(int)+1
    if int(counts[uv[0]])*int(counts[uv[1]])>maxSampleCells: raise MemoryError('Plane sampling budget exceeded')
    a,b=[np.linspace(lo[i],hi[i],counts[i]) for i in uv]; X,Y=np.meshgrid(a,b); xyz=liftPlane(np.stack((X,Y),axis=-1),axis,coordinate).reshape(-1,3)
    f,_=clearance(geometry,xyz); f=f.reshape(X.shape)
    if f.max()<=0: raise ValueError('Plane contains no resolved fluid')
    coords,offsets=contour_generator(x=a,y=b,z=f,fill_type='OuterOffset').filled(0,float(f.max()+1))
    polys=[Polygon(p[o[0]:o[1]], [p[i:j] for i,j in zip(o[1:-1],o[2:])]) for p,o in zip(coords,offsets)]
    poly=unary_union([sh.make_valid(p) for p in polys]); parts=[p for p in sh.get_parts(poly) if p.geom_type=='Polygon' and p.area>0]; poly=unary_union(parts)
    if poly.is_empty or not poly.is_valid: raise RuntimeError('Invalid sampled section')
    return poly


def planeBoundaryOwners(geometry,mesh):
    xyz=mesh.nodeCoordinates(np.arange(mesh.nodeCount))[mesh.boundaryEdges].mean(axis=1); _,tags=clearance(geometry,xyz)
    tags=np.array(tags,dtype=f'U{max(6,max(map(len,tags)))}'); tol=1e-10
    tags[np.abs(xyz[:,2])<tol]='inlet'; tags[np.abs(xyz[:,2]-geometry.length)<tol]='outlet'; return tags


def _weights(mesh,xyz):
    from matplotlib.tri import Triangulation
    _,uv=planeAxes(mesh.axis); p=xyz[:,list(uv)]; tri=Triangulation(*mesh.points.T,triangles=mesh.triangles); ids=tri.get_trifinder()(p[:,0],p[:,1]); valid=ids>=0
    cells=mesh.triangles[ids[valid]]; a,b,c=mesh.points[cells].transpose(1,0,2); delta=p[valid]-a; u=b-a; v=c-a; d=u[:,0]*v[:,1]-u[:,1]*v[:,0]; w1=(delta[:,0]*v[:,1]-delta[:,1]*v[:,0])/d; w2=(u[:,0]*delta[:,1]-u[:,1]*delta[:,0])/d
    return valid,cells,np.column_stack((1-w1-w2,w1,w2))


def couplePlanes(a,b,spacing):
    """Shared line samples and barycentric nodal weights for perpendicular planes.
    Samples outside either resolved fluid mesh are excluded. No coupled PDE solver.
    """
    if spacing<=0 or a.axis==b.axis: raise ValueError('Require perpendicular planes and positive spacing')
    if getattr(a,'geometryFingerprint',None)!=getattr(b,'geometryFingerprint',None): raise ValueError('Geometry mismatch')
    ka,_=planeAxes(a.axis); kb,_=planeAxes(b.axis); k=3-ka-kb
    pa=a.nodeCoordinates(np.arange(a.nodeCount)); pb=b.nodeCoordinates(np.arange(b.nodeCount)); lo=max(pa[:,k].min(),pb[:,k].min()); hi=min(pa[:,k].max(),pb[:,k].max())
    if hi<=lo: raise ValueError('No line overlap')
    xyz=np.empty((int(np.ceil((hi-lo)/spacing))+1,3)); xyz[:,ka]=a.coordinate; xyz[:,kb]=b.coordinate; xyz[:,k]=np.linspace(lo,hi,len(xyz))
    va,_,_=_weights(a,xyz); vb,_,_=_weights(b,xyz); xyz=xyz[va&vb]
    if not len(xyz): raise ValueError('No shared resolved fluid samples')
    _,na,wa=_weights(a,xyz); _,nb,wb=_weights(b,xyz)
    return dict(points=xyz,nodesA=na,weightsA=wa,nodesB=nb,weightsB=wb)
