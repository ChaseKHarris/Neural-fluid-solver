"""Mesh boundary classification and interpolation between independent planes."""
import numpy as np
from numericalResearch.geometry.planes import planeAxes

def planeBoundaryOwners(geometry,mesh):
    xyz=mesh.nodeCoordinates(np.arange(mesh.nodeCount))[mesh.boundaryEdges].mean(axis=1); _,tags=geometry.clearance(xyz)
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
