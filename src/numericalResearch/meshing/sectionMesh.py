"""Geometry-independent section meshing and structured 3D voxel preview meshes.

Geometry contract: bounds, section(z,chordTolerance), contains(xy,z).
A transverse section is polygon-conforming. Voxel volumes are NOT body-fitted.
"""
from dataclasses import dataclass
from typing import Protocol
from numericalResearch.geometry.geometryIO import geometryFingerprint
from .surfaces import SurfaceMesh, bindSectionSurfaces, bindVoxelSurfaces
import numpy as np
import shapely as sh
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

class SectionedGeometry(Protocol):
    @property
    def bounds(self): ...
    def section(self,z,chordTolerance): ...
    def contains(self,xy,z): ...

@dataclass
class SectionMesh(SurfaceMesh):
    cellType = "triangle"
    @property
    def cells(self): return self.triangles

    coordinate: float  # location along axis [m]
    points: np.ndarray  # xy nodes [m]
    triangles: np.ndarray  # counterclockwise node indices
    boundaryEdges: np.ndarray
    metrics: dict
    axis: str = "z"

    @property
    def nodeCount(self): return len(self.points)

    def nodeCoordinates(self,ids):
        from .planes import liftPlane
        return liftPlane(self.points[ids],self.axis,self.coordinate)

@dataclass
class VoxelMesh(SurfaceMesh):
    cellType = "hexahedron"
    @property
    def cells(self):
        """Materialize active hexes in layer order (can be expensive)."""
        return np.vstack([self.layerHexes(k) for k in range(len(self.z)-1)])

    @property
    def cellCount(self): return int(np.count_nonzero(self.occupied))

    x: np.ndarray  # grid face coordinates [m]
    y: np.ndarray
    z: np.ndarray
    occupied: np.ndarray  # shape (nz,ny,nx), active cell mask
    metrics: dict

    @property
    def nodeCount(self): return len(self.x)*len(self.y)*len(self.z)

    def nodeCoordinates(self,ids):
        k,rem=np.divmod(ids,len(self.x)*len(self.y)); j,i=np.divmod(rem,len(self.x))
        return np.column_stack((self.x[i],self.y[j],self.z[k]))

    def layerHexes(self,k):
        """Active hexahedra in one layer, global structured-grid node IDs, lower face first."""
        if not 0<=k<len(self.z)-1: raise IndexError('Invalid layer')
        j,i=np.nonzero(self.occupied[k]); nx=len(self.x); layer=nx*len(self.y)
        a=k*layer+j*nx+i
        return np.column_stack((a,a+1,a+nx+1,a+nx,a+layer,a+layer+1,a+layer+nx+1,a+layer+nx))

    def layerPoints(self,k):
        X,Y=np.meshgrid(self.x,self.y); return np.column_stack((X.ravel(),Y.ravel(),np.full(X.size,self.z[k])))


def _edges(lo,hi,h):
    if not np.all(np.isfinite([lo,hi,h])) or hi<=lo or h<=0: raise ValueError('Invalid bounds or spacing')
    return np.linspace(lo,hi,int(np.ceil((hi-lo)/h))+1)


def meshSection(geometry:SectionedGeometry,z,spacing,chordTolerance=1e-5,maxGridCells=2_000_000):
    """Clip grid squares to the polygon, constrained-Delaunay triangulate each piece.
    The mesh conforms to the polygonal approximation, not exact curved boundaries.
    Requires Shapely >=2.1 and GEOS >=3.10. No element-quality guarantee.
    """
    section=geometry.section(z,chordTolerance); lo,bot,hi,top=section.bounds
    x,y=_edges(lo,hi,spacing),_edges(bot,top,spacing)
    if (len(x)-1)*(len(y)-1)>maxGridCells: raise MemoryError('2D grid cell budget exceeded')
    i,j=np.meshgrid(np.arange(len(x)-1),np.arange(len(y)-1)); i=i.ravel(); j=j.ravel()
    cells=sh.box(x[i],y[j],x[i+1],y[j+1]); keep=sh.intersects(cells,section)
    pieces=sh.intersection(cells[keep],section)
    # Extract polygons from MultiPolygons/GeometryCollections (line-only intersections ignored).
    polys=sh.get_parts(pieces); polys=sh.get_parts(polys); polys=polys[(sh.get_type_id(polys)==3)&(sh.area(polys)>0)]
    tris=sh.get_parts(sh.constrained_delaunay_triangles(polys))
    if not len(tris): raise RuntimeError('Empty section mesh')
    coords=sh.get_coordinates(sh.get_exterior_ring(tris)).reshape(-1,4,2)[:,:3,:]
    # Merge shared nodes to a scale-relative tolerance to suppress floating-point noise.
    tol=max(hi-lo,top-bot)*1e-11; flat=coords.reshape(-1,2); key=np.rint(flat/tol).astype(np.int64)
    _,first,inv=np.unique(key,axis=0,return_index=True,return_inverse=True); p=flat[first]; t=inv.reshape(-1,3)
    a,b,c=p[t].transpose(1,0,2); cross=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]); neg=cross<0; t[neg]=t[neg][:,[0,2,1]]
    # Zero-area triangles can arise when coincident boundary/grid vertices are merged.
    t=t[cross!=0]; cross=cross[cross!=0]
    used,inv=np.unique(t,return_inverse=True); p=p[used]; t=inv.reshape(-1,3)
    e=np.sort(np.vstack((t[:,[0,1]],t[:,[1,2]],t[:,[2,0]])),axis=1); unique,count=np.unique(e,axis=0,return_counts=True); boundary=unique[count==1]
    area=float(np.abs(cross).sum()/2); perimeter=float(np.linalg.norm(p[boundary[:,1]]-p[boundary[:,0]],axis=1).sum())
    ae=abs(area/section.area-1); pe=abs(perimeter/section.length-1)
    if np.any(count>2) or ae>1e-7 or pe>1e-7: raise RuntimeError('Mesh area/perimeter or topology check failed')
    graph=coo_matrix((np.ones(len(unique)),(unique[:,0],unique[:,1])),shape=(len(p),len(p))).tocsr()
    components=connected_components(graph,directed=False,return_labels=False)
    a,b,c=p[t].transpose(1,0,2); sumEdges=np.sum((a-b)**2+(b-c)**2+(c-a)**2,axis=1)
    quality=2*np.sqrt(3)*np.abs(cross)/sumEdges
    metrics=dict(nodes=len(p),triangles=len(t),boundaryEdges=len(boundary),meshArea=area,polygonArea=section.area,relativeAreaError=ae,relativePerimeterError=pe,minimumTriangleArea=float(np.abs(cross).min()/2),minimumTriangleQuality=float(quality.min()),connectedComponents=int(components),boundaryConforming=True)
    mesh=SectionMesh(z,p,t,boundary,metrics); bindSectionSurfaces(mesh,geometry,chordTolerance)
    if hasattr(geometry,'pins'): mesh.geometryFingerprint=geometryFingerprint(geometry)
    return mesh


def meshVolume(geometry:SectionedGeometry,transverseSpacing,axialSpacing,zRange=None,xyBounds=None,maxGridCells=10_000_000,tagSurfaces=True):
    """Center-classified structured hex mesh; optionally crop to an xy box and axial interval.
    Stair-step approximation: can miss narrow features or create false closures. Intended
    for geometry/mesh prototyping, not as a body-fitted CFD reference mesh.
    """
    x0,y0,z0,x1,y1,z1=geometry.bounds
    if xyBounds is not None:
        a,b,c,d=xyBounds
        if not (x0<=a<c<=x1 and y0<=b<d<=y1): raise ValueError('Crop outside geometry bounds')
        x0,y0,x1,y1=a,b,c,d
    if zRange is not None:
        a,b=zRange
        if not z0<=a<b<=z1: raise ValueError('Axial range outside geometry')
        z0,z1=a,b
    x,y,z=_edges(x0,x1,transverseSpacing),_edges(y0,y1,transverseSpacing),_edges(z0,z1,axialSpacing)
    nx,ny,nz=len(x)-1,len(y)-1,len(z)-1
    if nx*ny*nz>maxGridCells: raise MemoryError('3D grid cell budget exceeded; crop or change spacing')
    X,Y=np.meshgrid((x[:-1]+x[1:])/2,(y[:-1]+y[1:])/2); xy=np.stack((X,Y),axis=-1)
    mask=np.stack([geometry.contains(xy,zz) for zz in (z[:-1]+z[1:])/2]); n=int(mask.sum())
    if not n: raise RuntimeError('No active cells')
    _,components=ndimage.label(mask); dv=(x[1]-x[0])*(y[1]-y[0])*(z[1]-z[0])
    metrics=dict(activeHexes=n,backgroundCells=int(mask.size),activeVolume=float(n*dv),faceConnectedComponents=int(components),bodyFitted=False,transverseSpacing=float(x[1]-x[0]),ySpacing=float(y[1]-y[0]),axialSpacing=float(z[1]-z[0]))
    mesh=VoxelMesh(x,y,z,mask,metrics)
    if tagSurfaces: bindVoxelSurfaces(mesh,geometry)
    if hasattr(geometry,'pins'): mesh.geometryFingerprint=geometryFingerprint(geometry)
    return mesh
