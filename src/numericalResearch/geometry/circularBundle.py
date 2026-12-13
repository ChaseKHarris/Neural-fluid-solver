"""SI geometry and polygon-conforming triangular/prismatic meshes for circular holes."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

@dataclass(frozen=True)
class CircularBundle:
    diameter: float
    pitch: float
    outerRadius: float
    length: float

    def __post_init__(self):
        if not np.all(np.isfinite([self.diameter,self.pitch,self.outerRadius,self.length])) or not (self.diameter>0 and self.length>0 and self.pitch>self.diameter and self.outerRadius>self.pitch+self.diameter/2):
            raise ValueError('Require positive lengths and strictly open gaps')

    @property
    def centers(self):
        t=np.arange(6)*np.pi/3
        return np.vstack(([0.,0.],self.pitch*np.column_stack((np.cos(t),np.sin(t)))))

    @property
    def minimumGap(self):
        return min(self.pitch-self.diameter,self.outerRadius-self.pitch-self.diameter/2)

    @property
    def area(self):
        return np.pi*(self.outerRadius**2-7*(self.diameter/2)**2)

    @property
    def perimeter(self):
        return 2*np.pi*(self.outerRadius+7*self.diameter/2)

    @property
    def hydraulicDiameter(self):
        return 4*self.area/self.perimeter

@dataclass(frozen=True)
class BundleMesh:
    points: np.ndarray
    triangles: np.ndarray
    wallEdges: np.ndarray
    wallTags: np.ndarray
    z: np.ndarray
    metrics: dict

    def layerPoints(self, layer):
        return np.column_stack((self.points,np.full(len(self.points),self.z[layer])))

    def prisms(self, layer):
        if not 0<=layer<len(self.z)-1:
            raise IndexError('Invalid axial layer')
        n=len(self.points)
        return np.column_stack((self.triangles+layer*n,self.triangles+(layer+1)*n))

    def wallQuads(self, layer):
        if not 0<=layer<len(self.z)-1:
            raise IndexError('Invalid axial layer')
        n=len(self.points); a,b=self.wallEdges.T
        return np.column_stack((a+layer*n,b+layer*n,b+(layer+1)*n,a+(layer+1)*n))


def meshCircularBundle(geometry, spacing, axialCells):
    """Conforming polygonal circle boundaries; validate all boundary edges and connectivity.
    Wall tag 0 = outer circle; tags 1..7 = inner circles (central first).
    Axial faces are z=0 and z=L. Prism connectivity is generated one layer at a time.
    Wall quads follow ring orientation; downstream assembly must orient outward normals.
    """
    if not np.isfinite(spacing) or not 0<spacing<=geometry.minimumGap/3 or not isinstance(axialCells,int) or axialCells<1:
        raise ValueError('Require spacing <= one third of minimum gap and positive axial cells')
    R=geometry.outerRadius; r=geometry.diameter/2
    rings=[(np.zeros(2),R)]+[(c,r) for c in geometry.centers]
    pts=[]; edges=[]; tags=[]; offset=0; polygonArea=0.
    for tag,(c,rad) in enumerate(rings):
        n=int(np.ceil(2*np.pi*rad/spacing)); t=np.arange(n)*2*np.pi/n
        p=c+rad*np.column_stack((np.cos(t),np.sin(t)))
        pts.append(p); edges.append(offset+np.column_stack((np.arange(n),np.roll(np.arange(n),-1))))
        tags.extend([tag]*n); offset+=n
        polygonArea+=(1 if tag==0 else -1)*n*rad**2*np.sin(2*np.pi/n)/2
    grid=np.arange(-R,R+spacing/2,spacing)
    x,y=np.meshgrid(grid,grid); interior=np.column_stack((x.ravel(),y.ravel()))
    keep=np.linalg.norm(interior,axis=1)<R-.55*spacing
    for c in geometry.centers:
        keep &= np.linalg.norm(interior-c,axis=1)>r+.55*spacing
    p=np.vstack(pts+[interior[keep]]); walls=np.vstack(edges); tags=np.asarray(tags)
    tri=Delaunay(p).simplices; mid=p[tri].mean(axis=1); keep=np.ones(len(tri),dtype=bool)
    for tag,c in enumerate(geometry.centers,1):
        n=len(pts[tag]); d=mid-c; theta=np.arctan2(d[:,1],d[:,0]); step=2*np.pi/n
        angle=(theta%step)-step/2
        keep &= np.linalg.norm(d,axis=1)>r*np.cos(step/2)/np.cos(angle)
    tri=tri[keep]; a,b,c=p[tri].transpose(1,0,2)
    cross=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
    neg=cross<0; tri[neg]=tri[neg][:,[0,2,1]]; area=np.abs(cross)/2
    if np.any(area<=0): raise RuntimeError('Degenerate triangle')
    e=np.sort(np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1)
    unique,count=np.unique(e,axis=0,return_counts=True)
    boundary=unique[count==1]; expected=np.sort(walls,axis=1)
    if np.any(count>2) or set(map(tuple,boundary))!=set(map(tuple,expected)):
        raise RuntimeError('Mesh boundary is not conforming; reduce spacing')
    graph=coo_matrix((np.ones(len(unique)),(unique[:,0],unique[:,1])),shape=(len(p),len(p))).tocsr()
    if connected_components(graph,directed=False,return_labels=False)!=1:
        raise RuntimeError('Mesh is disconnected or contains unused nodes')
    if abs(area.sum()-polygonArea)>1e-9*polygonArea:
        raise RuntimeError('Mesh area differs from intended polygon')
    z=np.linspace(0,geometry.length,axialCells+1)
    m=dict(spacing=spacing,axialCells=axialCells,sectionNodes=len(p),sectionTriangles=len(tri),wallEdges=len(walls),
           volumeNodes=len(p)*len(z),prisms=len(tri)*axialCells,sectionArea=float(area.sum()),
           relativeAreaError=float(abs(area.sum()/geometry.area-1)),volume=float(area.sum()*geometry.length),
           minimumTriangleArea=float(area.min()),boundaryConforming=True,connected=True)
    return BundleMesh(p,tri,walls,tags,z,m)
