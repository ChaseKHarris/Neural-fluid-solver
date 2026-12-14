"""Mesh data objects; independent of generators, persistence and flow physics."""
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np
from .surfaces import SurfaceSelection
from numericalResearch.geometry.planes import AxisPlane

class Mesh:
    """Common mesh query interface; no generator or solver state.

    Geometry and mesh provenance are separate. Topology is calculated on demand
    because numerical arrays remain publicly editable.
    """
    geometryFingerprint = None

    @property
    def cellCount(self): return len(self.cells)

    def plot(self, *, maxFaces: int = 20000, layer: int | None = None):
        """Plot 2D elements or actual exterior 3D facets (bounded display size)."""
        from .plotting import plotSectionMesh, plotVolumeMesh
        if self.cellType == "triangle":
            return plotSectionMesh(self)
        if self.cellType == "hexahedron":
            return plotVolumeMesh(self, layer=layer)
        if layer is not None:
            from .layerQuality import plotPrismLayer
            if self.cellType != "prism":
                raise ValueError("Layer plots require an ordered prism sweep")
            return plotPrismLayer(self, station=layer)
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        topology = self.faceTopology()
        faces = topology.faces[topology.boundaryIds]
        if len(faces) > maxFaces:
            raise ValueError("Exterior facet plot exceeds budget; crop or select a layer")
        points = self.nodeCoordinates(faces.ravel()).reshape(*faces.shape, 3) * 1000
        fig = plt.figure(figsize=(8, 6))
        ax = fig.add_subplot(111, projection="3d")
        ax.add_collection3d(Poly3DCollection(points, facecolors="#a7c9d9", edgecolors="#31566d", linewidths=.25))
        p = points.reshape(-1, 3)
        ax.auto_scale_xyz(*p.T)
        ax.set_box_aspect(np.maximum(np.ptp(p, axis=0), 1e-9))
        ax.set(xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)")
        return fig

    def faceTopology(self):
        from .topology import CellTopology
        return CellTopology.fromCells(self.cells,self.cellType,self.nodeCount)

    def surfaceFaceIds(self,*components):
        return self.faceTopology().faceIds(self.surface(*components).facets,boundaryOnly=True)

    def cellCenters(self):
        cells=self.cells
        return self.nodeCoordinates(cells.ravel()).reshape(*cells.shape,3).mean(axis=1)

    def assertGeometry(self,geometry):
        from numericalResearch.geometry.geometryIO import geometryFingerprint
        if self.geometryFingerprint!=geometryFingerprint(geometry): raise ValueError('Mesh geometry mismatch or missing provenance')

    def fingerprint(self):
        """Identity of ordered coordinates, cells, geometry and named patches."""
        from .identity import meshFingerprint
        return meshFingerprint(self)

    def bindSurfaces(self, components, facets, approximate=False):
        """Called once by mesher. Register stable IDs and read-only connectivity."""
        if hasattr(self,'_surfaceFacets'): raise RuntimeError('Mesh surfaces already bound')
        self._surfaceComponents=MappingProxyType({c.name:c for c in components})
        arrays={}
        for name,f in facets.items():
            a=np.asarray(f,dtype=np.int64).copy(); a.setflags(write=False); arrays[name]=a
        self._surfaceFacets=MappingProxyType(arrays); self._approximateSurfaces=approximate

    def bindDomain(self, geometry) -> None:
        """Associate a generated mesh with its original immutable CSG expression."""
        from numericalResearch.geometry import Domain
        from numericalResearch.geometry.geometryIO import geometryFingerprint
        if not isinstance(geometry, Domain):
            raise TypeError("Expected physical domain")
        self._surfaceComponents = MappingProxyType({leaf.name: leaf for leaf in geometry.leaves()})
        self.geometryFingerprint = geometryFingerprint(geometry)
        self.domain = geometry

    @property
    def surfaceNames(self): return tuple(getattr(self,'_surfaceFacets',{}))

    def surface(self,*components):
        """Select one or multiple component objects/IDs. Shared nodes are deduplicated."""
        names=[]
        for c in components:
            name=c if isinstance(c,str) else getattr(c, 'patch', c.name)
            if name not in self.surfaceNames: raise KeyError(f'Unknown surface {name}')
            if not isinstance(c,str) and self._surfaceComponents.get(c.name)!=c: raise ValueError('Component does not match mesh geometry')
            if not isinstance(c, str) and hasattr(c, 'patch') and sum(getattr(item, 'patch', item.name) == name for item in self._surfaceComponents.values()) > 1:
                raise ValueError('Grouped surface: select its shared patch name explicitly')
            if name not in names: names.append(name)
        if not names: raise ValueError('Select at least one surface')
        facets=np.concatenate([self._surfaceFacets[n] for n in names]); ids=np.unique(facets); xyz=self.nodeCoordinates(ids)
        for a in (facets,ids,xyz): a.setflags(write=False)
        return SurfaceSelection(tuple(names),facets,ids,xyz,self.nodeCount,self._approximateSurfaces)


@dataclass
class SectionMesh(Mesh):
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
        return self.plane.lift(self.points[ids])

    @property
    def plane(self): return AxisPlane(self.axis,self.coordinate)

    @classmethod
    def fromArrays(cls,points,triangles,plane=AxisPlane()):
        p,e,b=_validatedArrays(points,triangles,'triangle',2)
        return cls(plane.coordinate,p,e,b,{},plane.axis)

@dataclass
class VoxelMesh(Mesh):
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


@dataclass
class TetMesh(Mesh):
    cellType = "tetrahedron"
    @property
    def cells(self): return self.tetrahedra

    points: np.ndarray  # xyz, metres
    tetrahedra: np.ndarray  # positively oriented node indices
    boundaryFaces: np.ndarray
    metrics: dict
    @property
    def nodeCount(self): return len(self.points)
    def nodeCoordinates(self,ids): return self.points[ids]

    @classmethod
    def fromArrays(cls,points,tetrahedra):
        p,e,b=_validatedArrays(points,tetrahedra,'tetrahedron',3)
        return cls(p,e,b,{})



@dataclass
class PrismMesh(Mesh):
    cellType = "prism"
    @property
    def cells(self): return self.prisms

    points: np.ndarray
    prisms: np.ndarray  # CCW lower triangle then corresponding upper triangle
    boundaryFaces: np.ndarray  # quads; triangular end faces repeat last node
    metrics: dict
    @property
    def nodeCount(self): return len(self.points)
    def nodeCoordinates(self,ids): return self.points[ids]

    @classmethod
    def fromArrays(cls,points,prisms):
        p,e,b=_validatedArrays(points,prisms,'prism',3)
        return cls(p,e,b,{})





def _validatedArrays(points,cells,kind,dimension):
    """Small explicit mesh construction: no physical geometry or wall tags inferred."""
    from .topology import CellTopology
    from .quality import elementQuality,prismQuality
    p=np.array(points,dtype=float,copy=True); e=np.array(cells,copy=True)
    if p.ndim!=2 or p.shape[1]!=dimension or not np.isfinite(p).all(): raise ValueError('Invalid mesh coordinates')
    t=CellTopology.fromCells(e,kind,len(p)); q=prismQuality(p,e) if kind=='prism' else elementQuality(p,e)
    if np.any(q.get('minimumDeterminant',q['measure'])<=0): raise ValueError('Invalid cell orientation or measure')
    return p,e,t.faces[t.boundaryIds].copy()
