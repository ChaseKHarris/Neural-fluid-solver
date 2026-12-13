"""Mesh-owned surface associations; geometry stays immutable across refinement runs."""
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np

@dataclass(frozen=True)
class SurfaceSelection:
    names: tuple[str,...]
    facets: np.ndarray  # global mesh node indices, fluid-facing edges/quads
    nodeIds: np.ndarray
    coordinates: np.ndarray  # corresponding xyz coordinates [m]
    nodeCount: int  # global nodal array size, including inactive background nodes for voxels
    approximate: bool

    def values(self, nodalValues, nodeAxis=-1):
        """Extract scalar/vector/time-dependent nodal results; field must belong to this mesh."""
        a=np.asarray(nodalValues)
        if a.ndim==0 or a.shape[nodeAxis]!=self.nodeCount: raise ValueError('Expected global nodal field from this mesh')
        return np.take(a,self.nodeIds,axis=nodeAxis)

class SurfaceMesh:
    """Common mesh query interface; no generator or solver state.

    Geometry and mesh provenance are separate. Topology is calculated on demand
    because numerical arrays remain publicly editable.
    """
    geometryFingerprint = None

    @property
    def cellCount(self): return len(self.cells)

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

    @property
    def surfaceNames(self): return tuple(getattr(self,'_surfaceFacets',{}))

    def surface(self,*components):
        """Select one or multiple component objects/IDs. Shared nodes are deduplicated."""
        names=[]
        for c in components:
            name=c if isinstance(c,str) else c.name
            if name not in self.surfaceNames: raise KeyError(f'Unknown surface {name}')
            if not isinstance(c,str) and self._surfaceComponents.get(name)!=c: raise ValueError('Component does not match mesh geometry')
            if name not in names: names.append(name)
        if not names: raise ValueError('Select at least one surface')
        facets=np.concatenate([self._surfaceFacets[n] for n in names]); ids=np.unique(facets); xyz=self.nodeCoordinates(ids)
        for a in (facets,ids,xyz): a.setflags(write=False)
        return SurfaceSelection(tuple(names),facets,ids,xyz,self.nodeCount,self._approximateSurfaces)


def bindSectionSurfaces(mesh,geometry,chordTolerance):
    if not hasattr(geometry,'boundaryOwners'): return
    tags=geometry.boundaryOwners(mesh.points[mesh.boundaryEdges].mean(axis=1),mesh.coordinate,chordTolerance)
    mesh.bindSurfaces(geometry.components,{c.name:mesh.boundaryEdges[tags==c.name] for c in geometry.components})


def bindVoxelSurfaces(mesh,geometry):
    """Tag active/inactive interfaces by excluded neighbor center; crop faces separate.
    These are staircase surface associations, NOT exact physical wall projections.
    """
    if not hasattr(geometry,'solidOwners'): return
    mask=mesh.occupied; nz,ny,nx=mask.shape; gx=len(mesh.x); gl=gx*len(mesh.y)
    X=(mesh.x[:-1]+mesh.x[1:])/2; Y=(mesh.y[:-1]+mesh.y[1:])/2; Z=(mesh.z[:-1]+mesh.z[1:])/2
    names=[c.name for c in geometry.components]+['inlet','outlet','crop']; pieces={n:[] for n in names}
    # Local hex order: bottom (0,1,2,3), top (4,5,6,7).
    directions=[(0,-1,[0,3,2,1]),(0,1,[4,5,6,7]),(1,-1,[0,1,5,4]),(1,1,[3,7,6,2]),(2,-1,[0,4,7,3]),(2,1,[1,2,6,5])]
    bounds=geometry.bounds
    axes=(mesh.z,mesh.y,mesh.x); lo=(bounds[2],bounds[1],bounds[0]); hi=(bounds[5],bounds[4],bounds[3]); limits=(nz,ny,nx)
    for axis,sign,face in directions:
        neighbor=np.zeros_like(mask); dst=[slice(None)]*3; src=dst.copy()
        dst[axis]=slice(0,-1) if sign==1 else slice(1,None); src[axis]=slice(1,None) if sign==1 else slice(0,-1)
        neighbor[tuple(dst)]=mask[tuple(src)]
        k,j,i=np.nonzero(mask & ~neighbor); idx=[k,j,i]; other=idx[axis]+sign; outside=(other<0)|(other>=limits[axis])
        ids=np.full(len(k),'',dtype=f'U{max(map(len,names))}'); onPhysical=np.isclose(axes[axis][0 if sign<0 else -1],lo[axis] if sign<0 else hi[axis],rtol=0,atol=1e-12)
        if axis==0:
            ids[outside]=('inlet' if sign<0 else 'outlet') if onPhysical else 'crop'
        else:
            ids[outside]=geometry.duct.name if onPhysical else 'crop'
        inside=~outside; kk=k.copy(); jj=j.copy(); ii=i.copy(); [kk,jj,ii][axis][inside]=other[inside]
        for zIndex in np.unique(kk[inside]):
            select=inside&(kk==zIndex); xy=np.column_stack((X[ii[select]],Y[jj[select]])); ids[select]=geometry.solidOwners(xy,Z[zIndex])
        if np.any(ids==''): raise RuntimeError('Unclassified voxel interface')
        a=k*gl+j*gx+i; hexes=np.column_stack((a,a+1,a+gx+1,a+gx,a+gl,a+gl+1,a+gl+gx+1,a+gl+gx))[:,face]
        for n in np.unique(ids): pieces[n].append(hexes[ids==n])
    mesh.bindSurfaces(geometry.components,{n:np.concatenate(p) if p else np.empty((0,4),int) for n,p in pieces.items()},approximate=True)
