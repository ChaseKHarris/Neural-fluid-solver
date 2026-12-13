"""Mesh identity and mesh-bound arrays; no physical equation or time integrator."""
from dataclasses import dataclass
import hashlib
import numpy as np


def meshFingerprint(mesh):
    """Hash ordered mesh data on demand; metrics and solver results excluded."""
    h=hashlib.sha256()
    def update(a,dtype):
        a=np.ascontiguousarray(a,dtype=dtype); h.update(str(a.shape).encode()); h.update(a.tobytes())
    h.update(mesh.cellType.encode()); h.update(str(mesh.geometryFingerprint).encode())
    # Structured voxel identity avoids materializing the full grid.
    if mesh.cellType=='hexahedron':
        for axis in (mesh.x,mesh.y,mesh.z): update(axis,'<f8')
        update(mesh.occupied,'u1')
    else:
        update(mesh.nodeCoordinates(np.arange(mesh.nodeCount)),'<f8'); update(mesh.cells,'<i8')
    for name in sorted(mesh.surfaceNames):
        h.update(name.encode()); h.update(b'\0'); update(mesh.surface(name).facets,'<i8')
    return h.hexdigest()


@dataclass(frozen=True)
class MeshField:
    """Nodal or cell data with explicit entity axis and originating mesh identity.

    Other axes may represent time, components or ensembles. Copies values so
    that changing the caller's array does not silently change the field.
    """
    meshId: str
    association: str
    values: np.ndarray
    entityAxis: int

    @classmethod
    def fromMesh(cls,mesh,values,association='node',entityAxis=-1):
        if association not in ('node','cell'): raise ValueError('Association must be node or cell')
        a=np.array(values,copy=True); count=mesh.nodeCount if association=='node' else mesh.cellCount
        if a.ndim==0 or not -a.ndim<=entityAxis<a.ndim or a.shape[entityAxis]!=count: raise ValueError('Field entity count mismatch')
        a.setflags(write=False); return cls(mesh.fingerprint(),association,a,entityAxis%a.ndim)

    def assertMesh(self,mesh):
        if self.meshId!=mesh.fingerprint(): raise ValueError('Field belongs to a different mesh')

    def onSurface(self,mesh,*components):
        self.assertMesh(mesh)
        if self.association!='node': raise ValueError('Surface extraction requires nodal data; cell-to-wall reconstruction is a solver responsibility')
        return mesh.surface(*components).values(self.values,self.entityAxis)
