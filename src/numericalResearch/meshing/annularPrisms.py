"""Straight circular annulus mesh generation."""
import numpy as np
from .mesh import SectionMesh, PrismMesh

def annularPrisms(innerRadius: float, outerRadius: float, length: float, radialCells: int, angularCells: int, axialCells: int) -> tuple[PrismMesh, SectionMesh, np.ndarray]:
    """Return a straight annular prism mesh, section mesh and axial stations."""
    a, b = innerRadius, outerRadius
    nr, nt, nz = radialCells, angularCells, axialCells
    if not 0 < a < b or length <= 0 or min(nr, nz) < 1 or nt < 3:
        raise ValueError('Invalid annulus dimensions or subdivisions')
    # Generate the transverse triangles and sweep them along z.
    radii=np.linspace(a,b,nr+1)
    angles=np.linspace(0,2*np.pi,nt,endpoint=False)
    xy=np.array([(r*np.cos(t),r*np.sin(t)) for r in radii for t in angles])
    idx=lambda i,j:i*nt+j%nt
    tri=np.array([(idx(i,j),idx(i+1,j),idx(i+1,j+1)) for i in range(nr) for j in range(nt)]+[(idx(i,j),idx(i+1,j+1),idx(i,j+1)) for i in range(nr) for j in range(nt)],int)
    sec=SectionMesh.fromArrays(xy,tri)
    inner=np.array([(idx(0,j),idx(0,j+1)) for j in range(nt)])
    outer=np.array([(idx(nr,j+1),idx(nr,j)) for j in range(nt)])
    sec.bindSurfaces((),{'inner':inner,'outer':outer})
    n=sec.nodeCount
    z=np.linspace(0,length,nz+1)
    points=np.vstack([np.column_stack((xy,np.full(n,t))) for t in z])
    cells=np.vstack([np.column_stack((tri+k*n,tri+(k+1)*n)) for k in range(nz)])
    m=PrismMesh.fromArrays(points,cells)
    # Construct named side faces from the section edges.
    def sides(edges: np.ndarray) -> np.ndarray:
        return np.array([(a+k*n,b+k*n,b+(k+1)*n,a+(k+1)*n) for k in range(nz) for a,b in edges])
    inlet=np.column_stack((tri,tri[:,2]))
    m.bindSurfaces((),{'inner':sides(inner),'outer':sides(outer),'inlet':inlet,'outlet':inlet+nz*n})
    m.sectionMesh = sec
    m.axialStations = z
    return m,sec,z

