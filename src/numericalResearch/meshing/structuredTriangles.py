"""Rectangular triangular mesh generation with named physical boundaries."""
import numpy as np
from .mesh import SectionMesh


def rectangleTriangles(width: float, height: float, cellsX: int, cellsY: int) -> SectionMesh:
    """Generate a conforming rectangle, two triangles per logical cell."""
    if min(width, height) <= 0 or min(cellsX, cellsY) < 2:
        raise ValueError("Positive dimensions and at least two cells per axis required")

    # Coordinates and oriented connectivity.
    x, y = np.meshgrid(np.linspace(0, width, cellsX + 1), np.linspace(0, height, cellsY + 1))
    points = np.column_stack((x.ravel(), y.ravel()))
    stride = cellsX + 1
    a = np.arange((cellsX + 1) * (cellsY + 1)).reshape(cellsY + 1, cellsX + 1)[:-1, :-1].ravel()
    cells = np.vstack((np.column_stack((a, a + 1, a + stride + 1)), np.column_stack((a, a + stride + 1, a + stride))))
    mesh = SectionMesh.fromArrays(points, cells)

    # Bind physical surface names; boundary conditions belong to the caller.
    edges = mesh.boundaryEdges
    mid = points[edges].mean(axis=1)
    mesh.bindSurfaces((), {
        "left": edges[mid[:, 0] == 0],
        "right": edges[mid[:, 0] == width],
        "bottom": edges[mid[:, 1] == 0],
        "top": edges[mid[:, 1] == height],
    })
    return mesh
