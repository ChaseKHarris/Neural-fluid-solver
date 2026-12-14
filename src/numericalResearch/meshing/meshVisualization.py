"""Cell-associated mesh visualization, independent of generation."""
import numpy as np
from .quality import qualityDiagnostics, elementQuality


def plotMesh(mesh, *, mode="mesh", metric="quality", cmap="RdYlGn",
             vmin=None, vmax=None, colorbar=True, transparentAbove=None,
             alpha=1., edges=True, maxFaces=20000, layer=None):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from .plotting import plotVolumeMesh
    from .layerQuality import prismLayerQuality
    if mode not in ("mesh", "quality") or not 0 <= alpha <= 1 or maxFaces < 1:
        raise ValueError("Invalid plot mode, opacity or face budget")
    if transparentAbove is not None and (mode != "quality" or mesh.cellType not in ("prism", "tetrahedron") or layer is not None):
        raise ValueError("Transparency threshold requires 3D cell quality mode")
    if mesh.cellType == "hexahedron":
        if mode != "mesh":
            raise ValueError("Voxel quality is not implemented")
        return plotVolumeMesh(mesh, layer=layer)
    def normalization(values):
        lo = float(np.min(values)) if vmin is None else vmin
        hi = float(np.max(values)) if vmax is None else vmax
        if hi < lo:
            raise ValueError("vmax must be greater than or equal to vmin")
        return Normalize(lo, hi if hi > lo else lo + max(abs(lo), 1.)*1e-12)
    def legend(fig, ax, values, norm):
        if colorbar:
            sm = ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array(values)
            fig.colorbar(sm, ax=ax, label=metric)
    if mesh.cellType == "triangle" or layer is not None:
        if layer is not None:
            if mesh.cellType != "prism":
                raise ValueError("Layer plots require a prism sweep")
            data = prismLayerQuality(mesh, station=layer, metric="triangle")
            p, cells = data["points"], data["triangles"]
            d = elementQuality(p, cells)
            if metric == "sizeRatio":
                from .topology import simplexTopology, adjacentMeasureRatio
                _, a, b, _ = simplexTopology(cells, len(p))
                d[metric] = adjacentMeasureRatio(d["measure"], a, b)
            label = f"Axial mesh layer {layer} at z = {data['z']*1000:.3f} mm"
            axes = ("x", "y")
        else:
            p, cells = mesh.points, mesh.cells
            d = qualityDiagnostics(mesh) if mode == "quality" else {}
            label = f"Mesh {'layer' if mesh.axis == 'z' else 'section'} at {mesh.axis} = {mesh.coordinate*1000:.3f} mm"
            axes = tuple(a for a in "xyz" if a != mesh.axis)
        if len(cells) > maxFaces:
            raise ValueError("Triangle plot exceeds maxFaces")
        fig, ax = plt.subplots(figsize=(7, 6))
        pc = PolyCollection(p[cells]*1000, facecolors="none",
                            edgecolors="#334155" if edges else "none", linewidths=.35)
        if mode == "quality":
            values = d[metric]
            norm = normalization(values)
            pc.set_facecolor(plt.get_cmap(cmap)(norm(values)))
            pc.set_alpha(alpha)
            legend(fig, ax, values, norm)
        ax.add_collection(pc)
        ax.autoscale()
        ax.set(aspect="equal", xlabel=axes[0]+" (mm)", ylabel=axes[1]+" (mm)", title=label)
        return fig

    topo = mesh.faceTopology()
    if mode == "mesh":
        ids = topo.boundaryIds
        faces = topo.faces[ids]
        colors = "#a7c9d9"
    else:
        values = qualityDiagnostics(mesh)[metric]
        if transparentAbove is None:
            ids = topo.boundaryIds
            faces = topo.faces[ids]
            faceValues = values[topo.owner[ids]]
        else:
            selected = values < transparentAbove
            # Keep the outer faces of the selected cell complex, including
            # interfaces against omitted high-quality cells.
            owner = topo.owner
            neighbor = topo.neighbor
            other = np.zeros(len(owner), dtype=bool)
            internal = neighbor >= 0
            other[internal] = selected[neighbor[internal]]
            ids = np.flatnonzero(selected[owner] != other)
            faces = topo.faces[ids]
            faceValues = values[np.where(selected[owner[ids]], owner[ids], neighbor[ids])]
        if not len(faces):
            fig = plt.figure(figsize=(8,6))
            ax = fig.add_subplot(111, projection="3d")
            ax.set_title("No cells below transparency threshold")
            norm = normalization(values)
            legend(fig, ax, values, norm)
            return fig
        norm = normalization(faceValues)
        colors = plt.get_cmap(cmap)(norm(faceValues))
    if len(faces) > maxFaces:
        raise ValueError("3D plot exceeds maxFaces; filter quality or select a layer")
    points = mesh.nodeCoordinates(faces.ravel()).reshape(*faces.shape, 3)*1000
    fig = plt.figure(figsize=(9, 7))
    ax = fig.add_subplot(111, projection="3d")
    ax.add_collection3d(Poly3DCollection(points, facecolors=colors,
                        edgecolors="#334155" if edges else "none",
                        linewidths=.25, alpha=alpha))
    allPoints = mesh.points*1000
    ax.auto_scale_xyz(*allPoints.T)
    ax.set_box_aspect(np.maximum(np.ptp(allPoints, axis=0), 1e-9))
    ax.set(xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)",
           title="Mesh" if mode == "mesh" else f"Cell {metric}")
    if mode == "quality":
        legend(fig, ax, faceValues, norm)
    return fig
