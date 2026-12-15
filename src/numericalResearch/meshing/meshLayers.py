"""Matching axial mesh layers and conforming prism connectivity."""
from dataclasses import dataclass
import numpy as np
from numericalResearch.geometry.geometryIO import geometryFingerprint
from .mesh import SectionMesh
from .quality import elementQuality
from .prisms import buildPrismMesh


@dataclass(frozen=True)
class MeshLayerStack:
    """Axial triangles with shared connectivity and one-to-one node addresses.

    Not a flow mesh. The volume is assembled from these same layer coordinates,
    never from separately triangulated sections.
    """
    geometry: object
    profile: object
    template: SectionMesh
    layers: tuple[SectionMesh, ...]

    @property
    def elevations(self):
        return np.array([layer.coordinate for layer in self.layers])

    def connect(self, *, minQuality=0., maxElements=2_000_000):
        """Connect matching triangles with positive-Jacobian linear wedges."""
        if len(self.layers) < 2 or np.any(np.diff(self.elevations) <= 0):
            raise ValueError("Require increasing axial layer coordinates")
        if self.template.cellCount*(len(self.layers)-1) > maxElements:
            raise MemoryError("Prism element budget exceeded")
        for layer in self.layers:
            layer.assertGeometry(self.geometry)
            if (layer.axis != "z" or layer.nodeCount != self.template.nodeCount
                or not np.array_equal(layer.cells, self.template.cells)):
                raise ValueError("Prism layers must share identical node connectivity")
        xyz = np.vstack([layer.nodeCoordinates(np.arange(layer.nodeCount)) for layer in self.layers])
        mesh = buildPrismMesh(self.profile, self.template, xyz, self.elevations, 0., dynamicWallTags=self.template.metrics.get('dynamicWallTags',False))
        mesh.metrics.update(requestedMinimumQuality=float(minQuality),qualityTargetMet=bool(mesh.metrics['minimumPrismQuality']>=minQuality))
        for key in ('requestedAxialStations','insertedAxialStations','sweepMethod','inflationMethod',
                    'ringDesign','coreQuality','gapTarget','coreSizeFactor',
                    'sectionMinimumQualities','intervalMinimumQualities','axialQualitySearch'):
            if key in self.template.metrics: mesh.metrics[key]=self.template.metrics[key]
        mesh.bindDomain(self.geometry)
        return mesh


def matchingLayers(geometry, profile, template, sections, z):
    """Create real triangular layer meshes from a single conforming sweep."""
    layers = []
    for xyz, elevation in zip(sections, z):
        p = xyz[:, :2].copy()
        q = elementQuality(p, template.cells)
        if np.any(q["measure"] <= 0):
            raise ValueError("Nonpositive triangle in axial layer")
        metrics = dict(template.metrics, meshArea=float(q["measure"].sum()),
                       minimumTriangleQuality=float(q["quality"].min()),
                       qualityP01=float(np.quantile(q["quality"], .01)),
                       qualityTargetMet=bool(q['quality'].min()>=template.metrics.get('requestedMinimumQuality',0.)))
        layer = SectionMesh(float(elevation), p, template.cells.copy(),
                            template.boundaryEdges.copy(), metrics)
        if template.metrics.get("dynamicWallTags",False):
            bd=template.boundaryEdges
            _,tags=profile.clearance(np.column_stack((p[bd].mean(axis=1),np.full(len(bd),elevation))))
            layer.bindSurfaces(profile.components,{c.name:bd[tags==c.name] for c in profile.components},approximate=True)
        else:
            layer.bindSurfaces(profile.components, {name: template.surface(name).facets
                               for name in template.surfaceNames}, approximate=True)
        layer.bindDomain(geometry)
        layers.append(layer)
    return MeshLayerStack(geometry, profile, template, tuple(layers))
