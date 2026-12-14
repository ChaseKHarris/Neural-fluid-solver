"""Nested Cartesian wedge refinement of a measured helical section.

The straight-sided 3D elements are integrated in ordinary physical Cartesian
coordinates. Refining both dimensions maintains element aspect ratios.
Boundary chords are retained, so this is a discretization refinement of
a fixed polygonal geometry, not an independent geometry-convergence study.
"""
from dataclasses import dataclass
import numpy as np
from .singleHelix import SingleHelixMeshSettings
from .mesh import SectionMesh
from .prisms import buildPrismMesh
from .quality import elementQuality
from numericalResearch.geometry.domainProfiles import bundleProfile

@dataclass(frozen=True)
class RefinedSingleHelixSettings:
    base: SingleHelixMeshSettings=SingleHelixMeshSettings()
    transverseLevels: int=1
    axialFactor: int=2
    minimumQuality: float=.3
    maxElements: int=150000

    def generate(self,geometry):
        from numericalResearch.solvers.helical import HelicalSection
        g=bundleProfile(geometry)
        if self.transverseLevels<0 or self.axialFactor<1:
            raise ValueError("Positive integer refinement required")
        base=self.base.generate(geometry)
        s=HelicalSection.fromMesh(base)
        intervals=(base.metrics["axialStations"]-1)*self.axialFactor
        for _ in range(self.transverseLevels):s=s.refine()
        if len(s.cells)*intervals>self.maxElements:raise ValueError("Mesh budget exceeded")
        q=elementQuality(s.points,s.cells)
        m=SectionMesh(0.,s.points,s.cells,s.edges,dict(inflationZones=[],coreElements=len(s.cells),minimumTriangleQuality=float(q["quality"].min())))
        m.bindSurfaces(g.components,{name:s.edges[s.tags==name] for name in ("pin","wire","duct")},approximate=True)
        z=np.linspace(0.,g.length,intervals+1);w=g.pins[0].wire
        def layer(zz):
            a=w.angle(zz)-w.angle(0.);c,sn=np.cos(a),np.sin(a)
            return np.column_stack((m.points@np.array([[c,sn],[-sn,c]]),np.full(m.nodeCount,zz)))
        mesh=buildPrismMesh(g,m,np.vstack([layer(zz) for zz in z]),z,self.minimumQuality)
        mesh.bindDomain(geometry)
        mesh.metrics.update(triangleMinimum=float(q["quality"].min()),transverseLevels=self.transverseLevels,axialFactor=self.axialFactor,basePrisms=base.cellCount,boundaryLayerQualified=False)
        return mesh
