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
from .quality import elementQuality, prismQuality
from numericalResearch.geometry.domainProfiles import bundleProfile

@dataclass(frozen=True)
class RefinedSingleHelixSettings:
    base: SingleHelixMeshSettings=SingleHelixMeshSettings()
    transverseLevels: int=1
    axialFactor: int=2
    minimumQuality: float=.3
    maxElements: int=150000
    projectBoundary: bool=False
    optimizeAxial: bool=False

    def generate(self,geometry):
        from numericalResearch.solvers.helical import HelicalSection
        g=bundleProfile(geometry)
        if self.transverseLevels<0 or self.axialFactor<1:
            raise ValueError("Positive integer refinement required")
        base=self.base.generate(geometry)
        s=HelicalSection.fromMesh(base)
        intervals=(base.metrics["axialStations"]-1)*self.axialFactor
        # Preserve a known valid section topology while refining. Project only
        # edges whose two endpoints are demonstrably on the same exact circle.
        # Tangent bridges and chord subdivisions are not guessed or relabelled.
        projected=0; projectionBlends=[]
        for _ in range(self.transverseLevels):
            fine=s.refine()
            if self.projectBoundary:
                pin=g.pins[0]; wire=pin.wire
                circles={"pin":(np.asarray(pin.center),pin.radius),
                         "wire":(np.asarray(wire.center(pin,0.)),wire.diameter/2),
                         "duct":(np.zeros(2),g.duct.size)}
                points=fine.points.copy()
                mid=fine.edges[:len(s.edges),1]
                for tag,(center,radius) in circles.items():
                    endpoints=s.points[s.edges]-center
                    on=np.all(np.abs(np.linalg.norm(endpoints,axis=2)-radius)<1e-10,axis=1)
                    ids=mid[(s.tags==tag)&on]
                    delta=points[ids]-center
                    points[ids]=center+radius*delta/np.linalg.norm(delta,axis=1)[:,None]
                    projected+=len(ids)
                # Backtrack the geometric perturbation rather than accept
                # low-quality or inverted cells. Zero means the original
                # polygon is retained at this level and is explicitly reported.
                for blend in (1.,.75,.5,.25,.125,0.):
                    trial=fine.points+blend*(points-fine.points)
                    try:
                        candidate=HelicalSection(trial,fine.cells,fine.edges,fine.tags)
                    except ValueError:
                        continue
                    if elementQuality(candidate.points,candidate.cells)["quality"].min()>=max(.34,self.minimumQuality):
                        fine=candidate;projectionBlends.append(blend);break
                else:
                    raise RuntimeError("No curved boundary refinement passes triangle quality")
            s=fine
        if self.optimizeAxial:
            n=len(s.points);w=g.pins[0].wire
            wedge=np.column_stack((s.cells,s.cells+n))
            best=None; audit=[]
            for count in sorted(set(int(np.ceil(intervals*f)) for f in (1.,1.1,1.25,1.5,1.75,2.))):
                if count*len(s.cells)>self.maxElements:continue
                dz=g.length/count; a=w.angle(dz)-w.angle(0.)
                c,sn=np.cos(a),np.sin(a)
                points=np.vstack((np.column_stack((s.points,np.zeros(n))),
                    np.column_stack((s.points@np.array([[c,sn],[-sn,c]]),np.full(n,dz)))))
                quality=prismQuality(points,wedge)
                qmin=float(quality["quality"].min())
                audit.append(dict(intervals=count,minQuality=qmin,cells=count*len(s.cells)))
                if qmin>=self.minimumQuality and quality["minimumDeterminant"].min()>0:
                    best=count;break
            if best is None:raise RuntimeError(f"No nested axial candidate passes quality/budget: {audit}")
            intervals=best
        else:audit=[]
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
        mesh.metrics.update(triangleMinimum=float(q["quality"].min()),transverseLevels=self.transverseLevels,axialFactor=self.axialFactor,basePrisms=base.cellCount,boundaryLayerQualified=False,
            projectedArcMidpoints=int(projected),arcProjectionBlends=projectionBlends,axialRefinementSearch=audit,
            geometryRefinement='analytic circle midpoints; original bridge/chord segments retained' if self.projectBoundary else 'fixed polygonal section')
        return mesh
