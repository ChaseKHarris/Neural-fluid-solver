"""Gap-counted staggered annulus with a rigid screw sweep.

Radial rows stretch with the physical gap. Near-wall spacing is a radial
target, with explicit quality-preserving relaxation, not exact wall-normal
inflation. All stations share connectivity; only one section is meshed.
"""
from dataclasses import dataclass
import numpy as np
from .qualityRadial import RingPlan,_diagonalQuality
from .radialPrisms import _radialProfile
from .quality import elementQuality,prismQuality
from .mesh import SectionMesh
from .prisms import buildPrismMesh
from .topology import simplexTopology
from .inflation import InflationZone
from numericalResearch.geometry.domainProfiles import bundleProfile


@dataclass(frozen=True)
class GapSingleHelixSettings:
    gapTarget: int=6
    angularPoints: int=96
    axialSpacing: float=.0007
    pinInflationThickness: float=.00012
    wireInflationThickness: float=.00005
    inflationLayers: int=3
    growth: float=1.35
    chordTolerance: float=20e-6
    minQuality: float=.30
    maxElements: int=900_000

    def generate(self,geometry):
        g=bundleProfile(geometry)
        if len(g.pins)!=1 or g.pins[0].center!=(0.,0.) or g.duct.shape!="circle" or not g.pins[0].wire:
            raise ValueError("Requires centered wrapped pin and circular duct")
        if self.gapTarget<2 or self.inflationLayers<1 or min(self.axialSpacing,self.pinInflationThickness,self.wireInflationThickness,self.chordTolerance)<=0:
            raise ValueError("Invalid single-pin gap settings")
        pin=g.pins[0];w=pin.wire
        zones=tuple(InflationZone.fromThickness(name,thickness,self.inflationLayers,self.growth)
                    for name,thickness in ((pin.name,self.pinInflationThickness),(w.name,self.wireInflationThickness)))
        profile=_radialProfile(pin,0.,self.chordTolerance)
        rows=max(self.gapTarget,self.inflationLayers+1)
        best=None; audit=[]
        # Search angular and axial counts together. The optimum is the
        # lowest-volume-cell feasible candidate, with a modest inflation bias.
        for N in sorted(set(int(np.ceil(self.angularPoints*f/8))*8 for f in (1,1.25,1.5,2,2.5,3,4))):
            for exponent in (.8,1.,1.2):
                plan=RingPlan(pin,profile,g.duct.size,N,rows,zones,0.,0.,self.chordTolerance,exponent)
                base=plan.coords([0.],blend=0.)
                exact=plan.coords([0.],blend=1.)
                for blend in (1.,.75,.5,.25,.125,0.):
                    rings=base+blend*(exact-base)
                    if float(_diagonalQuality(rings).min())<self.minQuality:continue
                    xy=rings[0].reshape(-1,2)
                    conn=[]
                    for j in range(rows):
                        a=np.arange(j*N,(j+1)*N); b=a+N
                        aa=np.roll(a,-1);bb=np.roll(b,-1)
                        conn.extend((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))) if (j-rows)%2==1
                            else (np.column_stack((a,b,aa)),np.column_stack((b,bb,aa))))
                    tri=np.vstack(conn); n=len(xy)
                    wedge=np.column_stack((tri,tri+n))
                    minimum=max(1,int(np.ceil(g.length/self.axialSpacing)))
                    # Axial aspect ratio can improve or deteriorate as dz
                    # changes; evaluate the actual physical swept wedge.
                    counts=sorted(set(int(np.ceil(minimum*f)) for f in (1,1.5,2,3,4,6,8)))
                    for slabs in counts:
                        cells=slabs*len(tri)
                        if cells>self.maxElements or (best is not None and cells>=best[0]*(1+.25*(1-blend))):continue
                        dz=g.length/slabs;a=w.angle(dz)-w.angle(0.)
                        c,s=np.cos(a),np.sin(a)
                        xyz=np.vstack((np.column_stack((xy,np.zeros(n))),
                            np.column_stack((xy@np.array([[c,s],[-s,c]]),np.full(n,dz)))))
                        q=prismQuality(xyz,wedge); qmin=float(q["quality"].min())
                        audit.append(dict(angularPoints=N,rows=rows,blend=blend,intervals=slabs,cells=cells,minQuality=qmin))
                        if qmin>=self.minQuality and q["minimumDeterminant"].min()>0:
                            score=cells*(1+.25*(1-blend))
                            if best is None or score<best[0]:best=(score,xy,tri,slabs,plan,blend)
                            break
                    if best is not None and best[4] is plan:break
        if best is None:raise RuntimeError(f"No gap-counted annulus satisfies mesh quality and budget; evaluated {len(audit)} swept candidates")
        _,xy,tri,slabs,plan,blend=best;plan.blend=blend
        bd,_,_,nc=simplexTopology(tri,len(xy))
        if nc!=1:raise RuntimeError("Disconnected gap-counted section")
        _,tags=g.clearance(np.column_stack((xy[bd].mean(axis=1),np.zeros(len(bd)))))
        _,stats=plan.coords([0.],withStats=True)
        inflation=[dict(requestedSurface=z.surface,layers=z.layers,firstHeight=z.firstHeight,
            totalThickness=float(z.distances[-1]),growth=z.growth,retainedInflationBlend=blend,
            ranges=[],**stats.get(z.surface,{})) for z in zones]
        section=SectionMesh(0.,xy,tri,bd,dict(inflationZones=inflation,coreElements=0,
            minimumTriangleQuality=float(elementQuality(xy,tri)["quality"].min())))
        section.bindSurfaces(g.components,{c.name:bd[tags==c.name] for c in g.components},approximate=True)
        z=np.linspace(0.,g.length,slabs+1)
        def layer(zz):
            a=w.angle(zz)-w.angle(0.);c,s=np.cos(a),np.sin(a)
            return np.column_stack((xy@np.array([[c,s],[-s,c]]),np.full(len(xy),zz)))
        mesh=buildPrismMesh(g,section,np.vstack([layer(zz) for zz in z]),z,self.minQuality)
        mesh.bindDomain(geometry)
        mesh.metrics.update(gapTarget=self.gapTarget,radialRows=plan.rows,angularPoints=plan.count,
            radialInflation=True,boundaryLayerQualified=False,meshSearch=audit,
            geometryRefinement="ray-sampled analytic contour polygon; rigid screw sweep")
        return mesh
