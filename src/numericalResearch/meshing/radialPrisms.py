"""Periodic star-shaped pin neighborhoods with fixed angular node correspondence.

The rotating wire changes radial wall location, not the node angular address.
Requires disjoint circular support neighborhoods and star-shaped transverse
solids. Layers are radial (not wall-normal); physical wall tags can vary axially.
"""
from dataclasses import dataclass, field
from numbers import Integral
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from .inflation import InflationZone
from .fittedSection import meshFittedSection, PolygonCoreDomain
from .mesh import SectionMesh
from .quality import elementQuality
from .topology import simplexTopology
from .prisms import buildPrismMesh
from .seeds import BundleSeeds
from .settings import RefinementSettings
from numericalResearch.geometry.geometryIO import geometryFingerprint


def _radialProfile(pin,z,tol):
    poly=sh.orient_polygons(pin.solidSection(z,tol)); p=np.asarray(poly.exterior.coords)[:-1]-pin.center
    b=np.roll(p,-1,axis=0); cross=p[:,0]*b[:,1]-p[:,1]*b[:,0]
    if np.any(cross<=0): raise ValueError('Pin/wire contour is not strictly star-shaped about pin center')
    theta=np.mod(np.arctan2(p[:,1],p[:,0]),2*np.pi); order=np.argsort(theta); return theta[order],p[order]


def _rayRadius(theta,profile):
    a,p=profile; t=np.mod(theta,2*np.pi); i=(np.searchsorted(a,t,side='right')-1)%len(a); j=(i+1)%len(a)
    u=np.column_stack((np.cos(t),np.sin(t))); edge=p[j]-p[i]; return (p[i,0]*edge[:,1]-p[i,1]*edge[:,0])/(u[:,0]*edge[:,1]-u[:,1]*edge[:,0])


@dataclass(frozen=True)
class RadialPrismMesher:
    seeds: BundleSeeds = field(default_factory=lambda: BundleSeeds(wireBias=1.))
    zones: tuple[InflationZone,...] = ()
    refinement: RefinementSettings = field(default_factory=RefinementSettings)
    chordTolerance: float = 5e-6
    angularPoints: int = 96
    radialCells: int = 4
    supportFraction: float = .5
    optimizeDiagonals: bool = True
    interiorPattern: str = "triangular"

    def __post_init__(self):
        object.__setattr__(self,'zones',tuple(self.zones))
        if self.seeds.wireBias!=1: raise ValueError("Periodic radial mesh uses uniform angular rays; set wireBias=1")
        if not isinstance(self.angularPoints,Integral) or self.angularPoints<8 or not isinstance(self.radialCells,Integral) or self.radialCells<1 or not 0<self.supportFraction<1 or self.chordTolerance<=0: raise ValueError('Invalid radial sweep settings')

    def _template(self,g,z):
        if any(p.wire and p.wire.secondaryJunctionFill for p in g.pins): raise ValueError('Radial sweep requires isolated contours')
        h=self.seeds.fluidSpacing(g); duct=g.duct.section(self.chordTolerance); centers=np.array([p.center for p in g.pins]); reach=np.array([p.radius+(p.wire.protrusion if p.wire else 0.) for p in g.pins]); groups=[]; selected={}
        if self.seeds.surfaceSeeds:
            duct = sh.segmentize(duct, self.seeds.ductSpacing(g.duct, h))
        for zone in self.zones:
            found=[p for p in g.pins if zone.surface in (p.name,p.wire.name if p.wire else '')]
            if len(found)!=1 or found[0].name in selected: raise ValueError('Radial inflation requires distinct pin/wire contours')
            selected[found[0].name]=zone
        for i,p in enumerate(g.pins):
            distances=np.linalg.norm(centers-centers[i],axis=1); distances[i]=np.inf
            limit=min(distances.min()/2,duct.boundary.distance(sh.Point(p.center)))
            if limit<=reach[i]: raise ValueError('No disjoint circular support neighborhood')
            radius=reach[i]+self.supportFraction*(limit-reach[i]); n=max(self.angularPoints,self.seeds.seedFor(p.name).circumferentialPoints or self.seeds.pinCircumferentialPoints)
            pinSeed = self.seeds.seedFor(p.name)
            if pinSeed.surfaceSpacing is not None:
                n = max(n, int(np.ceil(2*np.pi*radius/pinSeed.surfaceSpacing)))
            # Uniform rays cannot follow a moving bias. Wire circumference sets a global density floor.
            if p.wire:
                wireSeed = self.seeds.seedFor(p.wire.name)
                count = wireSeed.circumferentialPoints or self.seeds.wireCircumferentialPoints
                n = max(n, int(np.ceil(2*radius/p.wire.diameter*count)))
                if wireSeed.surfaceSpacing is not None:
                    n = max(n, int(np.ceil(2*np.pi*radius/wireSeed.surfaceSpacing)))
            zone=selected.get(p.name)
            if zone: n=max(n,int(np.ceil(2*np.pi*radius/zone.tangentialSpacing)))
            theta=np.arange(n)*2*np.pi/n; ring=centers[i]+radius*np.column_stack((np.cos(theta),np.sin(theta))); groups.append((p,radius,ring,zone))
        core=Polygon(duct.exterior.coords,[ring for _,_,ring,_ in groups])
        if not core.is_valid: raise ValueError('Support neighborhoods intersect')
        m=meshFittedSection(PolygonCoreDomain(g,core),z,h,self.chordTolerance,preserveBoundarySeeds=True,interiorPattern=self.interiorPattern,refinementIterations=self.refinement.iterations,refinementOptions=self.refinement.options())
        points=m.points.copy(); e=[m.triangles]; motion=[]; wallEdges=[]; ranges=[]; strips=[]; count=len(m.triangles)
        for pin,radius,ring,zone in groups:
            # Recover actual core interface order, including any inserted points.
            line=sh.LineString(np.vstack((ring,ring[0]))); bd=m.boundaryEdges; mid=points[bd].mean(axis=1); edges=bd[sh.distance(sh.points(mid),line)<1e-9]; ids=np.unique(edges)
            delta=points[ids]-pin.center; theta=np.arctan2(delta[:,1],delta[:,0]); order=np.argsort(theta); ids=ids[order]; theta=theta[order]; rOuter=np.linalg.norm(points[ids]-pin.center,axis=1); u=np.column_stack((np.cos(theta),np.sin(theta))); profile=_radialProfile(pin,z,self.chordTolerance); rWall=_rayRadius(theta,profile)
            if np.any(rOuter<=rWall): raise ValueError('Wall outside radial support')
            H=0. if zone is None else zone.distances[-1]
            if np.min(rOuter)- (pin.radius+(pin.wire.protrusion if pin.wire else 0.))<=H: raise ValueError('Radial inflation exceeds support clearance')
            levels=[]
            if zone: levels.extend(('layer',float(t)) for t in zone.distances)
            else: levels.append(('layer',0.))
            levels.extend(('core',float(t)) for t in np.arange(1,self.radialCells)/self.radialCells)
            ringIds=[]
            for kind,v in levels:
                r=rWall+v if kind=='layer' else rWall+H+v*(rOuter-rWall-H)
                idx=np.arange(len(points),len(points)+len(ids)); points=np.vstack((points,np.asarray(pin.center)+r[:,None]*u)); ringIds.append(idx)
            ringIds.append(ids); starts=[]
            for k,(a,b) in enumerate(zip(ringIds,ringIds[1:])):
                aa=np.roll(a,-1); bb=np.roll(b,-1); tri=np.vstack((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))))
                if np.any(elementQuality(points,tri)['measure']<=0): raise RuntimeError('Invalid radial strip')
                e.append(tri)
                alternate=np.vstack((np.column_stack((a,b,aa)),np.column_stack((b,bb,aa))))
                strips.append((count,len(a),alternate))
                if zone and k<zone.layers: starts.append(dict(layer=k+1,start=count,stop=count+len(tri),height=float(zone.distances[k+1]-zone.distances[k])))
                count+=len(tri)
            if zone: ranges.append(dict(requestedSurface=zone.surface,contour=pin.name,firstHeight=zone.firstHeight,layers=zone.layers,growth=zone.growth,totalThickness=float(H),ranges=starts))
            wallEdges.append(np.column_stack((ringIds[0],np.roll(ringIds[0],-1)))); motion.append((pin,theta,u,rOuter,profile,H,levels,ringIds[:-1]))
        e=np.vstack(e); bd,_,_,nc=simplexTopology(e,len(points))
        if nc!=1 or np.any(elementQuality(points,e)['measure']<=0): raise RuntimeError('Radial section invalid')
        xyz=np.column_stack((points[bd].mean(axis=1),np.full(len(bd),z))); _,tags=g.clearance(xyz); q=elementQuality(points,e)
        metrics=dict(nodes=len(points),triangles=len(e),minimumTriangleQuality=float(q['quality'].min()),qualityP01=float(np.quantile(q['quality'],.01)),meshArea=float(q['measure'].sum()),connectedComponents=nc,inflationZones=ranges,coreElements=len(m.triangles),coreRefinementHistory=m.metrics.get('refinementHistory',[]),angularCounts={p.name:len(theta) for p,theta,*_ in motion},radialCells=self.radialCells,transverseSpacing=h)
        s=SectionMesh(z,points,e,bd,metrics); s.bindSurfaces(g.components,{c.name:bd[tags==c.name] for c in g.components},approximate=True); s.geometryFingerprint=geometryFingerprint(g); return s,motion,strips

    def section(self,g,coordinate=0.):
        s,_,strips=self._template(g,coordinate)
        if self.optimizeDiagonals:
            from .triangleOptimization import optimizeStripDiagonals
            s.triangles,count=optimizeStripDiagonals(s.points[None],s.triangles,strips)
            q=elementQuality(s.points,s.triangles)['quality']; s.metrics.update(minimumTriangleQuality=float(q.min()),qualityP01=float(np.quantile(q,.01)),optimizedStripDiagonals=count)
        return s

    def volume(self,g,zRange=None,minQuality=0.,maxElements=2_000_000,period=None,gapCheckStations=3):
        if not isinstance(gapCheckStations,Integral) or gapCheckStations<0: raise ValueError("Invalid gap audit count")
        z0,z1=(0.,g.length) if zRange is None else zRange
        if not 0<=z0<z1<=g.length: raise ValueError('Invalid axial range')
        s,motion,strips=self._template(g,z0); n=s.nodeCount
        repeats=1
        if period is not None:
            if not np.isfinite(period) or period<=0: raise ValueError('Positive period required')
            repeats=int(round((z1-z0)/period))
            if repeats<1 or abs(repeats*period-(z1-z0))>1e-12 or any(p.wire and abs(period/p.wire.pitchLength-round(period/p.wire.pitchLength))>1e-10 for p in g.pins): raise ValueError('Span and wire pitches must match integral periods')
        unitEnd=z0+(z1-z0)/repeats
        unitZ=np.linspace(z0,unitEnd,self.seeds.forSpan(g, unitEnd-z0).axialPlanes); nz=(len(unitZ)-1)*repeats
        if s.cellCount*nz>maxElements: raise MemoryError('Prism element budget exceeded')
        sections=[]; stats=[]
        for zz in unitZ:
            points=s.points.copy()
            for pin,theta,u,outer,profile,H,levels,ids in motion:
                angle=0. if pin.wire is None else pin.wire.angle(zz)-pin.wire.angle(z0)
                if abs(angle/(2*np.pi)-round(angle/(2*np.pi)))<1e-12: angle=0.
                wall=_rayRadius(theta-angle,profile)
                for (kind,v),ind in zip(levels,ids):
                    r=wall+v if kind=='layer' else wall+H+v*(outer-wall-H); points[ind]=np.asarray(pin.center)+r[:,None]*u
            q=elementQuality(points,s.triangles)
            if np.any(q['measure']<=0): raise RuntimeError('Radial mapping inverted a section')
            sections.append(np.column_stack((points,np.full(n,zz))))
        # Evaluate each possible strip diagonal over every station before connecting planes.
        flips=0
        if self.optimizeDiagonals:
            from .triangleOptimization import optimizeStripDiagonals
            s.triangles,flips=optimizeStripDiagonals(np.asarray(sections)[:,:,:2],s.triangles,strips)
        if repeats>1:
            if not np.array_equal(sections[0][:,:2],sections[-1][:,:2]): raise RuntimeError('Periodic unit seam mismatch')
            base=sections; sections=[*base]
            for k in range(1,repeats):
                for section in base[1:]:
                    q=section.copy(); q[:,2]+=k*(unitEnd-z0); sections.append(q)
        z=np.array([q[0,2] for q in sections]); z[-1]=z1; sections[-1][:,2]=z1
        for section in sections:
            q=elementQuality(section[:,:2],s.triangles)['quality']; stats.append(dict(z=float(section[0,2]),minimumQuality=float(q.min()),qualityP01=float(np.quantile(q,.01))))
        m=buildPrismMesh(g,s,np.vstack(sections),z,minQuality,dynamicWallTags=True)
        m.geometryFingerprint=geometryFingerprint(g); m.metrics.update(method='periodic_radial_prism',sectionQuality=stats,angularCounts=s.metrics['angularCounts'],radialCells=self.radialCells,transverseSpacing=s.metrics['transverseSpacing'],coreRefinementHistory=s.metrics['coreRefinementHistory'],radialLayerThickness=True,optimizedStripDiagonals=flips,periodRepeats=repeats,unitAxialPlanes=len(unitZ),coreElementsDefinition="stationary exterior core only")
        from .seeds import resolvedGapCounts
        audits=[]
        if gapCheckStations:
            for i in np.unique(np.rint(np.linspace(0,len(unitZ)-1,min(gapCheckStations,len(unitZ)))).astype(int)):
                zz=float(z[i]); _,gaps=self.seeds.gapSites(g,zz,g.section(zz,self.chordTolerance),self.chordTolerance)
                resolvedGapCounts(sections[i][:,:2],s.triangles,gaps)
                audits.append(dict(station=int(i),z=zz,probeCount=len(gaps),targetsMet=sum(x['resolvedIntervals']>=x['targetCells'] for x in gaps),gaps=gaps))
        m.metrics['gapStationChecks']=audits
        return m

def radialMeshLayers(g, seeds, zones=(), refinement=RefinementSettings(),
                     chordTolerance=5e-6, angularPoints=96, radialCells=4,
                     supportFraction=.8, minQuality=0., maxElements=2_000_000,
                     gradingLevels=0, sizeGrowth=1.5):
    """Matching layers with fixed angular rays and independently sized patches.

    A moving wire is sampled by stationary angular addresses. Its wall tags
    change with elevation. Inflation heights are radial (not normal) and
    applied only on rays belonging to the requested exposed patch; remaining
    rays are distributed uniformly over the available radial fluid gap.
    The core and outer support interface are stationary. Every layer and
    every wedge is checked before return.
    """
    from .quality import prismQuality
    h=seeds.fluidSpacing(g); duct=g.duct.section(chordTolerance)
    duct=sh.segmentize(duct,seeds.ductSpacing(g.duct,h))
    centers=np.array([pin.center for pin in g.pins])
    zoneMap={zone.surface:zone for zone in zones}
    allowed={name for pin in g.pins for name in (pin.name,pin.wire.name if pin.wire else pin.name)}
    if len(zoneMap)!=len(zones) or not set(zoneMap)<=allowed:
        raise ValueError("Radial layer inflation supports independent pin and wire patches only")
    if radialCells<1 or angularPoints<8 or not 0<supportFraction<1:
        raise ValueError("Invalid radial mesh settings")
    groups=[]
    for i,pin in enumerate(g.pins):
        c=centers[i]; distance=np.linalg.norm(centers-c,axis=1); distance[i]=np.inf
        limit=min(distance.min()/2,duct.boundary.distance(sh.Point(c)))
        reach=pin.radius+(pin.wire.protrusion if pin.wire else 0.)
        localZones=[zoneMap[name] for name in (pin.name,pin.wire.name if pin.wire else "") if name in zoneMap]
        H=max([0.]+[zone.distances[-1] for zone in localZones])
        if limit<=reach+H:
            raise ValueError(f"No radial support clearance for {pin.name}")
        radius=reach+H+supportFraction*(limit-reach-H)
        count=max(angularPoints,seeds.seedFor(pin.name).circumferentialPoints or seeds.pinCircumferentialPoints,
                  int(np.ceil(2*np.pi*radius/h)))
        if pin.wire:
            wireSeed=seeds.seedFor(pin.wire.name)
            count=max(count,int(np.ceil(2*radius/pin.wire.diameter*(wireSeed.circumferentialPoints or seeds.wireCircumferentialPoints))))
        for name in (pin.name,pin.wire.name if pin.wire else ""):
            if name:
                seed=seeds.seedFor(name)
                if seed.surfaceSpacing: count=max(count,int(np.ceil(2*np.pi*radius/seed.surfaceSpacing)))
                if name in zoneMap: count=max(count,int(np.ceil(2*np.pi*radius/zoneMap[name].tangentialSpacing)))
        theta=np.arange(count)*2*np.pi/count
        ring=c+radius*np.column_stack((np.cos(theta),np.sin(theta)))
        groups.append((pin,ring,localZones))
    core=Polygon(duct.exterior.coords,[ring for _,ring,_ in groups])
    if not core.is_valid: raise ValueError("Radial support neighborhoods intersect")
    options=refinement.options()
    options["maxElementSize"]=min(h,options.get("maxElementSize",np.inf))
    m=meshFittedSection(PolygonCoreDomain(g,core),0.,h,chordTolerance,
        preserveBoundarySeeds=True,interiorPattern="triangular",gradingLevels=gradingLevels,
        sizeGrowth=sizeGrowth,refinementIterations=refinement.iterations,refinementOptions=options)
    points=m.points.copy(); elements=[m.triangles]; strips=[]; motion=[]
    boundary=m.boundaryEdges; mid=points[boundary].mean(axis=1); offset=len(m.triangles)
    for pin,ring,localZones in groups:
        line=sh.LineString(np.vstack((ring,ring[0])))
        ids=np.unique(boundary[sh.distance(sh.points(mid),line)<1e-9])
        delta=points[ids]-pin.center; theta=np.arctan2(delta[:,1],delta[:,0])
        order=np.argsort(theta); ids=ids[order]; theta=theta[order]
        u=np.column_stack((np.cos(theta),np.sin(theta))); outer=np.linalg.norm(points[ids]-pin.center,axis=1)
        profile=_radialProfile(pin,0.,chordTolerance)
        extra=max([0]+[zone.layers for zone in localZones])
        nr=radialCells+extra
        ringIds=[]
        for k in range(nr):
            ind=np.arange(len(points),len(points)+len(ids)); ringIds.append(ind)
            points=np.vstack((points,np.zeros((len(ids),2))))
        for a,b in zip(ringIds,[*ringIds[1:],ids]):
            aa=np.roll(a,-1); bb=np.roll(b,-1)
            tri=np.vstack((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))))
            alternate=np.vstack((np.column_stack((a,b,aa)),np.column_stack((b,bb,aa))))
            elements.append(tri); strips.append((offset,len(a),alternate)); offset+=len(tri)
        motion.append((pin,theta,u,outer,profile,nr,ringIds))
    tri=np.vstack(elements); z=np.linspace(0.,g.length,seeds.forSpan(g,g.length).axialPlanes)
    if len(tri)*(len(z)-1)>maxElements: raise MemoryError("Radial prism element budget exceeded")
    sections=[]; zoneCounts={name:[] for name in zoneMap}
    for zz in z:
        q=points.copy()
        for pin,theta,u,outer,profile,nr,ids in motion:
            angle=0. if pin.wire is None else pin.wire.angle(zz)-pin.wire.angle(0.)
            wall=_rayRadius(theta-angle,profile)
            gap=outer-wall
            if np.any(gap<=0): raise RuntimeError("Radial wall outside support")
            fractions=np.arange(nr)[:,None]/nr
            distances=fractions*gap
            wallXY=np.asarray(pin.center)+wall[:,None]*u
            # Use exposed component polygon boundaries, not closest solid
            # interior, to classify the exact sampled wall location.
            components=g.componentSections(float(zz),chordTolerance)
            names=[pin.name]+([pin.wire.name] if pin.wire else [])
            error=np.stack([sh.distance(sh.points(wallXY),components[name].boundary) for name in names])
            tags=np.array(names)[error.argmin(axis=0)]
            for name in names:
                if name not in zoneMap: continue
                zone=zoneMap[name]; mask=tags==name
                zoneCounts[name].append(int(mask.sum()))
                H=zone.distances[-1]; k=zone.layers
                if np.any(gap[mask]<=H): raise ValueError("Inflation exceeds radial gap")
                for j in range(nr):
                    distances[j,mask]=zone.distances[j] if j<=k else H+(j-k)/(nr-k)*(gap[mask]-H)
            for j,ind in enumerate(ids):
                q[ind]=np.asarray(pin.center)+(wall+distances[j])[:,None]*u
        d=elementQuality(q,tri)
        if np.any(d["measure"]<=0): raise RuntimeError("Radial layer has nonpositive triangles")
        sections.append(np.column_stack((q,np.full(len(q),zz))))
    from .triangleOptimization import optimizeStripDiagonals
    tri,flips=optimizeStripDiagonals(np.asarray(sections)[:,:,:2],tri,strips)
    bd,_,_,nc=simplexTopology(tri,len(points))
    if nc!=1: raise RuntimeError("Disconnected radial mesh")
    for i in range(len(z)-1):
        n=len(points); wedge=np.column_stack((tri,tri+n))
        if np.any(prismQuality(np.vstack((sections[i],sections[i+1])),wedge)["minimumDeterminant"]<=0):
            raise RuntimeError(f"Nonpositive radial prism Jacobian in interval {i}")
    q=elementQuality(sections[0][:,:2],tri)
    _,tags=g.clearance(np.column_stack((sections[0][bd,:2].mean(axis=1),np.zeros(len(bd)))))
    stats=[dict(requestedSurface=name,firstHeight=zone.firstHeight,layers=zone.layers,growth=zone.growth,
                totalThickness=float(zone.distances[-1]),ranges=[],acceptedColumns=zoneCounts[name][0],
                rejectedColumns=0,radialRayCounts=zoneCounts[name]) for name,zone in zoneMap.items()]
    metrics=dict(nodes=len(points),triangles=len(tri),minimumTriangleQuality=float(q["quality"].min()),
        minimumTriangleArea=float(q["measure"].min()),qualityP01=float(np.quantile(q["quality"],.01)),
        meshArea=float(q["measure"].sum()),inflationZones=stats,coreElements=len(m.triangles),
        requestedMinimumQuality=float(minQuality),qualityTargetMet=bool(q["quality"].min()>=minQuality),
        dynamicWallTags=True,inflationMethod="patch_specific_radial_spacing",sweepMethod="fixed_angular_radial",
        requestedAxialStations=len(z),insertedAxialStations=0,optimizedStripDiagonals=flips,
        angularCounts={pin.name:len(theta) for pin,theta,*_ in motion})
    s=SectionMesh(0.,sections[0][:,:2],tri,bd,metrics)
    s.bindSurfaces(g.components,{c.name:bd[tags==c.name] for c in g.components},approximate=True)
    s.geometryFingerprint=geometryFingerprint(g)
    return s,sections,z
