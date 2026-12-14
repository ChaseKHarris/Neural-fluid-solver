"""Explicit fitted wall strips and swept tetrahedra for isolated bundle surfaces.

A pin and its attached wire form one continuous fluid-facing contour. Selecting
one selects that contour; physical pin/wire tags remain distinct. A conforming
core is triangulated AFTER reserving the strips. Layer heights are normal to
polygon edges in XY, not exact 3D wall-normal distances on a helical surface.
"""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from shapely.geometry import Polygon, LineString
from scipy.sparse import coo_matrix
from .fittedSection import meshFittedSection, PolygonCoreDomain
from .mesh import SectionMesh
from .mesh import TetMesh
from .quality import elementQuality
from .topology import simplexTopology
from numericalResearch.geometry.geometryIO import geometryFingerprint

@dataclass(frozen=True)
class InflationZone:
    surface: str  # pin, wire or duct ID
    firstHeight: float  # first layer thickness [m]
    layers: int  # number of wall-normal subdivisions
    growth: float = 1.2  # ratio between consecutive thicknesses
    tangentialSpacing: float = .0002  # maximum contour segment length [m]

    def __post_init__(self):
        if not self.surface or not isinstance(self.layers,int) or self.layers<1 or not np.all(np.isfinite([self.firstHeight,self.growth,self.tangentialSpacing])) or min(self.firstHeight,self.growth,self.tangentialSpacing)<=0: raise ValueError('Invalid inflation zone')

    @classmethod
    def fromThickness(cls,surface,totalThickness,layers,growth=1.2,tangentialSpacing=.0002):
        """Specify total wall-normal thickness instead of first height."""
        if not isinstance(layers,int) or layers<1 or not np.isfinite(totalThickness) or totalThickness<=0 or not np.isfinite(growth) or growth<=0: raise ValueError("Invalid layer thickness controls")
        return cls(surface,totalThickness/np.sum(growth**np.arange(layers,dtype=float)),layers,growth,tangentialSpacing)

    @property
    def distances(self): return np.r_[0.,np.cumsum(self.firstHeight*self.growth**np.arange(self.layers))]

def _offset(p,thickness):
    """Mitered vertex offsets to left of oriented ring (fluid side)."""
    e=np.roll(p,-1,axis=0)-p; e=e/np.linalg.norm(e,axis=1)[:,None]; n=np.column_stack((-e[:,1],e[:,0])); prev=np.roll(n,1,axis=0); den=1+np.einsum('ij,ij->i',prev,n)
    if np.min(den)<1e-6: raise ValueError('Sharp cusp cannot be inflated')
    return p+thickness*(prev+n)/den[:,None]


def _surfaceGroups(geometry,z,tol):
    if any(p.wire and p.wire.secondaryJunctionFill for p in geometry.pins): raise ValueError('Inflation currently requires isolated pin/wire contours (disable secondary fill)')
    section=sh.orient_polygons(geometry.section(z,tol))
    if section.geom_type!='Polygon' or len(section.interiors)!=len(geometry.pins): raise ValueError('Inflation requires a connected section with one hole per pin')
    groups=[(geometry.duct.name,None,np.asarray(section.exterior.coords)[:-1])]
    for ring in section.interiors:
        p=np.asarray(ring.coords)[:-1]; poly=Polygon(p); pins=[q for q in geometry.pins if poly.covers(sh.Point(q.center))]
        if len(pins)!=1: raise ValueError('Cannot identify isolated pin contour')
        groups.append((pins[0].name,pins[0],p))
    return groups,section


def meshInflatedSection(geometry,coordinate,spacing,zones,chordTolerance=5e-6,minQuality=0.,maxGridCells=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None):
    """Reserve graded wall strips, triangulate remaining core, then join conformingly.
    A wire selection expands to its parent contour. Overlapping/invalid strips fail.
    Mesh cell ranges in metrics['inflationZones'] are zero-based, half-open.
    """
    if not 0<=minQuality<=1 or spacing<=0: raise ValueError('Invalid mesh controls')
    groups,section=_surfaceGroups(geometry,coordinate,chordTolerance); selected={}
    aliases={geometry.duct.name:geometry.duct.name}
    for p in geometry.pins:
        aliases[p.name]=p.name
        if p.wire: aliases[p.wire.name]=p.name
    for zone in zones:
        name=aliases.get(zone.surface)
        if name is None or name in selected: raise ValueError('Unknown or repeated connected inflation contour')
        selected[name]=zone
    if not selected and seeds is None: raise ValueError('Select at least one inflation zone or bundle seeds')
    data=[]
    for name,pin,wall in groups:
        zone=selected.get(name)
        outer=_offset(wall,zone.distances[-1]) if zone else wall.copy()
        if zone or seeds:
            target=zone.tangentialSpacing if zone else spacing
            if seeds is not None:
                target = seeds.ductSpacing(geometry.duct, target) if pin is None else seeds.segmentSpacing(pin,wall,coordinate,target,limit=zone.tangentialSpacing if zone else None)
            n=np.maximum(1,np.ceil(np.maximum(np.linalg.norm(np.roll(wall,-1,axis=0)-wall,axis=1),np.linalg.norm(np.roll(outer,-1,axis=0)-outer,axis=1))/target).astype(int))
            def densify(a): return np.vstack([x+(y-x)*np.arange(k)[:,None]/k for x,y,k in zip(a,np.roll(a,-1,axis=0),n)])
            wall,outer=densify(wall),densify(outer)
        ring=LineString(np.vstack((outer,outer[0])))
        if not ring.is_simple or not Polygon(outer).is_valid: raise ValueError('Inflation offset self-intersects; reduce thickness')
        data.append((name,pin,zone,wall,outer,ring))
    core=Polygon(data[0][4],[d[4] for d in data[1:]])
    if not core.is_valid or core.is_empty or core.difference(section).area>1e-12*section.area: raise ValueError('Inflation strips collide or leave physical fluid domain')
    extra,gaps=seeds.gapSites(geometry,coordinate,core,chordTolerance) if seeds else (None,[])
    m=meshFittedSection(PolygonCoreDomain(geometry,core),coordinate,spacing,chordTolerance,maxGridCells=maxGridCells,extraPoints=extra,preserveBoundarySeeds=seeds is not None,refinementIterations=coreRefinementIterations,refinementOptions=coreRefinementOptions)
    points=m.points.copy(); elements=[m.triangles]; edgeIds=m.boundaryEdges; centers=points[edgeIds].mean(axis=1); distances=np.stack([sh.distance(sh.points(centers),d[5]) for d in data]); owners=distances.argmin(axis=0)
    if distances.min(axis=0).max()>1e-9: raise RuntimeError('Core interface cannot be matched to contour')
    wallEdges=[]; ranges=[]; motion={}; offset=len(m.triangles)
    for i,(name,pin,zone,wall,outer,line) in enumerate(data):
        edges=edgeIds[owners==i]; ids=np.unique(edges); motion[name]=ids.tolist()
        if not zone: wallEdges.append(edges); continue
        # Transfer each core interface node along the corresponding polygon segment.
        length=np.linalg.norm(np.roll(outer,-1,axis=0)-outer,axis=1); cum=np.r_[0.,np.cumsum(length)]
        arclen=sh.line_locate_point(line,sh.points(points[ids])); seg=np.minimum(np.searchsorted(cum,arclen,side='right')-1,len(length)-1); t=(arclen-cum[seg])/length[seg]; real=wall[seg]+t[:,None]*(wall[(seg+1)%len(wall)]-wall[seg]); far=points[ids]
        local=np.searchsorted(ids,edges); previous=ids; starts=[]; allNew=[]
        for k in range(zone.layers-1,-1,-1):
            frac=zone.distances[k]/zone.distances[-1]; q=real+frac*(far-real); new=np.arange(len(points),len(points)+len(q)); points=np.vstack((points,q)); allNew.extend(new.tolist())
            a,b=previous[local].T; c,d=new[local].T; tri=np.vstack((np.column_stack((a,b,d)),np.column_stack((a,d,c))))
            measure=elementQuality(points,tri)['measure']; n=len(edges)
            if np.any(measure[:n]*measure[n:]<=0): raise RuntimeError('Inflation strip folded; reduce thickness or refine contour')
            neg=measure<0; tri[neg]=tri[neg][:,[0,2,1]]; elements.append(tri); starts.append(dict(layer=k+1,start=offset,stop=offset+len(tri),height=float(zone.distances[k+1]-zone.distances[k]))); offset+=len(tri); previous=new
        wallEdges.append(previous[local]); motion[name]+=allNew; ranges.append(dict(requestedSurface=zone.surface,contour=name,firstHeight=zone.firstHeight,layers=zone.layers,growth=zone.growth,totalThickness=float(zone.distances[-1]),ranges=starts))
    e=np.vstack(elements); bd,_,_,nc=simplexTopology(e,len(points)); allWalls=np.sort(np.vstack(wallEdges),axis=1); quality=elementQuality(points,e); area=quality['measure'].sum()
    if nc!=1 or np.any(quality['measure']<=0) or not np.array_equal(np.unique(allWalls,axis=0),bd) or abs(area/section.area-1)>1e-8 or quality['quality'].min()<minQuality: raise RuntimeError('Inflated section failed topology/area/quality validation')
    tags=geometry.boundaryOwners(points[bd].mean(axis=1),coordinate,chordTolerance); metrics=dict(nodes=len(points),triangles=len(e),boundaryEdges=len(bd),meshArea=float(area),relativeAreaError=float(abs(area/section.area-1)),connectedComponents=int(nc),minimumTriangleQuality=float(quality['quality'].min()),qualityP01=float(np.quantile(quality['quality'],.01)),minimumTriangleArea=float(quality['measure'].min()),inflationZones=ranges,coreElements=len(m.triangles),coreNodes=m.nodeCount,contourNodes=motion)
    if seeds:
        from dataclasses import asdict
        import json
        from .seeds import resolvedGapCounts
        metrics.update(seeds=json.loads(json.dumps(asdict(seeds))),transverseSpacing=float(spacing),gapSeeds=resolvedGapCounts(points,e,gaps),physicalSurfaceNodeCounts={c.name:int(len(np.unique(bd[tags==c.name]))) for c in geometry.components},acceptedGapSeeds=m.metrics.get('acceptedExtraSeeds',0),coreRefinementHistory=m.metrics.get('refinementHistory',[]),surfaceSeedCounts={name:len(wall) for name,pin,zone,wall,outer,line in data})
    result=SectionMesh(coordinate,points,e,bd,metrics); result.bindSurfaces(geometry.components,{c.name:bd[tags==c.name] for c in geometry.components}); result.geometryFingerprint=geometryFingerprint(geometry); return result


def meshInflatedLayers(geometry,transverseSpacing,axialSpacing,zRange,zones,chordTolerance=5e-6,minQuality=0.,maxElements=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None,gapCheckStations=3,elementType="tetrahedron"):
    """Generate matching axial layers before connecting any volume elements.
    Choose linear prisms or conforming tetrahedral subdivision. Preserves
    layers and component tags. Large helical rotations may invert core elements;
    reject rather than silently repairing. No full-turn guarantee.
    """
    if not isinstance(gapCheckStations,int) or isinstance(gapCheckStations,bool) or gapCheckStations<1: raise ValueError('gapCheckStations must be a positive integer')
    z0,z1=zRange
    if not 0<=z0<z1<=geometry.length or axialSpacing<=0 or not 0<=minQuality<=1: raise ValueError('Invalid sweep controls')
    s=meshInflatedSection(geometry,z0,transverseSpacing,zones,chordTolerance,seeds=seeds,coreRefinementIterations=coreRefinementIterations,coreRefinementOptions=coreRefinementOptions); p=s.points; n=len(p); z=np.linspace(z0,z1,seeds.axialPlanes if seeds else int(np.ceil((z1-z0)/axialSpacing))+1); nz=len(z)-1
    if elementType not in ("prism","tetrahedron"): raise ValueError("Invalid sweep element type")
    if len(s.triangles)*nz*(1 if elementType=="prism" else 3)>maxElements: raise MemoryError('Inflated sweep element budget exceeded')
    # Dirichlet harmonic extension of all moving contour and layer nodes.
    edges=np.unique(np.sort(np.vstack([s.triangles[:,[0,1]],s.triangles[:,[1,2]],s.triangles[:,[2,0]]]),axis=1),axis=0); a,b=edges.T; weight=1/np.linalg.norm(p[a]-p[b],axis=1); A=coo_matrix((np.r_[weight,weight],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr(); from scipy.sparse import diags
    L=diags(np.asarray(A.sum(axis=1)).ravel())-A; fixed=np.unique(np.concatenate([np.asarray(v,int) for v in s.metrics['contourNodes'].values()])); free=np.setdiff1d(np.arange(n),fixed); from scipy.sparse.linalg import factorized
    solve=factorized(L[free][:,free].tocsc()) if len(free) else None; link=L[free][:,fixed]; sections=[]
    for zz in z:
        q=p.copy()
        for pin in geometry.pins:
            if not pin.wire: continue
            ids=np.asarray(s.metrics['contourNodes'][pin.name],int); theta=pin.wire.angle(zz)-pin.wire.angle(z0); c,d=np.cos(theta),np.sin(theta); q[ids]=(p[ids]-pin.center)@np.array([[c,d],[-d,c]])+pin.center
        if len(free): q[free]=p[free]+np.column_stack([solve(-link@(q[fixed]-p[fixed])[:,i]) for i in range(2)])
        if np.any(elementQuality(q,s.triangles)['measure']<=0): raise RuntimeError('Helical sweep inverted a section; shorten axial span or use cut mesh')
        sections.append(np.column_stack((q,np.full(n,zz))))
    return s, sections, z


def meshInflatedVolume(geometry,transverseSpacing,axialSpacing,zRange,zones,chordTolerance=5e-6,minQuality=0.,maxElements=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None,gapCheckStations=3,elementType="tetrahedron"):
    """Generate matching axial layers and connect them into volume elements."""
    s, sections, z = meshInflatedLayers(
        geometry, transverseSpacing, axialSpacing, zRange, zones, chordTolerance,
        minQuality, maxElements, seeds, coreRefinementIterations,
        coreRefinementOptions, gapCheckStations, elementType)
    p=s.points; n=len(p); nz=len(z)-1; z0,z1=zRange
    points=np.vstack(sections)
    if elementType=="prism":
        from .prisms import buildPrismMesh
        m=buildPrismMesh(geometry,s,points,z,minQuality); metrics=m.metrics
    else:
        tri=np.sort(s.triangles,axis=1); a,b,c=tri.T; A,B,C=a+n,b+n,c+n
        pattern=np.stack((np.column_stack((a,b,c,C)),np.column_stack((a,b,B,C)),np.column_stack((a,A,B,C))),axis=1)
        t=(pattern[:,None,:,:]+np.arange(nz)[None,:,None,None]*n).reshape(-1,4)
        straight=np.vstack((np.column_stack((p,np.zeros(n))),np.column_stack((p,np.ones(n)))))
        sign=np.sign(elementQuality(straight,pattern.reshape(-1,4))['measure']).reshape(-1,3); flip=np.broadcast_to(sign[:,None,:]<0,(len(tri),nz,3)).ravel(); t[flip]=t[flip][:,[1,0,2,3]]
        d=elementQuality(points,t); bd,_,_,nc=simplexTopology(t,len(points))
        if np.any(d['measure']<=0) or nc!=1 or d['quality'].min()<minQuality: raise RuntimeError('Inflated volume failed orientation/connectivity/quality gate')
        tags={c.name:[] for c in geometry.components}; tags.update(inlet=[],outlet=[],crop=[]); edgeTags={tuple(sorted(edge)):name for name in s.surfaceNames for edge in s.surface(name).facets}
        for f in bd:
            k=f//n; i=np.unique(f%n)
            if np.all(k==0): name='inlet' if z0==0 else 'crop'
            elif np.all(k==nz): name='outlet' if z1==geometry.length else 'crop'
            elif len(i)==2: name=edgeTags[tuple(i)]
            else: raise RuntimeError('Unexpected interior boundary in sweep')
            tags[name].append(f)
        ranges=[]
        for zone in s.metrics['inflationZones']:
            ranges.append(dict(zone,ranges=[dict(r,start=r['start']*nz*3,stop=r['stop']*nz*3) for r in zone['ranges']]))
        wall=np.vstack([np.asarray(tags[c.name],int).reshape(-1,3) for c in geometry.components]); residual,_=geometry.clearance(points[wall].mean(axis=1)); metrics=dict(nodes=len(points),tetrahedra=len(t),boundaryFaces=len(bd),faceConnectedComponents=int(nc),minimumTetQuality=float(d['quality'].min()),qualityP01=float(np.quantile(d['quality'],.01)),minimumVolume=float(d['measure'].min()),volume=float(d['measure'].sum()),wallCentroidResidualMax=float(np.abs(residual).max()),wallCentroidResidualRMS=float(np.sqrt(np.mean(residual**2))),inflationZones=ranges,coreElements=s.metrics['coreElements']*nz*3,sectionNodeCount=n,axialStations=len(z),sectionSpan=[float(z0),float(z1)],method='fitted_layer_sweep')
        m=TetMesh(points,t,bd,metrics); m.bindSurfaces(geometry.components,{k:np.asarray(v,int).reshape(-1,3) for k,v in tags.items()},approximate=True)
    if seeds:
        from .seeds import resolvedGapCounts
        metrics.update(seeds=s.metrics['seeds'],transverseSpacing=float(transverseSpacing),gapSeeds=s.metrics['gapSeeds'],acceptedGapSeeds=s.metrics['acceptedGapSeeds'],coreRefinementHistory=s.metrics['coreRefinementHistory'],surfaceSeedCounts=s.metrics['surfaceSeedCounts'],physicalSurfaceNodeCounts=s.metrics['physicalSurfaceNodeCounts'],axialPlaneCoordinates=z.tolist())
        checks=[]
        for i in np.unique(np.rint(np.linspace(0,nz,min(gapCheckStations,len(z)))).astype(int)):
            zz=float(z[i]); _,gaps=seeds.gapSites(geometry,zz,geometry.section(zz,chordTolerance),chordTolerance)
            gaps=resolvedGapCounts(sections[i][:,:2],s.triangles,gaps)
            for gap in gaps: gap.pop('eligibleCoreSites',None)
            checks.append(dict(station=int(i),z=zz,probeCount=len(gaps),targetsMet=sum(d['resolvedIntervals']>=d['targetCells'] for d in gaps),minimumResolvedIntervals=min((d['resolvedIntervals'] for d in gaps),default=None),maximumResolvedIntervals=max((d['resolvedIntervals'] for d in gaps),default=None),gaps=gaps))
        metrics['gapStationChecks']=checks
    m.geometryFingerprint=geometryFingerprint(geometry); return m
