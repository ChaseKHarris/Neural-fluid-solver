"""Surface-specific, protected normal inflation seeds and matching axial sweeps.

Boundary and interior offset seeds are generated and validated before
triangulation. Pin/wire patches are independent; no reconstructed strips.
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

def _surfaceGroups(geometry,z,tol):
    """Return oriented fluid boundary loops and the associated moving solid."""
    if any(p.wire and p.wire.secondaryJunctionFill for p in geometry.pins):
        raise ValueError("Fitted sweep requires isolated pin/wire contours")
    section=sh.orient_polygons(geometry.section(z,tol))
    if section.geom_type!='Polygon' or len(section.interiors)!=len(geometry.pins):
        raise ValueError("Inflation requires one connected fluid section with isolated holes")
    groups=[(geometry.duct.name,None,np.asarray(section.exterior.coords)[:-1])]
    for ring in section.interiors:
        xy=np.asarray(ring.coords)[:-1]; poly=Polygon(xy)
        pins=[p for p in geometry.pins if poly.covers(sh.Point(p.center))]
        if len(pins)!=1: raise ValueError("Cannot identify pin contour")
        groups.append((pins[0].name,pins[0],xy))
    return groups,section


def _seedContours(geometry,coordinate,spacing,zones,seeds,tol):
    """Densify physical edges, then extrapolate only selected patch seed columns.

    A column is accepted as a whole or rejected before triangulation. Normals
    point into the fluid; the two ends of each selected arc are excluded to
    avoid miter spikes or extending inflation onto its neighboring patch.
    """
    from scipy.spatial import cKDTree
    groups,section=_surfaceGroups(geometry,coordinate,tol)
    names={c.name for c in geometry.components}
    selected={zone.surface:zone for zone in zones}
    if len(selected)!=len(zones) or not set(selected)<=names:
        raise ValueError("Unknown or repeated inflation surface")
    data=[]; columns=[]; stats={name:dict(requestedSurface=name,firstHeight=zone.firstHeight,
        layers=zone.layers,growth=zone.growth,totalThickness=float(zone.distances[-1]),
        attemptedColumns=0,rejectedColumns=0,acceptedColumns=0,seedNodeIds=[],ranges=[])
        for name,zone in selected.items()}
    accepted=[]; acceptedSpacing=[]
    buffered=section.buffer(2e-12)
    for name,pin,wall in groups:
        end=np.roll(wall,-1,axis=0); tags=geometry.boundaryOwners((wall+end)/2,coordinate,tol)
        target=np.full(len(wall),spacing)
        if seeds:
            target=np.broadcast_to(seeds.ductSpacing(geometry.duct,spacing) if pin is None
                else seeds.segmentSpacing(pin,wall,coordinate,spacing), (len(wall),)).copy()
        for patch,zone in selected.items():
            target[tags==patch]=np.minimum(target[tags==patch],zone.tangentialSpacing)
        lengths=np.linalg.norm(end-wall,axis=1)
        counts=np.maximum(1,np.ceil(lengths/target).astype(int))
        counts=np.where(np.isin(tags,list(selected)),np.maximum(counts,2),counts)
        dense=np.vstack([a+(b-a)*np.arange(n)[:,None]/n for a,b,n in zip(wall,end,counts)])
        tags=np.repeat(tags,counts)
        data.append((name,pin,dense,LineString(np.vstack((dense,dense[0])))))
        edges=np.roll(dense,-1,axis=0)-dense
        edgeLength=np.linalg.norm(edges,axis=1)
        normals=np.column_stack((-edges[:,1],edges[:,0]))/edgeLength[:,None]
        for i,patch in enumerate(tags):
            if patch not in selected or tags[i-1]!=patch: continue
            zone=selected[patch]; stat=stats[patch]; stat["contour"]=name
            stat["attemptedColumns"]+=1
            direction=normals[i-1]+normals[i]; norm=np.linalg.norm(direction)
            if norm<1e-8:
                stat["rejectedColumns"]+=1; continue
            direction/=norm
            points=np.round(dense[i]+zone.distances[1:,None]*direction,12)
            segment=LineString(np.vstack((dense[i],points)))
            gap=sh.distance(sh.points(points),section.boundary)
            separation=max(4e-12,.2*min(zone.firstHeight,edgeLength[i],edgeLength[i-1]))
            valid=(buffered.covers(segment) and
                   np.all(sh.contains_xy(section,points[:,0],points[:,1])) and
                   np.min(gap)>separation and len(np.unique(points,axis=0))==len(points))
            if valid and accepted:
                distance,ids=cKDTree(np.vstack(accepted)).query(points)
                thresholds=np.minimum(separation,np.asarray(acceptedSpacing)[ids])
                valid=bool(np.all(distance>thresholds))
            if not valid:
                stat["rejectedColumns"]+=1; continue
            accepted.append(points); acceptedSpacing.extend([separation]*len(points))
            columns.append((name,patch,points)); stat["acceptedColumns"]+=1
    for patch,stat in stats.items():
        if not stat["acceptedColumns"]:
            raise ValueError(f"No valid inflation columns for {patch}; reduce thickness or seed spacing")
    polygon=Polygon(data[0][2],[entry[2] for entry in data[1:]])
    if not polygon.is_valid or abs(polygon.area-section.area)>1e-10*section.area:
        raise RuntimeError("Densified boundary changed physical section")
    return data,polygon,columns,list(stats.values())


def meshInflatedSection(geometry,coordinate,spacing,zones,chordTolerance=5e-6,minQuality=0.,maxGridCells=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None,gradingLevels=0,sizeGrowth=1.5):
    """Generate all boundary and inflation seeds before triangulation.

    Inflation is patch-specific: pin and wire selections are independent.
    Accepted offset seed positions are fixed through boundary recovery,
    refinement, smoothing and coarsening. The Delaunay triangulation connects
    the seeds directly; no post-hoc mitered strips or guaranteed structured
    row connectivity. Rejected columns and unmet quality are reported.
    """
    if not 0<=minQuality<=1 or spacing<=0: raise ValueError("Invalid mesh controls")
    data,section,columns,stats=_seedContours(geometry,coordinate,spacing,tuple(zones),seeds,chordTolerance)
    fixed=np.vstack([pts for _,_,pts in columns]) if columns else np.empty((0,2))
    extra,gaps=seeds.gapSites(geometry,coordinate,section,chordTolerance) if seeds else (None,[])
    options=dict(coreRefinementOptions or {})
    if coreRefinementIterations:
        options["maxElementSize"]=min(options.get("maxElementSize",np.inf),spacing)
    m=meshFittedSection(PolygonCoreDomain(geometry,section),coordinate,spacing,chordTolerance,
        maxGridCells=maxGridCells,extraPoints=extra,preserveBoundarySeeds=True,
        protectedPoints=fixed,interiorPattern="triangular",gradingLevels=gradingLevels,sizeGrowth=sizeGrowth,
        refinementIterations=coreRefinementIterations,refinementOptions=options)
    from scipy.spatial import cKDTree
    tree=cKDTree(m.points); bd=m.boundaryEdges
    center=m.points[bd].mean(axis=1)
    distances=np.stack([sh.distance(sh.points(center),d[3]) for d in data])
    if distances.min(axis=0).max()>1e-9: raise RuntimeError("Unmatched physical boundary")
    owners=distances.argmin(axis=0)
    motion={name:np.unique(bd[owners==i]).tolist() for i,(name,*_) in enumerate(data)}
    byPatch={stat["requestedSurface"]:stat for stat in stats}
    for name,patch,pts in columns:
        distance,ids=tree.query(pts)
        if np.max(distance)>1e-12: raise RuntimeError("Inflation seed was lost or moved")
        motion[name].extend(ids.tolist()); byPatch[patch]["seedNodeIds"].append(ids.tolist())
    motion={name:sorted(set(ids)) for name,ids in motion.items()}
    q=elementQuality(m.points,m.cells)
    tags=geometry.boundaryOwners(center,coordinate,chordTolerance)
    area=q["measure"].sum()
    if np.any(q["measure"]<=0) or m.faceTopology().componentCount!=1 or abs(area/section.area-1)>1e-8:
        raise RuntimeError("Invalid seeded section")
    metrics=dict(m.metrics,meshArea=float(area),relativeAreaError=float(abs(area/section.area-1)),
        inflationZones=stats,coreElements=m.cellCount,coreNodes=m.nodeCount,contourNodes=motion,
        coreRefinementHistory=m.metrics.get("refinementHistory",[]),
        minimumTriangleQuality=float(q["quality"].min()),
        requestedMinimumQuality=float(minQuality),qualityTargetMet=bool(q["quality"].min()>=minQuality),
        inflationMethod="protected_normal_seed_columns",
        surfaceSeedCounts={name:len(wall) for name,_,wall,_ in data})
    if seeds:
        from dataclasses import asdict
        import json
        from .seeds import resolvedGapCounts
        metrics.update(seeds=json.loads(json.dumps(asdict(seeds))),transverseSpacing=float(spacing),
            gapSeeds=resolvedGapCounts(m.points,m.cells,gaps),
            physicalSurfaceNodeCounts={c.name:int(len(np.unique(bd[tags==c.name]))) for c in geometry.components},
            acceptedGapSeeds=m.metrics.get("acceptedExtraSeeds",0))
    result=SectionMesh(coordinate,m.points,m.cells,bd,metrics)
    result.bindSurfaces(geometry.components,{c.name:bd[tags==c.name] for c in geometry.components})
    result.geometryFingerprint=geometryFingerprint(geometry)
    return result


def meshInflatedLayers(geometry,transverseSpacing,axialSpacing,zRange,zones,chordTolerance=5e-6,minQuality=0.,maxElements=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None,gapCheckStations=3,elementType="tetrahedron",maxSweepSubdivisions=8,gradingLevels=0,sizeGrowth=1.5):
    """Generate matching axial layers before connecting any volume elements.
    Choose linear prisms or conforming tetrahedral subdivision. Preserves
    layers and component tags. Large helical rotations may invert core elements;
    reject rather than silently repairing. No full-turn guarantee.
    """
    if not isinstance(maxSweepSubdivisions,int) or maxSweepSubdivisions<0: raise ValueError('Invalid sweep subdivision budget')
    if not isinstance(gapCheckStations,int) or isinstance(gapCheckStations,bool) or gapCheckStations<1: raise ValueError('gapCheckStations must be a positive integer')
    z0,z1=zRange
    if not 0<=z0<z1<=geometry.length or axialSpacing<=0 or not 0<=minQuality<=1: raise ValueError('Invalid sweep controls')
    s=meshInflatedSection(geometry,z0,transverseSpacing,zones,chordTolerance,minQuality=minQuality,seeds=seeds,coreRefinementIterations=coreRefinementIterations,coreRefinementOptions=coreRefinementOptions,gradingLevels=gradingLevels,sizeGrowth=sizeGrowth); p=s.points; n=len(p); z=np.linspace(z0,z1,seeds.axialPlanes if seeds else int(np.ceil((z1-z0)/axialSpacing))+1); nz=len(z)-1
    if elementType not in ("prism","tetrahedron"): raise ValueError("Invalid sweep element type")
    if len(s.triangles)*nz*(1 if elementType=="prism" else 3)>maxElements: raise MemoryError('Inflated sweep element budget exceeded')
    # Incremental harmonic deformation; preserve boundary and accepted offset
    # seed columns exactly. A failed interval is bisected, never accepted.
    from scipy.sparse import diags
    from scipy.sparse.linalg import factorized
    from .quality import prismQuality
    from .meshMotion import untangleTriangles, radialTwist
    tri=s.triangles
    edges=np.unique(np.sort(np.vstack([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]]),axis=1),axis=0)
    a,b=edges.T
    fixed=np.unique(np.concatenate([np.asarray(v,int) for v in s.metrics['contourNodes'].values()]))
    free=np.setdiff1d(np.arange(n),fixed)
    protected=np.asarray(s.metrics.get("protectedNodeIds",[]),int)
    wedge=np.column_stack((tri,tri+n))
    sections=[np.column_stack((p,np.full(n,z0)))]
    stations=[float(z0)]
    requested=len(z)
    repairs=0
    def advance(zz,depth):
        nonlocal repairs
        previous=sections[-1][:,:2]
        last=stations[-1]
        q=previous.copy()
        for pin in geometry.pins:
            if not pin.wire: continue
            ids=np.asarray(s.metrics['contourNodes'][pin.name],int)
            theta=pin.wire.angle(zz)-pin.wire.angle(z0); c,d=np.cos(theta),np.sin(theta)
            q[ids]=(p[ids]-pin.center)@np.array([[c,d],[-d,c]])+pin.center
        if len(free):
            weights=1/np.maximum(np.linalg.norm(previous[a]-previous[b],axis=1),1e-14)
            A=coo_matrix((np.r_[weights,weights],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr()
            L=diags(np.asarray(A.sum(axis=1)).ravel())-A
            solve=factorized(L[free][:,free].tocsc())
            delta=q[fixed]-previous[fixed]; link=L[free][:,fixed]
            q[free]=previous[free]+np.column_stack([solve(-link@delta[:,i]) for i in range(2)])
        if len(protected):
            region=geometry.section(float(zz),chordTolerance)
            if not np.all(sh.contains_xy(region,q[protected,0],q[protected,1])):
                raise ValueError("Inflation seed intersects a solid during sweep; reduce thickness")
        def validLayer(candidate):
            if np.any(elementQuality(candidate,tri)['measure']<=0): return False
            upper=np.column_stack((candidate,np.full(n,zz)))
            return elementType!="prism" or np.all(prismQuality(np.vstack((sections[-1],upper)),wedge)['minimumDeterminant']>0)
        valid=validLayer(q)
        if not valid:
            # Retain prescribed coordinates; try a different smooth predictor
            # and then repair only free vertex stars. Subdivision remains the
            # final fallback for positive layers with an invalid prism interval.
            candidate=radialTwist(p,geometry,s.metrics['contourNodes'],z0,zz)
            if candidate is not None:
                candidate[fixed]=q[fixed]
                if validLayer(candidate):
                    q=candidate; valid=True; repairs+=1
            if not valid:
                q=untangleTriangles(q,tri,free)
                valid=validLayer(q)
                if valid: repairs+=1
            if not valid and candidate is not None:
                candidate=untangleTriangles(candidate,tri,free)
                if validLayer(candidate):
                    q=candidate; valid=True; repairs+=1
        upper=np.column_stack((q,np.full(n,zz)))
        if not valid:
            if depth>=maxSweepSubdivisions:
                raise RuntimeError(f"Sweep cannot maintain positive Jacobians at z={zz:.9g}; inverted triangles={np.count_nonzero(elementQuality(q,tri)['measure']<=0)}, fixed-only inversions={np.count_nonzero((elementQuality(q,tri)['measure']<=0)&np.all(np.isin(tri,fixed),axis=1))}")
            middle=(last+zz)/2
            advance(middle,depth+1)
            advance(zz,depth+1)
            return
        if len(tri)*len(sections)*(1 if elementType=="prism" else 3)>maxElements:
            raise MemoryError("Adaptive axial sweep exceeds element budget")
        sections.append(upper); stations.append(float(zz))
    for zz in z[1:]:
        advance(float(zz),0)
    z=np.asarray(stations)
    s.metrics.update(requestedAxialStations=requested,insertedAxialStations=len(z)-requested,
                     sweepMethod="incremental_harmonic_with_jacobian_subdivision", repairedAxialStations=repairs)
    return s, sections, z


def meshInflatedVolume(geometry,transverseSpacing,axialSpacing,zRange,zones,chordTolerance=5e-6,minQuality=0.,maxElements=2_000_000,seeds=None,coreRefinementIterations=0,coreRefinementOptions=None,gapCheckStations=3,elementType="tetrahedron",maxSweepSubdivisions=8,gradingLevels=0,sizeGrowth=1.5):
    """Generate matching axial layers and connect them into volume elements."""
    s, sections, z = meshInflatedLayers(
        geometry, transverseSpacing, axialSpacing, zRange, zones, chordTolerance,
        minQuality, maxElements, seeds, coreRefinementIterations,
        coreRefinementOptions, gapCheckStations, elementType, maxSweepSubdivisions, gradingLevels, sizeGrowth)
    p=s.points; n=len(p); nz=len(z)-1; z0,z1=zRange
    points=np.vstack(sections)
    if elementType=="prism":
        from .prisms import buildPrismMesh
        m=buildPrismMesh(geometry,s,points,z,0.); metrics=m.metrics
        metrics.update(requestedMinimumQuality=float(minQuality),qualityTargetMet=bool(metrics['minimumPrismQuality']>=minQuality))
    else:
        tri=np.sort(s.triangles,axis=1); a,b,c=tri.T; A,B,C=a+n,b+n,c+n
        pattern=np.stack((np.column_stack((a,b,c,C)),np.column_stack((a,b,B,C)),np.column_stack((a,A,B,C))),axis=1)
        t=(pattern[:,None,:,:]+np.arange(nz)[None,:,None,None]*n).reshape(-1,4)
        straight=np.vstack((np.column_stack((p,np.zeros(n))),np.column_stack((p,np.ones(n)))))
        sign=np.sign(elementQuality(straight,pattern.reshape(-1,4))['measure']).reshape(-1,3); flip=np.broadcast_to(sign[:,None,:]<0,(len(tri),nz,3)).ravel(); t[flip]=t[flip][:,[1,0,2,3]]
        d=elementQuality(points,t); bd,_,_,nc=simplexTopology(t,len(points))
        if np.any(d['measure']<=0) or nc!=1 : raise RuntimeError('Inflated volume failed orientation/connectivity gate')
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
        metrics.update(requestedMinimumQuality=float(minQuality),qualityTargetMet=bool(d['quality'].min()>=minQuality))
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
    m.metrics.update(requestedAxialStations=s.metrics['requestedAxialStations'],insertedAxialStations=s.metrics['insertedAxialStations'],sweepMethod=s.metrics['sweepMethod'])
    m.geometryFingerprint=geometryFingerprint(geometry); return m
