"""Quality-balanced fixed-angular sweep for isolated, star-shaped wrapped pins."""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from .radialPrisms import _radialProfile, _rayRadius
from .quality import elementQuality, prismQuality
from .qualityCore import qualityCore
from .mesh import SectionMesh
from .topology import simplexTopology
from numericalResearch.geometry.geometryIO import geometryFingerprint


def _triQuality(a,b,c):
    u=b-a; v=c-a
    area2=u[...,0]*v[...,1]-u[...,1]*v[...,0]
    return 2*np.sqrt(3)*area2/np.maximum(np.sum(u*u+v*v+(u-v)**2,axis=-1),1e-300)


def _diagonalQuality(x):
    """One fixed diagonal per staggered strip, valid over all wire phases."""
    a,b=x[:,:-1],x[:,1:]
    aa,bb=np.roll(a,-1,axis=2),np.roll(b,-1,axis=2)
    # Inner row offset +1/2 step -> diagonal to upper row's next ray.
    forward=((np.arange(a.shape[1])-a.shape[1])%2==1)[None,:,None]
    q0=np.minimum(_triQuality(a,b,bb),_triQuality(a,bb,aa))
    q1=np.minimum(_triQuality(a,b,aa),_triQuality(b,bb,aa))
    return np.where(forward,q0,q1)


@dataclass
class RingPlan:
    pin: object
    profile: tuple
    radius: float
    count: int
    rows: int
    zones: tuple
    blend: float
    quality: float
    chordTolerance: float
    exponent: float = .8

    @property
    def theta(self):
        return (np.arange(self.count)[None,:]+.5*((np.arange(self.rows+1)-self.rows)%2)[:,None])*2*np.pi/self.count

    def coords(self, phase, *, blend=None, withStats=False):
        """Generate the same angular addresses at arbitrary wire phases.

        Blending adjusts radial layer heights only on the selected patch.
        Unselected rays retain the balanced radial distribution.
        """
        phase=np.atleast_1d(phase); theta=self.theta
        t=theta[None,:,:]-phase[:,None,None]
        wall=_rayRadius(t.ravel(),self.profile).reshape(t.shape)
        gap=self.radius-wall
        if np.any(gap<=0): raise ValueError("Wall crosses support ring")
        f=(np.arange(self.rows+1)/self.rows)**self.exponent
        uniform=f[None,:,None]*gap
        requested=uniform.copy()
        masks={}
        a=self.blend if blend is None else blend
        if self.zones and (a or withStats):
            localXY=np.column_stack((np.cos(t.ravel()),np.sin(t.ravel())))*wall.ravel()[:,None]+self.pin.center
            names=[self.pin.name]+([self.pin.wire.name] if self.pin.wire else [])
            shapes=[self.pin.section(0.,self.chordTolerance)]+([self.pin.wire.section(self.pin,0.,self.chordTolerance)] if self.pin.wire else [])
            errors=np.stack([sh.distance(sh.points(localXY),poly.boundary) for poly in shapes])
            tags=np.array(names)[errors.argmin(axis=0)].reshape(t.shape)
            for zone in self.zones:
                mask=tags==zone.surface; masks[zone.surface]=mask
                H=zone.distances[-1]; k=zone.layers
                if np.any(gap[mask]<=H): raise ValueError("Requested inflation exceeds support gap")
                for j in range(1,self.rows):
                    v=zone.distances[j] if j<=k else H+(j-k)/(self.rows-k)*(gap[:,j,:]-H)
                    requested[:,j,:]=np.where(mask[:,j,:],v,requested[:,j,:])
        heights=uniform+a*(requested-uniform)
        u=np.stack((np.cos(theta),np.sin(theta)),axis=-1)
        xy=np.asarray(self.pin.center)+(wall+heights)[...,None]*u
        if withStats:
            return xy,{zone.surface:dict(acceptedColumns=int(masks[zone.surface][:,0,:].sum()),
                actualFirstHeightMin=float(heights[:,1,:][masks[zone.surface][:,1,:]].min()),
                actualFirstHeightMax=float(heights[:,1,:][masks[zone.surface][:,1,:]].max()),
                actualThicknessMin=float(heights[:,zone.layers,:][masks[zone.surface][:,zone.layers,:]].min()),
                actualThicknessMax=float(heights[:,zone.layers,:][masks[zone.surface][:,zone.layers,:]].max()))
                for zone in self.zones if masks[zone.surface][:,1,:].any() and masks[zone.surface][:,zone.layers,:].any()}
        return xy



def _planRing(pin,limit,h,seeds,zones,angularPoints,radialCells,supportFraction,
              target,chordTolerance,gapTarget=None):
    """Search angular resolution, row count and support radius jointly.

    For each candidate, test both diagonal choices over a complete ray-phase
    interval. Choose the strongest feasible requested inflation blend while
    balancing topology size. Reserve a core gap of at least 0.6 ring edges.
    """
    reach=pin.radius+(pin.wire.protrusion if pin.wire else 0.)
    H=max([0.]+[z.distances[-1] for z in zones])
    if limit<=reach+H: raise ValueError("No clearance for requested inflation")
    desired=reach+H+supportFraction*(limit-reach-H)
    count=max(angularPoints,seeds.seedFor(pin.name).circumferentialPoints or seeds.pinCircumferentialPoints,
              int(np.ceil(2*np.pi*desired/h)))
    if pin.wire:
        seed=seeds.seedFor(pin.wire.name)
        count=max(count,int(np.ceil(2*desired/pin.wire.diameter*(seed.circumferentialPoints or seeds.wireCircumferentialPoints))))
    for name in [pin.name]+([pin.wire.name] if pin.wire else []):
        sp=seeds.seedFor(name).surfaceSpacing
        if sp: count=max(count,int(np.ceil(2*np.pi*desired/sp)))
    for zone in zones: count=max(count,int(np.ceil(2*np.pi*desired/zone.tangentialSpacing)))
    rows=max(radialCells,1+max([0]+[z.layers for z in zones]),
             int(np.ceil(gapTarget/2)) if gapTarget is not None else 1)
    profile=_radialProfile(pin,0.,chordTolerance)
    best=None; feasible=[]
    # Match support edge lengths across neighbors and retain sufficient
    # clearance for a reasonably shaped stationary core.
    counts=sorted(set(int(np.ceil(count*f/8))*8 for f in (1,1.25,1.5,1.75,2,2.25,2.5,3)))
    for N in counts:
        radius=min(desired,limit/(1+.60*2*np.pi/N))
        if radius<=reach+H: continue
        phase=np.linspace(0.,2*np.pi/N,33) if pin.wire else np.zeros(1)
        for nr in range(rows,rows+3):
            # The full ray phase with a single diagonal orientation removes
            # the previous angular-address-dependent diagonal selection.
            for exponent in (.65,.8,1.,1.2):
                plan=RingPlan(pin,profile,radius,N,nr,zones,0.,0.,chordTolerance,exponent)
                base=plan.coords(phase,blend=0.)
                exact=plan.coords(phase,blend=1.) if zones else base
                for alpha in ([1.,.75,.5,.3,.2,.1,0.] if zones else [1.]):
                    qmin=float(_diagonalQuality(base+alpha*(exact-base)).min())
                    candidate=RingPlan(pin,profile,radius,N,nr,zones,alpha,qmin,chordTolerance,exponent)
                    if best is None or qmin>best.quality: best=candidate
                    if qmin>=target:
                        feasible.append(candidate); break
        if feasible and N>=min(c.count for c in feasible)*1.25: break
    if feasible:
        # Prefer a margin over 0.3 and reasonable topology size.
        return min(feasible,key=lambda c:c.count*c.rows*(1+.6*(1-c.blend))/(c.quality**2))
    if best is None: raise RuntimeError("No valid support ring design")
    return best


def qualityRadialLayers(g,seeds,zones,refinement,chordTolerance,angularPoints,
                        radialCells,supportFraction,minQuality,maxElements,
                        gradingLevels,sizeGrowth, optimizeAxial=False, gapTarget=None, coreSizeFactor=1.):
    """Build stationary core plus quality-balanced radial annular blocks.

    Inflation is a target under this algorithm, not an exact prescribed
    height. Every selected zone records actual achieved thickness and the
    retained fraction of the requested inflation distribution.
    """
    from .triangleOptimization import optimizeStripDiagonals
    h=seeds.fluidSpacing(g); duct=g.duct.section(chordTolerance)
    centers=np.array([p.center for p in g.pins]); zoneMap={z.surface:z for z in zones}
    allowed={n for p in g.pins for n in (p.name,p.wire.name if p.wire else p.name)}
    if len(zoneMap)!=len(zones) or not set(zoneMap)<=allowed: raise ValueError("Invalid radial inflation patches")
    target=max(.32,float(minQuality),float(refinement.targetQuality))
    plans=[]
    for i,pin in enumerate(g.pins):
        distances=np.linalg.norm(centers-centers[i],axis=1); distances[i]=np.inf
        limit=min(distances.min()/2,duct.boundary.distance(sh.Point(pin.center)))
        local=tuple(zoneMap[n] for n in (pin.name,pin.wire.name if pin.wire else "") if n in zoneMap)
        plans.append(_planRing(pin,limit,h,seeds,local,angularPoints,radialCells,supportFraction,target,chordTolerance,gapTarget))
    rings=[plan.coords([0.],blend=0.)[0,-1] for plan in plans]
    points,core,outerIds,coreStats=qualityCore(duct,rings,h*coreSizeFactor,seeds.ductSpacing(g.duct,h),
        target,gradingLevels,sizeGrowth)
    elements=[core]; strips=[]; blocks=[]; offset=len(core)
    for plan,outer in zip(plans,outerIds):
        inner=[]
        for j in range(plan.rows):
            ids=np.arange(len(points),len(points)+plan.count)
            points=np.vstack((points,np.zeros((plan.count,2))))
            inner.append(ids)
        for j,(a,b) in enumerate(zip(inner,[*inner[1:],outer])):
            aa=np.roll(a,-1); bb=np.roll(b,-1)
            t=np.vstack((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa))))
            alt=np.vstack((np.column_stack((a,b,aa)),np.column_stack((b,bb,aa))))
            elements.append(t if (j-plan.rows)%2==1 else alt); offset+=len(t)
        blocks.append((plan,np.asarray(inner)))
    tri=np.vstack(elements)
    def sectionsAt(z):
        sections=np.repeat(points[None],len(z),axis=0)
        for plan,ids in blocks:
            phase=np.zeros(len(z)) if plan.pin.wire is None else np.array([plan.pin.wire.angle(zz)-plan.pin.wire.angle(0.) for zz in z])
            coords=plan.coords(phase)
            sections[:,ids.ravel(),:]=coords[:,:-1].reshape(len(z),-1,2)
        return sections
    requested=seeds.forSpan(g,g.length).axialPlanes
    z=np.linspace(0.,g.length,requested)
    # Optional axial quality search uses actual prism metric for representative
    # planes. No arbitrary shape metric substitution. The coarsest successful
    # interval is retained, within the requested element budget.
    axialAudit=[]
    if optimizeAxial:
        maxIntervals=maxElements//len(tri)
        intervals=sorted(set(min(maxIntervals,max(requested-1,int(np.ceil((requested-1)*f))))
                             for f in (1,1.5,2,2.5,3,3.5,4,4.5,5,6)))
        best=None
        for nInt in intervals:
            if nInt<requested-1: continue
            dz=g.length/nInt
            # Sample phase throughout the span, including the actual final interval.
            starts=np.linspace(0.,g.length-dz,min(nInt,25))
            lower=sectionsAt(starts); upper=sectionsAt(starts+dz)
            common=np.concatenate((lower,upper))
            t0=tri
            n=len(points); wedge=np.column_stack((t0,t0+n))
            qmin=1.
            for lo,hi in zip(lower,upper):
                xyz=np.vstack((np.column_stack((lo,np.zeros(n))),np.column_stack((hi,np.full(n,dz)))))
                qmin=min(qmin,float(prismQuality(xyz,wedge)["quality"].min()))
            axialAudit.append(dict(intervals=nInt,spacing=float(dz),sampledMinimumQuality=qmin))
            if best is None or qmin>best[0]: best=(qmin,nInt)
            if qmin>=.31: best=(qmin,nInt); break
        if best is not None: z=np.linspace(0.,g.length,best[1]+1)
    if len(tri)*(len(z)-1)>maxElements: raise MemoryError("Quality-balanced radial mesh exceeds element budget")
    xy=sectionsAt(z)
    flips=0
    bd,_,_,nc=simplexTopology(tri,len(points))
    if nc!=1: raise RuntimeError("Disconnected radial mesh")
    n=len(points); wedge=np.column_stack((tri,tri+n))
    sectionMin=[]; prismMin=[]
    sections=[np.column_stack((q,np.full(n,zz))) for q,zz in zip(xy,z)]
    for i,q in enumerate(xy):
        d=elementQuality(q,tri)
        if np.any(d["measure"]<=0): raise RuntimeError("Inverted triangle in quality-balanced radial mesh")
        sectionMin.append(float(d["quality"].min()))
        if i:
            d3=prismQuality(np.vstack(sections[i-1:i+1]),wedge)
            if np.any(d3["minimumDeterminant"]<=0): raise RuntimeError("Nonpositive prism Jacobian")
            prismMin.append(float(d3["quality"].min()))
    d=elementQuality(xy[0],tri)
    _,tags=g.clearance(np.column_stack((xy[0][bd].mean(axis=1),np.zeros(len(bd)))))
    stats=[]; design=[]
    for plan,ids in blocks:
        phase=np.zeros(len(z)) if plan.pin.wire is None else np.array([plan.pin.wire.angle(zz)-plan.pin.wire.angle(0.) for zz in z])
        _,report=plan.coords(phase,withStats=True)
        for zone in plan.zones:
            stats.append(dict(requestedSurface=zone.surface,firstHeight=zone.firstHeight,layers=zone.layers,
                growth=zone.growth,totalThickness=float(zone.distances[-1]),ranges=[],
                retainedInflationBlend=plan.blend,**report.get(zone.surface,{})))
        design.append(dict(pin=plan.pin.name,angularPoints=plan.count,radialRows=plan.rows,
            supportRadius=plan.radius,predictedMinimumQuality=plan.quality,inflationBlend=plan.blend,radialExponent=plan.exponent))
    metrics=dict(nodes=n,triangles=len(tri),minimumTriangleQuality=float(d["quality"].min()),
        minimumTriangleArea=float(d["measure"].min()),qualityP01=float(np.quantile(d["quality"],.01)),
        meshArea=float(d["measure"].sum()),inflationZones=stats,coreElements=len(core),coreQuality=coreStats,
        ringDesign=design,sectionMinimumQualities=sectionMin,intervalMinimumQualities=prismMin,
        gapTarget=gapTarget,coreSizeFactor=coreSizeFactor,
        finalLayerWorstCell=int(np.argmin(elementQuality(xy[-1],tri)["quality"])),
        finalLayerWorstCentroid=xy[-1][tri[np.argmin(elementQuality(xy[-1],tri)["quality"])]].mean(axis=0).tolist(),
        finalAnnulusMinimumQuality=float(elementQuality(xy[-1],tri[len(core):])["quality"].min()),
        axialQualitySearch=axialAudit,requestedMinimumQuality=float(minQuality),
        qualityTargetMet=bool(min(sectionMin)>=minQuality),dynamicWallTags=True,
        inflationMethod="quality_balanced_patch_radial_targets",sweepMethod="quality_balanced_staggered_angular",
        requestedAxialStations=requested,insertedAxialStations=len(z)-requested,optimizedStripDiagonals=flips)
    mesh=SectionMesh(0.,xy[0],tri,bd,metrics)
    mesh.bindSurfaces(g.components,{c.name:bd[tags==c.name] for c in g.components},approximate=True)
    mesh.geometryFingerprint=geometryFingerprint(g)
    return mesh,sections,z
