"""Physical bundle mesh seeds. Counts are resolution targets, not exact final counts."""
from dataclasses import dataclass, replace
from numbers import Integral
import numpy as np
import shapely as sh
from shapely.geometry import LineString
from shapely.ops import nearest_points

@dataclass(frozen=True)
class SurfaceSeed:
    """Named component resolution targets; spacing and lengths are SI.

    Circumferential count is for circles; pointsPerFace is for polygon ducts.
    Axial spacing is a maximum interval in a shared axial sweep.
    """
    surface: str
    circumferentialPoints: int | None = None
    pointsPerFace: int | None = None
    axialSpacing: float | None = None
    surfaceSpacing: float | None = None

    def __post_init__(self) -> None:
        from numericalResearch.geometry import PrimitiveDomain
        if isinstance(self.surface, PrimitiveDomain):
            object.__setattr__(self, 'surface', self.surface.name)
        if not isinstance(self.surface, str) or not self.surface:
            raise ValueError('Surface seed requires a primitive name')
        for value in (self.circumferentialPoints, self.pointsPerFace):
            if value is not None and (not isinstance(value, Integral) or value < 2):
                raise ValueError("Seed counts must be integers >= 2")
        for value in (self.axialSpacing, self.surfaceSpacing):
            if value is not None and (not np.isfinite(value) or value <= 0):
                raise ValueError("Seed spacing must be positive and finite")


@dataclass(frozen=True)
class BundleSeeds:
    pinCircumferentialPoints: int = 96  # nominal full-circle count before wire bias
    wireCircumferentialPoints: int = 48  # nominal full-circle count (exposed arc only retained)
    wireBias: float = 2.0  # maximum pin seed density multiplier facing its wire
    minimumGapCells: int = 6  # target intervals across smallest sampled open gap
    maximumGapCells: int = 10  # target intervals across largest sampled open gap
    axialPlanes: int = 17  # includes both end planes of requested axial span
    fluidGapDivisor: float = 15.0  # conservative minimum clearance / nominal core spacing
    fluidSize: float | None = None
    surfaceSeeds: tuple[SurfaceSeed, ...] = ()

    def __post_init__(self):
        if self.fluidSize is not None and (not np.isfinite(self.fluidSize) or self.fluidSize <= 0):
            raise ValueError("Positive fluid size required")
        names = [seed.surface for seed in self.surfaceSeeds]
        if len(names) != len(set(names)):
            raise ValueError("Duplicate surface seed")
        counts=(self.pinCircumferentialPoints,self.wireCircumferentialPoints,self.minimumGapCells,self.maximumGapCells,self.axialPlanes)
        if any(not isinstance(v,Integral) or isinstance(v,bool) for v in counts) or min(counts[:2])<8 or min(counts[2:])<2 or self.maximumGapCells<self.minimumGapCells or not np.isfinite(self.wireBias) or self.wireBias<1 or not np.isfinite(self.fluidGapDivisor) or self.fluidGapDivisor<=0: raise ValueError('Invalid bundle seed controls')

    def seedFor(self, name: str) -> SurfaceSeed:
        """Return the requested per-component controls, or unconstrained defaults."""
        return next((seed for seed in self.surfaceSeeds if seed.surface == name), SurfaceSeed(name))

    def validateGeometry(self, geometry) -> None:
        """Reject names and seed types unsupported by the selected geometry."""
        names = {component.name: component for component in geometry.components}
        for seed in self.surfaceSeeds:
            if seed.surface not in names:
                raise ValueError(f"Unknown seeded surface: {seed.surface}")
            component = names[seed.surface]
            polygon = getattr(component, "shape", None) in ("hexagon", "triangle")
            if seed.pointsPerFace is not None and not polygon:
                raise ValueError("Per-face seeds require a polygon duct")
            if seed.circumferentialPoints is not None and polygon:
                raise ValueError("Use per-face seeds on polygon ducts")

    def forSpan(self, geometry, length: float) -> "BundleSeeds":
        """Resolve axial seed requests to a common conforming axial partition."""
        self.validateGeometry(geometry)
        planes = max([self.axialPlanes] + [
            int(np.ceil(length / seed.axialSpacing)) + 1
            for seed in self.surfaceSeeds if seed.axialSpacing is not None
        ])
        return replace(self, axialPlanes=planes)

    def ductSpacing(self, duct, default: float) -> float:
        """Maximum circumferential/face segment spacing for a named duct."""
        seed = self.seedFor(duct.name)
        h = default
        if seed.surfaceSpacing is not None:
            h = min(h, seed.surfaceSpacing)
        if seed.circumferentialPoints is not None:
            h = min(h, 2 * np.pi * duct.size / seed.circumferentialPoints)
        if seed.pointsPerFace is not None:
            h = min(h, 2 * duct.size * np.tan(np.pi / len(duct.normals)) / seed.pointsPerFace)
        return h

    def fluidSpacing(self,geometry):
        """Nominal core size from the conservative, all-phase positive clearance."""
        self.validateGeometry(geometry)
        if self.fluidSize is not None:
            return self.fluidSize
        gap=float(geometry.minimumGap)
        if not np.isfinite(gap) or gap<=0: raise ValueError("Gap-based seeding requires a positive minimum clearance")
        return gap/self.fluidGapDivisor

    def segmentSpacing(self,pin,wall,z,default,limit=None):
        """Maximum chord lengths; geometry chord tolerance may impose more nodes."""
        n=len(wall)
        if pin is None: return np.full(n,default)
        mid=(wall+np.roll(wall,-1,axis=0))/2; rel=mid-pin.center
        pinSeed = self.seedFor(pin.name)
        count = pinSeed.circumferentialPoints or self.pinCircumferentialPoints
        h = np.full(n, 2*np.pi*pin.radius/count)
        if pinSeed.surfaceSpacing is not None:
            h = np.minimum(h, pinSeed.surfaceSpacing)
        if pin.wire:
            w=pin.wire; c=w.center(pin,z); phase=(c-pin.center)/np.linalg.norm(c-pin.center)
            cosine=rel@phase/np.maximum(np.linalg.norm(rel,axis=1),1e-30)
            h/=1+(self.wireBias-1)*np.maximum(cosine,0)**4
            pinDist=np.abs(np.linalg.norm(rel,axis=1)-pin.radius)
            wireDist=np.abs(np.linalg.norm(mid-c,axis=1)-w.diameter/2)
            wireMask=(wireDist<pinDist)|(np.linalg.norm(rel,axis=1)>pin.radius+0.05*w.diameter)
            wireSeed = self.seedFor(w.name)
            count = wireSeed.circumferentialPoints or self.wireCircumferentialPoints
            target = np.pi*w.diameter/count
            if wireSeed.surfaceSpacing is not None:
                target = min(target, wireSeed.surfaceSpacing)
            h[wireMask] = np.minimum(h[wireMask], target)
        return h if limit is None else np.minimum(h,limit)

    def gapSites(self,g,z,core,tol):
        """Seed fluid segments between neighboring component contours and the duct.
        Target counts interpolate with gap size. Skip closed/obstructed paths;
        points already inside reserved wall layers are not core sites.
        """
        solids=g.assembly.componentSections(z,tol) if hasattr(g,'assembly') else g.componentSections(z,tol)
        full=g.section(z,tol); paths=[]; seen=set()
        def add(a,b,sa,sb):
            p,q=nearest_points(sa,sb); u=np.asarray(p.coords[0]); v=np.asarray(q.coords[0]); gap=float(np.linalg.norm(v-u))
            if gap<=1e-12: return
            l=LineString([u+(v-u)*1e-6,v-(v-u)*1e-6])
            if not full.buffer(1e-10).covers(l): return
            key=tuple(np.round(np.r_[u,v],10))
            if key in seen: return
            seen.add(key); paths.append((a,b,u,v,gap))
        pins=g.pins; centers=np.array([p.center for p in pins]); ds=np.linalg.norm(centers[:,None]-centers[None,:],axis=-1); positive=ds[ds>0]; pitch=positive.min() if len(positive) else np.inf
        for i,p in enumerate(pins):
            for j in range(i+1,len(pins)):
                q=pins[j]
                if ds[i,j]>1.05*pitch: continue
                add(p.name,q.name,solids[p.name],solids[q.name])
                if p.wire: add(p.wire.name,q.name,solids[p.wire.name],solids[q.name])
                if q.wire: add(p.name,q.wire.name,solids[p.name],solids[q.wire.name])
                if p.wire and q.wire: add(p.wire.name,q.wire.name,solids[p.wire.name],solids[q.wire.name])
            if np.linalg.norm(p.center)>=np.linalg.norm(centers,axis=1).max()-1e-10:
                add(p.name,g.duct.name,solids[p.name],g.duct.section(tol).boundary)
                if p.wire: add(p.wire.name,g.duct.name,solids[p.wire.name],g.duct.section(tol).boundary)
        if not paths: return np.empty((0,2)),[]
        lo=min(x[-1] for x in paths); hi=max(x[-1] for x in paths); sites=[]; meta=[]
        for a,b,u,v,gap in paths:
            n=int(round(self.minimumGapCells+(self.maximumGapCells-self.minimumGapCells)*(gap-lo)/max(hi-lo,1e-15)))
            h=gap/n; pp=u+np.arange(1,n)[:,None]*(v-u)/n
            mask=sh.contains_xy(core,pp[:,0],pp[:,1]) & (sh.distance(sh.points(pp),core.boundary)>.15*h)
            sites.extend(pp[mask]); meta.append(dict(surfaceA=a,surfaceB=b,gap=gap,targetCells=n,eligibleCoreSites=int(mask.sum()),endpoints=[u.tolist(),v.tolist()]))
        return np.asarray(sites).reshape(-1,2),meta


def resolvedGapCounts(points,triangles,gaps):
    """Count distinct positive-length intervals of the mesh along each gap probe."""
    edges=np.unique(np.sort(np.vstack([triangles[:,[0,1]],triangles[:,[1,2]],triangles[:,[2,0]]]),axis=1),axis=0)
    lines=sh.linestrings(points[edges]); tree=sh.STRtree(lines)
    for gap in gaps:
        a,b=np.asarray(gap['endpoints']); v=b-a; line=LineString([a,b]); ids=tree.query(line,predicate='intersects')
        intersections=sh.intersection(lines[ids],line); xy=sh.get_coordinates(intersections); t=np.clip((xy-a)@v/np.dot(v,v),0,1)
        u=np.sort(np.r_[0.,t,1.]); u=u[np.r_[True,np.diff(u)>1e-7]]
        gap['resolvedIntervals']=int(len(u)-1)
    return gaps
