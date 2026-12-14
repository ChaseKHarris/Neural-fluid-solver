"""Compact, geometry-following prism mesh for one concentric wrapped cylinder.

The reference section is discretized once and rigidly rotated with the wire.
The mesh is a full Cartesian 3D mesh, not a screw-reduced flow formulation.
Near-wall transverse offset sites are protected through triangulation; they
are not guaranteed wall-normal prism stacks or a qualified y-plus mesh.
"""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from shapely.geometry import Polygon
from scipy.spatial import Delaunay,cKDTree
from .mesh import SectionMesh
from .quality import elementQuality,prismQuality
from .prisms import buildPrismMesh
from .topology import simplexTopology
from numericalResearch.geometry.domainProfiles import bundleProfile


def _rot(x,angle):
    c,s=np.cos(angle),np.sin(angle)
    return x@np.array([[c,s],[-s,c]])


def _arc(center,r,a,b,h,tol):
    step=min(h,2*r*np.arccos(1-min(tol/r,.5)))
    theta=np.linspace(a,b,1+max(1,int(np.ceil((b-a)*r/step))))
    return center+r*np.column_stack((np.cos(theta),np.sin(theta)))


def _reference(profile,h,first,ratio,tol):
    pin=profile.pins[0]; wire=pin.wire; R=pin.radius; r=wire.diameter/2
    angle=wire.angle(0.); center=np.array([R+r-wire.overlap,0.])
    bridge=_rot(wire.bridge(pin,0.),-angle)
    pa=np.arctan2(bridge[0,1],bridge[0,0]); wa=np.arctan2(bridge[1,1],bridge[1,0]-center[0])
    arc=_arc(np.zeros(2),R,pa,2*np.pi-pa,h,tol)
    wrap=_arc(center,r,-wa,wa,h,tol)
    arc[[0,-1]]=bridge[[0,3]]; wrap[[0,-1]]=bridge[[2,1]]
    inner=np.vstack((arc,wrap))
    patch=np.array([pin.name]*(len(arc)-1)+[wire.name]*(len(wrap)+1))
    A=profile.duct.size
    # Preserve actual circular arc and tangent-bridge endpoints. Subdivide
    # selected segments in the tip gap without resampling across corners.
    pts=[]; labels=[]
    for a,b,name in zip(inner,np.roll(inner,-1,axis=0),patch):
        gap=A-max(np.linalg.norm(a),np.linalg.norm(b))
        n=max(1,int(np.ceil(np.linalg.norm(b-a)/min(h,ratio*gap))))
        pts.extend(a+(b-a)*j/n for j in range(n)); labels.extend([name]*n)
    inner=np.array(pts); labels=np.array(labels)
    theta=np.mod(np.arctan2(inner[:,1],inner[:,0]),2*np.pi)
    # Order monotonically in angle; original contour is CCW.
    order=np.argsort(theta); theta=theta[order]; inner=inner[order]; labels=labels[order]
    out=[]
    maxArc=min(h,2*A*np.arccos(1-min(tol/A,.5)))
    for a,b in zip(theta,np.roll(theta,-1)):
        d=(b-a)%(2*np.pi); n=max(1,int(np.ceil(A*d/maxArc)))
        out.extend(a+d*j/n for j in range(n))
    outer=A*np.column_stack((np.cos(out),np.sin(out)))
    region=Polygon(outer,[inner])
    if not region.is_valid or region.area<=0: raise RuntimeError("Invalid reference section")
    p=np.vstack((inner,outer)); nbound=len(p)
    edges=np.vstack((np.column_stack((np.arange(len(inner)),np.roll(np.arange(len(inner)),-1))),
        np.column_stack((np.arange(len(inner),nbound),np.roll(np.arange(len(inner),nbound),-1)))))
    tags=np.r_[labels,np.repeat(profile.duct.name,len(outer))]
    # Seed near-wall sites first. Radial offset of edge midpoints is used
    # instead of extrapolating a full contour across the narrow wire gap.
    # The actual nearest-wall distances are measured after the mesh is built.
    protected=[]; accepted={}
    tree=cKDTree(p)
    for wall,name,sign,walltags in ((inner,pin.name,1,labels),
        (outer,profile.duct.name,-1,np.repeat(profile.duct.name,len(outer)))):
        mid=(wall+np.roll(wall,-1,axis=0))/2
        u=mid/np.linalg.norm(mid,axis=1)[:,None]
        for x,tag in zip(mid+sign*first*u,walltags):
            if not sh.contains_xy(region,*x) or tree.query(x)[0]<first*.5: continue
            if protected and np.linalg.norm(np.asarray(protected)-x,axis=1).min()<first*.9: continue
            protected.append(x); accepted[tag]=accepted.get(tag,0)+1
    if not protected: raise RuntimeError("No valid near-wall offset sites")
    p=np.vstack((p,protected)); fixedEnd=len(p)
    X,Y=np.meshgrid(np.arange(-A,A,h),np.arange(-A,A,h*np.sqrt(3)/2)); X[1::2]+=h/2
    core=np.column_stack((X.ravel(),Y.ravel()))
    core=core[sh.contains_xy(region,*core.T)]
    core=core[cKDTree(p).query(core)[0]>.65*h]
    core=core[sh.distance(sh.points(core),region.boundary)>1.4*first]
    p=np.vstack((p,core))
    for iteration in range(9):
        t=Delaunay(p).simplices.copy()
        allEdges=np.unique(np.sort(np.vstack((t[:,[0,1]],t[:,[1,2]],t[:,[2,0]])),axis=1),axis=0)
        eset=set(map(tuple,allEdges))
        missing=np.array([tuple(sorted(e)) not in eset for e in edges])
        if not missing.any(): break
        if iteration==8: raise RuntimeError("Reference boundary recovery exhausted")
        bad=edges[missing]; ids=np.arange(len(p),len(p)+len(bad))
        p=np.vstack((p,p[bad].mean(axis=1)))
        edges=np.vstack((edges[~missing],np.column_stack((bad[:,0],ids)),np.column_stack((ids,bad[:,1]))))
        tags=np.r_[tags[~missing],tags[missing],tags[missing]]
    t=t[sh.contains_xy(region,*p[t].mean(axis=1).T)]
    q=elementQuality(p,t); neg=q["measure"]<0; t[neg]=t[neg][:,[0,2,1]]
    q=elementQuality(p,t); bd,_,_,nc=simplexTopology(t,len(p))
    if nc!=1 or np.any(q["measure"]<=0) or not np.array_equal(np.unique(t),np.arange(len(p))):
        raise RuntimeError("Invalid reference triangulation or discarded seed")
    if not np.array_equal(np.unique(np.sort(edges,axis=1),axis=0),bd) or not np.isclose(q["measure"].sum(),region.area,rtol=1e-9):
        raise RuntimeError("Reference triangulation lost a physical edge")
    p=_rot(p,angle)
    q=elementQuality(p,t)
    stats=[dict(requestedSurface=name,ranges=[],acceptedColumns=count,
        requestedRadialOffset=first) for name,count in accepted.items()]
    s=SectionMesh(0.,p,t,bd,dict(meshArea=float(q["measure"].sum()),
        minimumTriangleQuality=float(q["quality"].min()),minimumTriangleArea=float(q["measure"].min()),
        inflationZones=stats,coreElements=len(t),protectedNodeIds=list(range(nbound,fixedEnd)),
        nearWallOffset=first,method="gap_graded_reference_section"))
    s.bindSurfaces(profile.components,{c.name:edges[tags==c.name] for c in profile.components},approximate=True)
    return s


@dataclass(frozen=True)
class SingleHelixMeshSettings:
    """Search compact meshes for a centered wrapped pin in a circular duct.

    sizeCandidates and offsetCandidates are transverse sizing/offset distances
    in metres. axialIntervalCandidates are integer counts over the full span.
    Select the lowest prism count that satisfies the 2D and 3D quality gates.
    Chord error is checked independently against the original implicit walls.
    """
    sizeCandidates: tuple=(.0012,.001,.0008)
    offsetCandidates: tuple=(.00020,.00022,.00024)
    gapRatios: tuple=(1.,.8)
    axialIntervalCandidates: tuple=tuple(range(48,113,8))
    chordTolerance: float=35e-6
    minQuality: float=.3
    minTriangleQuality: float=.3
    maxWallResidual: float=75e-6
    maxElements: int=45_000

    def generate(self,geometry):
        g=bundleProfile(geometry)
        if len(g.pins)!=1 or g.pins[0].center!=(0.,0.) or not g.pins[0].wire or g.duct.shape!="circle":
            raise ValueError("Single-helix sweep requires one centered wrapped pin and circular duct")
        w=g.pins[0].wire
        if not w.junctionFill or w.secondaryJunctionFill: raise ValueError("Primary tangent fill required; no secondary junctions")
        audit=[]; best=None
        for h in self.sizeCandidates:
            for first in self.offsetCandidates:
                for ratio in self.gapRatios:
                    try: s=_reference(g,h,first,ratio,self.chordTolerance)
                    except (RuntimeError,ValueError) as exc:
                        audit.append(dict(size=h,offset=first,ratio=ratio,failure=str(exc))); continue
                    if s.metrics["minimumTriangleQuality"]<self.minTriangleQuality: continue
                    n=s.nodeCount; wedge=np.column_stack((s.cells,s.cells+n))
                    # A single interval suffices for candidate shape evaluation:
                    # all other intervals are rigid rotations of this one.
                    for intervals in self.axialIntervalCandidates:
                        cells=s.cellCount*intervals
                        if cells>self.maxElements or (best is not None and cells>=best[0]): continue
                        dz=g.length/intervals; a=w.angle(dz)-w.angle(0.)
                        xyz=np.vstack((np.column_stack((s.points,np.zeros(n))),
                            np.column_stack((_rot(s.points,a),np.full(n,dz)))))
                        q=prismQuality(xyz,wedge); qmin=float(q["quality"].min())
                        audit.append(dict(size=h,offset=first,ratio=ratio,intervals=intervals,cells=cells,
                            triangleMinimum=s.metrics["minimumTriangleQuality"],prismMinimum=qmin))
                        if qmin>self.minQuality and q["minimumDeterminant"].min()>0:
                            best=(cells,s,intervals,h,first,ratio); break
        if best is None: raise RuntimeError(f"No compact helix mesh meets quality gate; candidates={audit}")
        _,s,intervals,h,first,ratio=best
        z=np.linspace(0.,g.length,intervals+1)
        xyz=np.vstack([np.column_stack((_rot(s.points,w.angle(zz)-w.angle(0.)),np.full(s.nodeCount,zz))) for zz in z])
        mesh=buildPrismMesh(g,s,xyz,z,self.minQuality)
        if mesh.metrics["wallCentroidResidualMax"]>self.maxWallResidual:
            raise RuntimeError(f"Wall geometry gate failed: {mesh.metrics['wallCentroidResidualMax']}")
        # Record actual near-wall nodal spacing in the reference polygon.
        from shapely.geometry import LineString
        protected=np.asarray(s.metrics["protectedNodeIds"])
        boundary=sh.union_all([LineString(s.points[e]) for e in s.boundaryEdges])
        heights=sh.distance(sh.points(s.points[protected]),boundary)
        mesh.metrics.update(sweepMethod="rigid_helical_reference_section",requestedMinimumQuality=self.minQuality,
            qualityTargetMet=True,triangleMinimum=s.metrics["minimumTriangleQuality"],
            selectedSize=h,selectedRadialOffset=first,selectedGapRatio=ratio,meshSearch=audit,
            protectedOffsetSites=len(protected),offsetDistanceMin=float(heights.min()),
            offsetDistanceMedian=float(np.median(heights)),offsetDistanceMax=float(heights.max()),
            boundaryLayerQualified=False)
        mesh.bindDomain(geometry)
        return mesh
