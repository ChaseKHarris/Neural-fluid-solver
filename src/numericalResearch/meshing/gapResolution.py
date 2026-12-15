"""Measured gap resolution of the actual swept mesh (not nominal seed counts)."""
import numpy as np
import shapely as sh
from shapely.geometry import LineString
from shapely.ops import nearest_points,polygonize
from numericalResearch.geometry.domainProfiles import bundleProfile
from .topology import simplexTopology
from .quality import elementQuality


def gapAudit(mesh,geometry,target,stations=7):
    """Count positive-length cell intervals along open shortest patch-to-patch probes.

    Probe endpoints lie on the discrete boundary. Edge intersections are not
    literal nodal rows; report both interval count and coincident mesh nodes.
    Closed/contacting or obstructed paths are not counted as open fluid gaps.
    """
    g=bundleProfile(geometry); n=int(mesh.metrics["sectionNodeCount"])
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
    tri=mesh.cells.reshape(-1,len(z)-1,6)[:,0,:3]
    bd,_,_,_=simplexTopology(tri,n)
    edges=np.unique(np.sort(tri[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
    pairs=[]
    for i,p in enumerate(g.pins):
        names=[p.name]+([p.wire.name] if p.wire else [])
        for a in names:pairs.append((a,g.duct.name))
        for q in g.pins[i+1:]:
            for a in names:
                for b in [q.name]+([q.wire.name] if q.wire else []):pairs.append((a,b))
    rows=[]
    indices=np.unique(np.rint(np.linspace(0,len(z)-1,min(stations,len(z)))).astype(int))
    for i in indices:
        xy=mesh.points[i*n:(i+1)*n,:2]; zz=float(z[i])
        boundaryLines=sh.linestrings(xy[bd])
        polys=list(polygonize(boundaryLines))
        if not polys:raise RuntimeError("Cannot reconstruct discrete cross-section")
        fluid=max(polys,key=lambda p:p.area)
        _,tags=g.clearance(np.column_stack((xy[bd].mean(axis=1),np.full(len(bd),zz))))
        patches={name:sh.union_all(boundaryLines[tags==name]) for name in set(tags)}
        lines=sh.linestrings(xy[edges]); tree=sh.STRtree(lines); probes=[]
        for a,b in pairs:
            if a not in patches or b not in patches:continue
            pa,pb=nearest_points(patches[a],patches[b])
            u=np.asarray(pa.coords[0]);v=np.asarray(pb.coords[0]);d=v-u;length=float(np.linalg.norm(d))
            if length<=1e-12:continue
            segment=LineString([u,v])
            if not fluid.buffer(1e-10).covers(segment):continue
            hit=tree.query(segment,predicate="intersects")
            intersections=sh.get_coordinates(sh.intersection(lines[hit],segment))
            t=np.clip((intersections-u)@d/length**2,0,1)
            t=np.sort(np.r_[0.,t,1.]);t=t[np.r_[True,np.diff(t)>1e-7]]
            intervals=np.diff(t)*length
            along=(xy-u)@d/length**2
            distance=np.linalg.norm(xy-u-along[:,None]*d,axis=1)
            nodes=int(np.count_nonzero((along>=-1e-7)&(along<=1+1e-7)&(distance<1e-9)))
            probes.append(dict(surfaceA=a,surfaceB=b,gap=length,endpoints=[u.tolist(),v.tolist()],
                resolvedIntervals=len(intervals),nodesOnProbe=nodes,targetCells=target,
                targetMet=bool(len(intervals)>=target),maxInterval=float(intervals.max()),
                minInterval=float(intervals.min()),intersectionFractions=t.tolist()))
        q=elementQuality(xy,tri)
        # The central triangle is not a wall gap. Report size near its centroid
        # using a fixed physical disk, not a count that scales with mesh size.
        central=None
        if len(g.pins)==3:
            centers=np.array([p.center for p in g.pins]);center=centers.mean(axis=0)
            radius=min(np.linalg.norm(centers-center,axis=1))*.25
            mask=np.linalg.norm(xy[tri].mean(axis=1)-center,axis=1)<=radius
            if mask.any():central=dict(triangles=int(mask.sum()),medianEdgeSize=float(np.median(q["size"][mask])),
                radius=float(radius))
        rows.append(dict(station=int(i),z=zz,probes=probes,centerCore=central,
            minimumTriangleQuality=float(q["quality"].min())))
    allProbes=[p for row in rows for p in row["probes"]]
    return dict(targetCells=target,stationChecks=rows,probeCount=len(allProbes),
        targetsMet=sum(p["targetMet"] for p in allProbes),
        minimumIntervals=min((p["resolvedIntervals"] for p in allProbes),default=None),
        smallestGap=min(allProbes,key=lambda p:p["gap"]) if allProbes else None,
        inflationZones=mesh.metrics.get("inflationZones",[]),
        ringDesign=mesh.metrics.get("ringDesign",[]),coreQuality=mesh.metrics.get("coreQuality"),
        radialRows=mesh.metrics.get("radialRows"),angularPoints=mesh.metrics.get("angularPoints"),
        coreSizeFactor=mesh.metrics.get("coreSizeFactor"),boundaryLayerQualified=False)
