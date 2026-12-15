"""Geometry-only Q8 wall-face experiment; no additional field unknowns."""
import numpy as np
import shapely as sh


def quad8Shape(r: float,s: float) -> np.ndarray:
    """Serendipity face: four corners then four edge midpoints, on [-1,1]^2."""
    a=np.array([-1,1,1,-1]);b=np.array([-1,-1,1,1])
    return np.r_[.25*(1+a*r)*(1+b*s)*(a*r+b*s-1),
                .5*(1-r*r)*(1-s),.5*(1+r)*(1-s*s),
                .5*(1-r*r)*(1+s),.5*(1-r)*(1-s*s)]


def curvedWallExperiment(points,faces,geometry,chordTolerance=1e-6):
    """Shared projected midside geometry nodes on exposed walls.

    Projection is transverse onto the nominal faceted cross-section, not a
    physical normal projection. Measures geometry residual only, and is not
    a curved volume-element or solver implementation.
    """
    from numericalResearch.geometry.domainProfiles import bundleProfile
    g=bundleProfile(geometry)
    edges=np.sort(np.stack((faces,np.roll(faces,-1,axis=1)),axis=-1),axis=-1)
    unique,inverse=np.unique(edges.reshape(-1,2),axis=0,return_inverse=True)
    midpoint=points[unique].mean(axis=1);projected=midpoint.copy()
    for z in np.unique(midpoint[:,2]):
        ids=np.flatnonzero(midpoint[:,2]==z)
        boundary=g.section(float(z),chordTolerance).boundary
        segment=sh.shortest_line(sh.points(midpoint[ids,:2]),boundary)
        projected[ids,:2]=sh.get_coordinates(sh.get_point(segment,1))
    mid=projected[inverse.reshape(-1,4)]
    corners=points[faces];q8=np.concatenate((corners,mid),axis=1)
    linear=[];curved=[]
    for r in (-.75,0.,.75):
        for s in (-.75,0.,.75):
            N=.25*(1+np.array([-1,1,1,-1])*r)*(1+np.array([-1,-1,1,1])*s)
            a=corners.transpose(0,2,1)@N;b=q8.transpose(0,2,1)@quad8Shape(r,s)
            linear.append(np.abs(g.clearance(a)[0]));curved.append(np.abs(g.clearance(b)[0]))
    a,b=np.asarray(linear).ravel(),np.asarray(curved).ravel()
    def summary(v):return dict(rmsUm=float(np.sqrt(np.mean(v*v))*1e6),p99Um=float(np.quantile(v,.99)*1e6),maxUm=float(v.max()*1e6))
    return dict(faces=len(faces),geometryMidpoints=len(unique),linear=summary(a),quadratic=summary(b),
                maxMidpointMoveUm=float(np.linalg.norm(projected-midpoint,axis=1).max()*1e6),
                note="Boundary-only geometry experiment; no curved volume Jacobian or CFD validity established."),a,b
