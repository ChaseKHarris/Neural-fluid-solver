"""Optional wire-to-neighbor-pin tangent bridges in transverse sections."""
import numpy as np


def tangentBridge(center, R, wireCenter, r, fill):
    """Vectorized four endpoints [pin+, wire+, wire-, pin-] in XY.

    For a positive gap the initial wire tangent is the one through the nearest
    point of the target pin. Even infinitesimal positive fill bridges a finite
    gap; zero fill must be handled by the caller. At 1 the tangent is common.
    """
    C=np.asarray(center,float); W=np.asarray(wireCenter,float); delta=W-C
    d=np.linalg.norm(delta,axis=-1); u=delta/d[...,None]; v=np.stack((-u[...,1],u[...,0]),axis=-1)
    if np.any(d<=R-r): raise ValueError('Wire contained in target pin; tangent bridge undefined')
    # Intersecting circles: start at their intersection; separated: nearest pin point.
    cosStart=np.where(d<R+r,(R*R-d*d-r*r)/(2*d*r),-r/np.maximum(d-R,r))
    beta=(1-fill)*np.arccos(np.clip(cosStart,-1,1))+fill*np.arccos(np.clip((R-r)/d,-1,1))
    c=np.cos(beta); s=np.sin(beta); h=d*c+r
    root=np.zeros_like(h) if fill==1 else np.sqrt(np.maximum(0,(R-h)*(R+h)))
    px=h*c+root*s; py=h*s-root*c; wx=d+r*c; wy=r*s
    def xy(x,y): return C+x[...,None]*u+y[...,None]*v
    return np.stack((xy(px,py),xy(wx,wy),xy(wx,-wy),xy(px,-py)),axis=-2)


def candidatePairs(geometry):
    """Only pairs whose swept wire could approach within its tolerance."""
    for p in geometry.pins:
        w=p.wire
        if not w or not w.secondaryJunctionFill: continue
        reach=p.radius+w.diameter-w.overlap
        for q in geometry.pins:
            if q is p: continue
            if np.linalg.norm(np.asarray(p.center)-q.center)-reach-q.radius<=w.secondaryGapTolerance+1e-12:
                yield p,q


def secondaryBridges(geometry,z):
    """(parent pin, target pin, bridge polygon vertices) at one station."""
    for p,q in candidatePairs(geometry):
        w=p.wire; c=w.center(p,z); gap=np.linalg.norm(c-q.center)-q.radius-w.diameter/2
        if gap<=w.secondaryGapTolerance+1e-12:
            yield p,q,tangentBridge(q.center,q.radius,c,w.diameter/2,w.secondaryJunctionFill)


def bridgeField(xy,b):
    """Signed convex-polygon half-plane field; negative inside."""
    e=np.roll(b,-1,axis=-2)-b; delta=xy[...,None,:]-b
    cross=e[...,0]*delta[...,1]-e[...,1]*delta[...,0]
    orientation=np.sign(np.sum(b[...,0]*np.roll(b[...,1],-1,axis=-1)-b[...,1]*np.roll(b[...,0],-1,axis=-1),axis=-1))
    return np.max(-orientation[...,None]*cross/np.linalg.norm(e,axis=-1),axis=-1)


def secondaryFields(geometry,xyz):
    """Yield sparse index/field/tag contributions for the 3D implicit mesher."""
    z=xyz[:,2]; xy=xyz[:,:2]
    for p,q in candidatePairs(geometry):
        w=p.wire; a=np.deg2rad(w.clockingDeg)+w.handedness*2*np.pi*z/w.pitchLength
        c=np.asarray(p.center)+(p.radius+w.diameter/2-w.overlap)*np.column_stack((np.cos(a),np.sin(a)))
        gap=np.linalg.norm(c-q.center,axis=1)-q.radius-w.diameter/2
        ids=np.flatnonzero(gap<=w.secondaryGapTolerance+1e-12)
        if len(ids):
            b=tangentBridge(q.center,q.radius,c[ids],w.diameter/2,w.secondaryJunctionFill)
            yield ids,bridgeField(xy[ids],b),w.name
