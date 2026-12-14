"""Positive-area mesh motion with fixed physical and inflation seed positions."""
import numpy as np
from scipy.optimize import linprog


def untangleTriangles(points, triangles, free, maxPasses=25):
    """Improve invalid vertex stars using their signed-altitude half planes.

    The local linear program maximizes the minimum signed altitude to the
    opposing edges, leaving all prescribed nodes untouched. Changes are
    restricted to a local edge-length scale. Connectivity is not altered.
    This is a repair attempt, not a guarantee of global feasibility.
    """
    from .quality import elementQuality
    p=np.asarray(points,float).copy()
    t=np.asarray(triangles,int)
    movable=np.zeros(len(p),bool); movable[free]=True
    stars=[[] for _ in p]
    for i,cell in enumerate(t):
        for v in cell:
            if movable[v]: stars[v].append(i)
    for _ in range(maxPasses):
        q=elementQuality(p,t)
        bad=np.flatnonzero(q["measure"]<=0)
        if not len(bad): break
        vertices=np.unique(t[bad]); vertices=vertices[movable[vertices]]
        if not len(vertices): break
        changed=0
        for v in vertices:
            cells=t[stars[v]]
            k=np.argmax(cells==v,axis=1)
            a=p[cells[np.arange(len(cells)),(k+1)%3]]
            b=p[cells[np.arange(len(cells)),(k+2)%3]]
            edge=b-a; length=np.linalg.norm(edge,axis=1)
            if np.any(length<=0): continue
            normal=np.column_stack((-edge[:,1],edge[:,0]))/length[:,None]
            scale=max(float(length.max()),float(np.linalg.norm(a-p[v],axis=1).max()),1e-12)
            altitude=np.einsum("ij,ij->i",normal,p[v]-a)/scale
            before=altitude.min()
            if before>0: continue
            # n dot displacement + altitude >= common minimum altitude.
            res=linprog([0.,0.,-1.],A_ub=np.column_stack((-normal,np.ones(len(cells)))),
                b_ub=altitude,bounds=[(-1.,1.),(-1.,1.),(None,None)],method="highs")
            if res.success and res.x[2]>before+1e-10:
                p[v]+=scale*res.x[:2]; changed+=1
        if not changed: break
    return p


def radialTwist(points, geometry, contourNodes, z0, z):
    """Exact rigid rotation in each prescribed seed envelope, taper outside.

    Nonoverlapping support disks are bounded by neighboring pin bisectors and
    duct side planes. This alternative to graph harmonic displacement avoids
    deforming fine triangles immediately next to the rotating obstacles.
    Returns None if a fixed seed envelope cannot fit within its support disk.
    """
    p=np.asarray(points,float); q=p.copy()
    centers=np.array([pin.center for pin in geometry.pins])
    duct=geometry.duct
    for i,pin in enumerate(geometry.pins):
        if not pin.wire: continue
        c=np.asarray(pin.center); delta=p-c; radius=np.linalg.norm(delta,axis=1)
        ids=np.asarray(contourNodes[pin.name],int)
        inner=radius[ids].max()
        others=np.delete(centers,i,axis=0)
        outer=np.linalg.norm(others-c,axis=1).min()/2 if len(others) else np.inf
        if duct.shape=="circle":
            outer=min(outer,duct.size-np.linalg.norm(c))
        else:
            outer=min(outer,duct.size-np.max(duct.normals@c))
        if outer<=inner: return None
        active=radius<outer
        s=np.clip((radius[active]-inner)/(outer-inner),0,1)
        blend=1-s*s*(3-2*s)
        angle=(pin.wire.angle(z)-pin.wire.angle(z0))*blend
        dx,dy=delta[active].T
        q[active]=c+np.column_stack((np.cos(angle)*dx-np.sin(angle)*dy,
                                     np.sin(angle)*dx+np.cos(angle)*dy))
    return q
