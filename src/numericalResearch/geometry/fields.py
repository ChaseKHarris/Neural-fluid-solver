"""Implicit fluid geometry; independent of any mesh algorithm. Field values are not exact distances."""
import numpy as np
from .secondary import secondaryFields, bridgeField

def clearance(geometry,xyz):
    """Positive inside fluid, negative in solid; nearest constraint ID.
    Convex bridge uses normalized half-planes, not Euclidean corner distance.
    """
    xyz=np.asarray(xyz,float)
    if xyz.ndim!=2 or xyz.shape[1]!=3 or not np.isfinite(xyz).all(): raise ValueError("Expected finite (n,3) coordinates")
    xy=xyz[:,:2]; z=xyz[:,2]; duct=geometry.duct
    val=duct.size-(np.linalg.norm(xy,axis=1) if duct.normals is None else np.max(xy@duct.normals.T,axis=1))
    tags=np.full(len(xy),duct.name,dtype=f'U{max(len(c.name) for c in geometry.components)}')
    def update(v,name):
        take=v<val; val[take]=v[take]; tags[take]=name
    for pin in geometry.pins:
        local=xy-pin.center; update(np.linalg.norm(local,axis=1)-pin.radius,pin.name)
        w=pin.wire
        if w:
            a=w.handedness*2*np.pi*z/w.pitchLength
            c,s=np.cos(a),np.sin(a)
            # Rotate into the wire's z=0 section.
            u=np.column_stack((local[:,0]*c+local[:,1]*s,-local[:,0]*s+local[:,1]*c))+pin.center
            v=np.linalg.norm(u-w.center(pin,0),axis=1)-w.diameter/2
            b=w.bridge(pin,0)
            if b is not None:
                v=np.minimum(v,bridgeField(u,b))
            update(v,w.name)
    for ids,v,name in secondaryFields(geometry,xyz):
        take=v<val[ids]; val[ids[take]]=v[take]; tags[ids[take]]=name
    return val,tags

