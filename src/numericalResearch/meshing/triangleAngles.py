"""Physical and prescribed-metric triangle angle diagnostics."""
import numpy as np
from numpy.typing import NDArray
Array=NDArray[np.float64]

def triangleAngles(vertices: Array) -> Array:
    a=np.roll(vertices,-1,axis=-2)-vertices
    b=np.roll(vertices,1,axis=-2)-vertices
    cosine=np.sum(a*b,axis=-1)/np.maximum(np.linalg.norm(a,axis=-1)*np.linalg.norm(b,axis=-1),1e-300)
    return np.rad2deg(np.arccos(np.clip(cosine,-1.,1.)))

def angleSummary(angles: Array) -> dict:
    if not len(angles):return dict(count=0)
    small=angles.min(axis=-1);large=angles.max(axis=-1)
    return dict(count=int(len(angles)),minimumAngle=float(small.min()),minimumAngleP01=float(np.quantile(small,.01)),
        medianMinimumAngle=float(np.median(small)),maximumAngle=float(large.max()),
        medianMaxDeviation=float(np.median(np.max(np.abs(angles-60.),axis=-1))),
        nearlyEquilateralFraction=float(np.mean(np.max(np.abs(angles-60.),axis=-1)<=15.)))

def transverseMetricTriangles(points,cells,axes,spacing):
    p=points[cells]-points[cells[:,0],None,:]
    return np.einsum("nki,nij->nkj",p,axes)/spacing[:,None,:]

def wireRegionMasks(pin,z: float,centers: Array) -> dict:
    """Geometry-relative tip and junction-side pockets, not the fused solid contact."""
    c=np.asarray(pin.center);w=np.asarray(pin.wire.center(pin,z));d=pin.wire.diameter
    er=(w-c)/np.linalg.norm(w-c);rel=centers-w;rad=rel@er
    transverse=np.abs(rel@np.array([-er[1],er[0]]))
    nearWire=np.linalg.norm(rel,axis=1)<=1.5*d
    tip=(rad>=.25*d)&(rad<=1.5*d)&(transverse<=.65*d)
    junction=nearWire&(np.linalg.norm(centers-c,axis=1)-pin.radius<=.7*d)&~tip
    return dict(wireTip=tip,junction=junction,nearWire=nearWire)

def meshTriangleAudit(mesh,geometry,stations: int=7) -> dict:
    from numericalResearch.geometry.domainProfiles import bundleProfile
    g=bundleProfile(geometry);n=int(mesh.metrics["sectionNodeCount"])
    z=np.asarray(mesh.metrics["axialPlaneCoordinates"]);nz=len(z)-1
    tri=mesh.cells.reshape(-1,nz,6)[:,0,:3]
    physical={};metric={}
    for i in np.unique(np.rint(np.linspace(0,nz,min(stations,nz+1))).astype(int)):
        xy=mesh.points[i*n:(i+1)*n]
        axes=mesh.targetMetricAxes.reshape(-1,nz,3,3)[:,min(i,nz-1)]
        spacing=mesh.targetMetricSpacing.reshape(-1,nz,3)[:,min(i,nz-1)]
        a=triangleAngles(xy[tri]);b=triangleAngles(transverseMetricTriangles(xy,tri,axes,spacing))
        masks={"all":np.ones(len(tri),bool)}
        for pin in g.pins:
            for name,mask in wireRegionMasks(pin,float(z[i]),xy[tri,:2].mean(axis=1)).items():
                masks[name]=masks.get(name,np.zeros(len(tri),bool))|mask
        for name,mask in masks.items():
            physical.setdefault(name,[]).append(a[mask]);metric.setdefault(name,[]).append(b[mask])
    return {name:dict(physical=angleSummary(np.concatenate(physical[name])),metric=angleSummary(np.concatenate(metric[name]))) for name in physical}
