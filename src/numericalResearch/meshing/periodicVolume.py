"""Full-length meshes by verified periodic seam stitching (synchronous helical geometry)."""
import numpy as np
from .cutVolume import meshCutVolume
from .mesh import TetMesh
from .quality import elementQuality
from .topology import simplexTopology
from numericalResearch.geometry.geometryIO import geometryFingerprint


def meshPeriodicVolume(geometry,period,transverseSpacing,axialSpacing,maxElements=5_000_000,seamTolerance=1e-10,requireConnected=False,**options):
    """Generate one axial period, check seam equivalence, then share seam nodes.

    All wire pitches must divide the period and the length must be an integral
    number of periods. The complete stitched array is materialized only under
    maxElements. No guarantee of gap resolution or mesh quality. Use options
    to configure the cut mesher. Refine AFTER stitching, to preserve periodic seams.
    """
    if period<=0 or seamTolerance<=0 or maxElements<1: raise ValueError('Invalid periodic controls')
    repeats=int(round(geometry.length/period))
    if repeats<1 or abs(repeats*period-geometry.length)>seamTolerance: raise ValueError('Length must be integral periods')
    for p in geometry.pins:
        if p.wire and not np.isclose(period/p.wire.pitchLength,round(period/p.wire.pitchLength),atol=1e-10,rtol=0): raise ValueError('Wire pitch does not divide period')
    if any(k in options for k in ('zRange','xyBounds','refinementIterations')): raise ValueError('Periodic mesh requires full section; refine after stitching')
    m=meshCutVolume(geometry,transverseSpacing,axialSpacing,zRange=(0.,period),**options)
    if len(m.tetrahedra)*repeats>maxElements: raise MemoryError('Periodic mesh element budget exceeded')
    p=m.points; bottom=np.flatnonzero(np.abs(p[:,2])<1e-13); top=np.flatnonzero(np.abs(p[:,2]-period)<1e-13)
    from .periodic import PeriodicPair
    bfaces=m.boundaryFaces; b=bfaces[np.isin(bfaces,bottom).all(axis=1)]; t=bfaces[np.isin(bfaces,top).all(axis=1)]
    try: pair=PeriodicPair.fromFacets(p,t,b,(0.,0.,-period),seamTolerance)
    except ValueError as exc: raise RuntimeError(str(exc)) from exc
    top=pair.sourceNodes; mapped=pair.targetNodes
    points=[p.copy()]; elements=[m.tetrahedra]; mapping=np.arange(len(p)); tags={n:[] for n in m.surfaceNames}; tags.setdefault('outlet',[])
    def addWalls(mapping):
        for name in m.surfaceNames:
            if name not in ('inlet','outlet','crop'): tags[name].append(mapping[m.surface(name).facets])
    addWalls(mapping); tags['inlet'].append(mapping[b]); nextId=len(p); keep=np.setdiff1d(np.arange(len(p)),bottom)
    for k in range(1,repeats):
        prev=mapping; mapping=np.empty(len(p),int); mapping[mapped]=prev[top]; mapping[keep]=np.arange(nextId,nextId+len(keep)); nextId+=len(keep)
        q=p[keep].copy(); q[:,2]+=k*period; points.append(q); elements.append(mapping[m.tetrahedra]); addWalls(mapping)
    tags['outlet'].append(mapping[t]); points=np.vstack(points); elements=np.vstack(elements); tags={n:np.vstack(f) if f else np.empty((0,3),int) for n,f in tags.items()}
    bd,_,_,nc=simplexTopology(elements,len(points)); assigned=np.vstack(list(tags.values())); d=elementQuality(points,elements)
    if d['measure'].min()<=0 or not np.array_equal(np.unique(np.sort(assigned,axis=1),axis=0),bd): raise RuntimeError('Stitched mesh boundary or volume invalid')
    metrics=dict(nodes=len(points),tetrahedra=len(elements),boundaryFaces=len(bd),volume=float(d['measure'].sum()),minimumVolume=float(d['measure'].min()),minimumTetQuality=float(d['quality'].min()),qualityP01=float(np.quantile(d['quality'],.01)),faceConnectedComponents=int(nc),periods=repeats,period=period,seamNodes=len(top),maximumSeamMismatch=pair.maximumMismatch,bodyFittedToLinearInterface=True,exactCurvedBoundary=False)
    if requireConnected and nc!=1: raise RuntimeError("Stitched fluid mesh is not face-connected")
    result=TetMesh(points,elements,bd,metrics); result.bindSurfaces(geometry.components,tags,approximate=True); result.geometryFingerprint=geometryFingerprint(geometry); return result
