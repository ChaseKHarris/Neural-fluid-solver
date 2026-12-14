"""Screw-periodic tetrahedral background and verified volume assembly.

Unlike matching triangular layers, a clipped tetrahedral volume can represent
changing section topology. Geometry fidelity is limited by the sampled implicit
field, particularly at discontinuous secondary-bridge activation.
"""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from .cutVolume import meshCutVolume
from .mesh import TetMesh
from .topology import simplexTopology, canonicalFaces
from .quality import elementQuality
from numericalResearch.geometry.geometryIO import geometryFingerprint


def rotateXY(points,angle):
    """Rotate XY coordinates counterclockwise; leave other coordinates intact."""
    c,s=np.cos(angle),np.sin(angle)
    out=np.array(points,float,copy=True)
    out[...,:2]=out[...,:2]@np.array([[c,s],[-s,c]])
    return out


def verifyScrewSymmetry(geometry,sectors=6,tolerance=1e-9):
    """Verify pin/wire/duct correspondence and sampled section equivalence.

    A synchronous helix in a rotationally invariant arrangement has screw
    symmetry, not generally pure rotational symmetry at one elevation.
    """
    import shapely as sh
    from shapely.affinity import rotate
    if sectors<1 or geometry.duct.shape not in ("circle","hexagon"):
        raise ValueError("Unsupported screw symmetry")
    if geometry.duct.shape=="hexagon" and 6%sectors:
        raise ValueError("Rotation must preserve the hexagonal duct")
    phi=2*np.pi/sectors; span=geometry.length/sectors
    centers=np.array([p.center for p in geometry.pins])
    dist,mapped=cKDTree(centers).query(rotateXY(centers,phi))
    if dist.max()>tolerance or len(set(mapped))!=len(centers):
        raise ValueError("Pin lattice does not map under screw rotation")
    for i,j in enumerate(mapped):
        a,b=geometry.pins[i],geometry.pins[j]
        if a.diameter!=b.diameter or bool(a.wire)!=bool(b.wire): raise ValueError("Unequal rotational pin geometry")
        if a.wire:
            wa,wb=a.wire,b.wire
            if (wa.diameter,wa.overlap,wa.pitchLength,wa.junctionFill,wa.secondaryJunctionFill,wa.secondaryGapTolerance,wa.handedness)!=(wb.diameter,wb.overlap,wb.pitchLength,wb.junctionFill,wb.secondaryJunctionFill,wb.secondaryGapTolerance,wb.handedness):
                raise ValueError("Unequal rotational wire geometry")
            if abs(np.angle(np.exp(1j*(wb.angle(span)-wa.angle(0.)-phi))))>1e-9:
                raise ValueError("Wire phase does not map under screw rotation")
    # Circle tessellation is not exactly rotation invariant. Measure rather
    # than falsely asserting bitwise equality of discretized polygons.
    mismatch=[]
    for z in np.linspace(0.,span,5):
        a=geometry.section(float(z),2e-6)
        b=geometry.section(float(z+span),2e-6)
        mismatch.append(float(rotate(a,360/sectors,origin=(0,0)).symmetric_difference(b).area/max(a.area,1e-30)))
    return dict(sectors=sectors,sectorLength=span,rotationDeg=360/sectors,
                pinPermutation=mapped.tolist(),maximumCenterMismatch=float(dist.max()),
                sampledRelativeSectionMismatch=max(mismatch))


def _triangularBackground(geometry,span,h,dz,maxBackgroundTetrahedra):
    """Rotation-invariant triangular-lattice end faces, extruded into tets."""
    xyRadius=float(np.linalg.norm(np.asarray(geometry.duct.section().exterior.coords),axis=1).max())
    # The triangular grid's hexagon apothem is sqrt(3)/2 times its radius.
    rings=int(np.ceil((xyRadius+2*h)/(np.sqrt(3)/2*h)))
    coords=[(q,r) for q in range(-rings,rings+1) for r in range(-rings,rings+1) if max(abs(q),abs(r),abs(q+r))<=rings]
    lookup={a:i for i,a in enumerate(coords)}
    qr=np.asarray(coords); xy=h*np.column_stack((qr[:,0]+qr[:,1]/2,np.sqrt(3)/2*qr[:,1]))
    tri=[]
    for q,r in coords:
        for a in (((q,r),(q+1,r),(q,r+1)),((q+1,r),(q+1,r+1),(q,r+1))):
            if all(v in lookup for v in a): tri.append(sorted(lookup[v] for v in a))
    tri=np.asarray(tri,int)
    levels=max(1,int(np.ceil(span/dz))); n=len(xy)
    if len(tri)*levels*3>maxBackgroundTetrahedra: raise MemoryError("Screw background budget exceeded")
    z=np.linspace(0.,span,levels+1)
    points=np.column_stack((np.tile(xy,(len(z),1)),np.repeat(z,n)))
    blocks=[]
    for k in range(levels):
        a,b,c=(tri+k*n).T; d,e,f=a+n,b+n,c+n
        blocks.extend((np.column_stack((a,b,c,f)),np.column_stack((a,b,e,f)),np.column_stack((a,d,e,f))))
    return points,np.vstack(blocks),n


@dataclass(frozen=True)
class ScrewCutMeshSettings:
    """Topology-changing implicit cut mesh, with screw-seam validation.

    transverseSpacing/axialSpacing are background resolutions, not
    wall-normal inflation heights. The algorithm does not generate
    boundary-layer prisms or guarantee boundary-layer resolution.
    minQuality is advisory; the notebook enforces its explicit acceptance.
    """
    transverseSpacing: float
    axialSpacing: float
    sectors: int = 6
    snapFraction: float = .3
    cutMethod: str = "pulling"
    snapMinVolumeRatio: float = .3
    pairSeamSnaps: bool = True
    qualityRepairPasses: int = 0
    wallRepairPasses: int = 0
    maxBackgroundTetrahedra: int = 2_000_000
    maxElements: int = 8_000_000
    minQuality: float = .3

    def generateSector(self,geometry):
        if min(self.transverseSpacing,self.axialSpacing)<=0 or not 0<=self.minQuality<=1:
            raise ValueError("Invalid mesh controls")
        symmetry=verifyScrewSymmetry(geometry,self.sectors)
        span=symmetry["sectorLength"]; phi=2*np.pi/self.sectors
        p,t,n=_triangularBackground(geometry,span,self.transverseSpacing,self.axialSpacing,self.maxBackgroundTetrahedra)
        field,_=geometry.clearance(p)
        # Top and bottom are the same physical geometry in rotated frames.
        # Evaluate independently first, then canonicalize roundoff at seams.
        dist,perm=cKDTree(p[:n,:2]).query(rotateXY(p[-n:,:2],-phi))
        if dist.max()>1e-10 or len(np.unique(perm))!=n: raise RuntimeError("Background screw seam is not bijective")
        mismatch=np.max(np.abs(field[-n:]-field[perm]))
        if mismatch>1e-9: raise RuntimeError(f"Physical seam field mismatch {mismatch:g}")
        field[-n:]=field[perm]
        def rank(x):
            return rotateXY(x,-phi) if abs(x[2]-span)<1e-12 else x
        pair={int(len(p)-n+i):int(j) for i,j in enumerate(perm)}
        pair.update({v:k for k,v in list(pair.items())})
        canonical={i:i for i in range(n)}
        canonical.update({int(len(p)-n+i):int(j) for i,j in enumerate(perm)})
        m=meshCutVolume(geometry,self.transverseSpacing,self.axialSpacing,zRange=(0.,span),
            background=(p,t,field),rankTransform=rank,
            lockedNodes=None if self.pairSeamSnaps else np.r_[np.arange(n),np.arange(len(p)-n,len(p))],
            pairedNodes=pair if self.pairSeamSnaps else None,seamCanonicalIds=canonical,
            maxBackgroundTetrahedra=self.maxBackgroundTetrahedra,
            snapFraction=self.snapFraction,snapMinVolumeRatio=self.snapMinVolumeRatio,cutMethod=self.cutMethod,requireConnected=True)
        m.metrics.update(symmetry=symmetry,seamFieldMismatch=float(mismatch),
            requestedMinimumQuality=self.minQuality,
            qualityTargetMet=bool(m.metrics["minimumTetQuality"]>=self.minQuality))
        if self.qualityRepairPasses:
            from .tetQualityRepair import optimizeTetQuality
            m=optimizeTetQuality(m,geometry,self.minQuality,self.qualityRepairPasses)
        if self.wallRepairPasses and m.metrics['minimumTetQuality']<=self.minQuality:
            from .tetQualityRepair import repairWallVertices
            m=repairWallVertices(m,geometry,self.minQuality,self.wallRepairPasses)
        return m

    def assemble(self,geometry,sector):
        """Replicate actual tetrahedra with exact one-to-one screw seam faces.

        Verify node and face correspondence, then check full volume topology,
        positive signed measures and every element's mean ratio. No CFD solve.
        """
        span=geometry.length/self.sectors; phi=2*np.pi/self.sectors
        p=sector.points; e=sector.cells; n=len(p)
        if len(e)*self.sectors>self.maxElements: raise MemoryError("Full screw mesh budget exceeded")
        bottom=sector.boundaryFaces[np.all(p[sector.boundaryFaces,2]==0.,axis=1)]
        top=sector.boundaryFaces[np.all(p[sector.boundaryFaces,2]==span,axis=1)]
        lo,hi=np.unique(bottom),np.unique(top)
        dist,ix=cKDTree(p[lo,:2]).query(rotateXY(p[hi,:2],-phi))
        if len(lo)!=len(hi) or dist.max()>1e-10 or len(set(ix))!=len(lo):
            raise RuntimeError(f"Screw seam node mismatch: lower={len(lo)}, upper={len(hi)}, max distance={dist.max():.6g}, unique matches={len(set(ix))}")
        mapped=lo[ix]
        faces=mapped[np.searchsorted(hi,top)]
        if not np.array_equal(np.unique(canonicalFaces(faces),axis=0),np.unique(canonicalFaces(bottom),axis=0)):
            raise RuntimeError(f"Screw seam face connectivity mismatch: lower={len(bottom)}, upper={len(top)}")
        points=[p.copy()]; cells=[e.copy()]; previous=np.arange(n)
        keep=np.setdiff1d(np.arange(n),lo); nextId=n
        walls=sector.boundaryFaces[~(np.all(np.isin(sector.boundaryFaces,lo),axis=1)|np.all(np.isin(sector.boundaryFaces,hi),axis=1))]
        wallList=[walls.copy()]
        for k in range(1,self.sectors):
            mapping=np.empty(n,int); mapping[mapped]=previous[hi]
            mapping[keep]=np.arange(nextId,nextId+len(keep)); nextId+=len(keep)
            q=rotateXY(p[keep],k*phi); q[:,2]+=k*span
            points.append(q); cells.append(mapping[e]); wallList.append(mapping[walls]); previous=mapping
        xyz=np.vstack(points); cells=np.vstack(cells); bd,_,_,nc=simplexTopology(cells,len(xyz))
        expected=np.vstack([bottom,previous[top],*wallList])
        if not np.array_equal(np.unique(canonicalFaces(expected),axis=0),bd) or nc!=1:
            raise RuntimeError("Full screw mesh has an open seam or disconnected volume")
        q=elementQuality(xyz,cells)
        if np.any(q["measure"]<=0) or not np.all(np.isfinite(q["quality"])):
            raise RuntimeError("Full screw mesh contains invalid elements")
        endXYZ=xyz[bd]; z=endXYZ[:,:,2]
        inlet=np.all(np.abs(z)<1e-15,axis=1); outlet=np.all(np.abs(z-geometry.length)<1e-15,axis=1)
        tags=np.full(len(bd),"",dtype=f"U{max(6,max(len(c.name) for c in geometry.components))}")
        tags[inlet]="inlet"; tags[outlet]="outlet"
        wall=~(inlet|outlet); residual,tags[wall]=geometry.clearance(endXYZ[wall].mean(axis=1))
        metrics=dict(sector.metrics,nodes=len(xyz),tetrahedra=len(cells),boundaryFaces=len(bd),
            volume=float(q["measure"].sum()),minimumVolume=float(q["measure"].min()),
            minimumTetQuality=float(q["quality"].min()),qualityP01=float(np.quantile(q["quality"],.01)),
            cellsBelowTarget=int(np.count_nonzero(q["quality"]<=self.minQuality)),
            faceConnectedComponents=nc,seamNodes=len(lo),maximumSeamMismatch=float(dist.max()),
            wallCentroidResidualMax=float(np.max(np.abs(residual))),
            qualityTargetMet=bool(q["quality"].min()>self.minQuality),
            boundaryLayerInflationImplemented=False)
        result=TetMesh(xyz,cells,bd,metrics)
        result.bindSurfaces(geometry.components,{name:bd[tags==name] for name in [c.name for c in geometry.components]+["inlet","outlet"]},approximate=True)
        result.geometryFingerprint=geometryFingerprint(geometry)
        return result

    def generate(self,geometry):
        return self.assemble(geometry,self.generateSector(geometry))
