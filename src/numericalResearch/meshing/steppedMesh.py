"""Sharp concentric step: graded meridional triangles and matching Z-plane prisms.

The step changes active ring topology; it is not a fixed-connectivity helical sweep.
"""
from dataclasses import dataclass, replace
import numpy as np
from .inflation import InflationZone
from .seeds import SurfaceSeed
from .mesh import SectionMesh, PrismMesh
from .quality import qualityDiagnostics
from numericalResearch.geometry.planes import AxisPlane
from numericalResearch.geometry.annularDomain import AnnularDomain
from numericalResearch.geometry.domains import Domain

@dataclass(frozen=True)
class GradedAnnulusMesher:
    """Generate graded triangles/prisms for any piecewise-constant annular profile."""
    coreSpacing: float=.001
    layers: int=2
    totalThickness: float=.0004
    growth: float=1.25
    angularPoints: int=16
    symmetricDiagonals: bool=True
    axialSpacing: float | None = None
    surfaceSeeds: tuple[SurfaceSeed, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, 'surfaceSeeds', tuple(self.surfaceSeeds))
        if len({seed.surface for seed in self.surfaceSeeds}) != len(self.surfaceSeeds):
            raise ValueError('Duplicate surface seed')
    def _partition(self, ends: list[float] | tuple[float, ...], axis: str) -> np.ndarray:
        """Apply the common inflation spacing to each geometric interval."""
        # Graded layer coordinates from the common InflationZone API; mirrored at
        # pin, duct, and step planes (extra refinement outside the shoulders).
        if self.axialSpacing is not None and (not np.isfinite(self.axialSpacing) or self.axialSpacing <= 0):
            raise ValueError('Positive finite axial spacing required')
        if self.layers<1 or self.coreSpacing<=0 or self.totalThickness<=0 or self.growth<=0:
            raise ValueError('Invalid mesh settings')
        d=InflationZone.fromThickness(axis,self.totalThickness,self.layers,self.growth).distances
        chunks=[]
        for a,b in zip(ends[:-1],ends[1:]):
            if 2*d[-1]>=b-a:
                raise ValueError('Inflation exceeds interval')
            spacing = min(self.coreSpacing, self.axialSpacing) if axis == 'axial' and self.axialSpacing is not None else self.coreSpacing
            n=max(1,int(np.ceil((b-a-2*d[-1])/spacing)))
            x=np.r_[a+d[:-1],np.linspace(a+d[-1],b-d[-1],n+1),b-d[-2::-1]]
            chunks.append(x[:-1])
        return np.r_[np.concatenate(chunks),ends[-1]]
    def arrays(self, g: AnnularDomain, dimension: int) -> tuple[np.ndarray, np.ndarray, str, np.ndarray, np.ndarray]:
        """Local (z,r) triangle or physical (x,y,z) wedge coordinates."""
        if self.surfaceSeeds:
            raise ValueError('Resolve named surface seeds through the domain mesh request')
        r = self._partition(sorted(set((*g.innerRadii, g.outerRadius))), 'radial')
        z = self._partition(g.axialStations, 'axial')
        nr,nz=len(r),len(z)
        rc=(r[:-1]+r[1:])/2
        zc=(z[:-1]+z[1:])/2
        active = rc[:, None] >= g.innerRadiusAt(zc)[None, :]
        i, j = np.where(active)
        # Construct triangular meridional cells or swept transverse triangles.
        if dimension==2:
            zz,rr=np.meshgrid(z,r,indexing='ij')
            p=np.column_stack((zz.ravel(),rr.ravel()))
            a=j*nr+i
            b=a+nr
            c=b+1
            d=a+1
            flip=(i+j)%2==0
            cells=np.vstack([np.column_stack((a[flip],b[flip],c[flip])),np.column_stack((a[flip],c[flip],d[flip])),np.column_stack((a[~flip],b[~flip],d[~flip])),np.column_stack((b[~flip],c[~flip],d[~flip]))])
            kind='triangle'
        elif dimension==3:
            nt=self.angularPoints
            if nt<8:
                raise ValueError('At least 8 angular points')
            th=np.arange(nt)*2*np.pi/nt
            xy=np.stack((r[:,None]*np.cos(th),r[:,None]*np.sin(th)),axis=-1).reshape(-1,2)
            n=nr*nt
            p=np.vstack([np.column_stack((xy,np.full(n,t))) for t in z])
            k=np.arange(nt)
            k1=(k+1)%nt
            a=(j*n+i*nt)[:,None]+k
            b=a+nt
            c=(j*n+(i+1)*nt)[:,None]+k1
            d=c-nt
            if self.symmetricDiagonals:
                if nt%2:
                    raise ValueError('Symmetric diagonals require an even angular count')
                flip=np.broadcast_to(k%2==0,a.shape)
                a,b,c,d=(x.ravel() for x in (a,b,c,d))
                f=flip.ravel()
                tri=np.vstack([np.column_stack((a[f],b[f],c[f])),np.column_stack((a[f],c[f],d[f])),np.column_stack((a[~f],b[~f],d[~f])),np.column_stack((b[~f],c[~f],d[~f]))])
            else:
                tri=np.vstack([np.column_stack((a.ravel(),b.ravel(),c.ravel())),np.column_stack((a.ravel(),c.ravel(),d.ravel()))])
            cells=np.column_stack((tri,tri+n))
            kind='prism'
        else:
            raise ValueError('dimension must be 2 or 3')
        # Remove nodes that belong only to solid cells and compact connectivity.
        ids=np.unique(cells)
        inv=np.full(len(p),-1,int)
        inv[ids]=np.arange(len(ids))
        return p[ids],inv[cells],kind,r,z

    def mesh(self, g: AnnularDomain, dimension: int) -> SectionMesh | PrismMesh:
        """Use the common Mesh, topology, named-patch and quality interfaces.

        A meridional SectionMesh has physical local axes (r,z), plane y=0.
        The axisymmetric flow adapter converts that order back to (z,r).
        """
        p,c,kind,r,z=self.arrays(g,dimension)
        if dimension==2:
            m=SectionMesh.fromArrays(p[:,::-1],c[:,[0,2,1]],AxisPlane('y',0.))
        else:
            m=PrismMesh.fromArrays(p,c)
        t=m.faceTopology()
        if t.componentCount!=1:
            raise RuntimeError('Disconnected step mesh')
        # Bind physical patches independently of solver conditions.
        patch={k:[] for k in ('inlet','outlet','heated','outer')}
        for face in t.faces[t.boundaryIds]:
            xyz=m.nodeCoordinates(face)
            zz=xyz[:,2]
            rr=np.linalg.norm(xyz[:,:2],axis=1)
            tag='inlet' if np.allclose(zz,0,atol=1e-11,rtol=0) else 'outlet' if np.allclose(zz,g.length,atol=1e-11,rtol=0) else 'outer' if np.allclose(rr,g.b,atol=1e-11,rtol=0) else 'heated'
            patch[tag].append(face)
        m.bindSurfaces((),{k:np.asarray(v,int) for k,v in patch.items()})
        q=qualityDiagnostics(m)
        m.metrics.update(minimumQuality=float(q['quality'].min()),qualityP01=float(np.quantile(q['quality'],.01)),fractionBelow005=float(np.mean(q['quality']<.05)),maximumAspect=float(q['aspect'].max()),firstHeight=float(InflationZone.fromThickness('wall',self.totalThickness,self.layers,self.growth).firstHeight))
        return m


    def periodicStencil(self, geometry: AnnularDomain, *, compact: bool = True) -> "PeriodicPrismStencil":
        """Build a six-angular-cell stencil for a two-cell periodic repeat.

        Generate only the local mesh needed by the periodic flow operators.
        The full angular spacing is retained, without allocating its repeats.
        """
        if self.angularPoints < 8 or self.angularPoints % 2 or not self.symmetricDiagonals:
            raise ValueError("Periodic stencil requires even angular count and symmetric diagonals")

        if not compact:
            points, cells, _, r, z = self.arrays(geometry, 3)
            return PeriodicPrismStencil(geometry, self, points, cells, r, z, compact=False)

        # Use the eight-sector topology as a template for the local stencil.
        points, cells, kind, r, z = replace(self, angularPoints=8).arrays(geometry, 3)
        angle = np.mod(np.arctan2(points[:, 1], points[:, 0]), 2 * np.pi)
        angularIndex = np.rint(angle * 8 / (2 * np.pi)).astype(int) % 8
        radius = np.linalg.norm(points[:, :2], axis=1)

        # Remap each angular address to the actual circumferential spacing.
        theta = angularIndex * 2 * np.pi / self.angularPoints
        points[:, :2] = radius[:, None] * np.column_stack((np.cos(theta), np.sin(theta)))
        cells = cells[np.all(angularIndex[cells] <= 6, axis=1)]
        return PeriodicPrismStencil(geometry, self, points, cells, r, z)


@dataclass(frozen=True)
class PeriodicPrismStencil:
    """Prebuilt local prism geometry and full-domain reconstruction information.

    This object contains mesh data only. The solver owns numerical assembly
    and periodic field restrictions.
    """

    geometry: AnnularDomain
    mesher: GradedAnnulusMesher
    points: np.ndarray
    cells: np.ndarray
    radialStations: np.ndarray
    axialStations: np.ndarray
    compact: bool = True
    domain: Domain | None = None

    @property
    def geometryFingerprint(self) -> str:
        from numericalResearch.geometry.geometryIO import geometryFingerprint
        if self.domain is None:
            raise ValueError('No original CSG domain attached to stencil')
        return geometryFingerprint(self.domain)

    @property
    def angularPoints(self) -> int:
        return self.mesher.angularPoints

    @property
    def symmetricDiagonals(self) -> bool:
        return self.mesher.symmetricDiagonals

    def arrays(self, geometry: AnnularDomain, dimension: int) -> tuple[np.ndarray, np.ndarray, str, np.ndarray, np.ndarray]:
        """Return prebuilt local arrays; never regenerate the stencil."""
        if dimension != 3 or geometry != self.geometry:
            raise ValueError("Geometry or dimension differs from the prebuilt prism stencil")
        return self.points, self.cells, "prism", self.radialStations, self.axialStations

    @property
    def surfaceNames(self) -> tuple[str, ...]:
        """Physical patches of the periodic representation (cuts are not BCs)."""
        return ("inlet", "outlet", "heated", "outer")

    def plot(self, *, maxFaces: int = 20000):
        """Plot actual local prism facets; artificial cuts are visible."""
        used = np.unique(self.cells)
        inverse = np.full(len(self.points), -1, int)
        inverse[used] = np.arange(len(used))
        mesh = PrismMesh.fromArrays(self.points[used], inverse[self.cells])
        return mesh.plot(maxFaces=maxFaces)

    def fullMesh(self) -> tuple[np.ndarray, np.ndarray]:
        """Reconstruct the full-volume point and cell arrays on demand."""
        points, cells, _, _, _ = self.mesher.arrays(self.geometry, 3)
        return points, cells

