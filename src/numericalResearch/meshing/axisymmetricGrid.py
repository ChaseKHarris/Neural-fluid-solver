"""Concentric orthogonal finite-volume geometry and topology."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from numericalResearch.geometry import AnnularDomain

class AxisymmetricGrid:
    """Orthogonal cylindrical control volumes for a piecewise annular radius profile."""
    def __init__(self, geometry: AnnularDomain, nr: int, nz: int) -> None:
        """Build exact ring volumes and faces; all shoulders must align with faces."""
        if nr < 2 or nz < 2:
            raise ValueError("Positive radial and axial subdivisions required")
        self.geometry = geometry
        self.a, self.b = geometry.a, geometry.b
        self.length = geometry.length
        radialStart = min(geometry.innerRadii)
        self.nr, self.nz = nr, nz
        self.dr = (self.b - radialStart) / nr
        self.dz = self.length / nz
        rf = np.linspace(radialStart, self.b, nr + 1)
        zf = np.linspace(0, self.length, nz + 1)
        if any(np.min(np.abs(rf - r)) > 1e-12 for r in geometry.innerRadii) or any(np.min(np.abs(zf - z)) > 1e-12 for z in geometry.axialStations):
            raise ValueError("All radius changes and shoulders must align with cell faces")
        self.rf, self.zf = rf, zf
        r, z = np.meshgrid((rf[:-1] + rf[1:]) / 2, (zf[:-1] + zf[1:]) / 2, indexing="ij")
        fluid = r >= geometry.innerRadiusAt(z)
        self.mask = fluid
        self.r, self.z = r[fluid], z[fluid]
        self.n = len(self.r)
        ids = np.full(fluid.shape, -1, int)
        ids[fluid] = np.arange(self.n)
        self.ids = ids
        self.V = (2 * np.pi * r * self.dr * self.dz)[fluid]
        self.xyz = np.column_stack((self.z, self.r))
        self.distance = np.maximum(geometry.wallDistance(self.r, self.z), 1e-15)

        # Owner/neighbor faces and physical patch names.
        O=[]
        N=[]
        A=[]
        D=[]
        axis=[]
        sign=[]
        kind=[]
        coords=[]
        for i,j in zip(*np.where(fluid)):
            for di,dj,ax,sg in [(0,-1,0,-1),(0,1,0,1),(-1,0,1,-1),(1,0,1,1)]:
                ii,jj=i+di,j+dj
                inside=0<=ii<nr and 0<=jj<nz and fluid[ii,jj]
                if inside and sg<0:
                    continue
                faceR=rf[i+(sg>0)] if ax==1 else r[i,j]
                faceZ=zf[j+(sg>0)] if ax==0 else z[i,j]
                area=2*np.pi*faceR*(self.dr if ax==0 else self.dz)
                dist=(self.dz if ax==0 else self.dr)*(1 if inside else .5)
                tag='interior' if inside else ('inlet' if jj<0 else 'outlet' if jj>=nz else 'outer' if ii>=nr else 'heated')
                O.append(ids[i,j])
                N.append(ids[ii,jj] if inside else -1)
                A.append(area)
                D.append(dist)
                axis.append(ax)
                sign.append(sg)
                kind.append(tag)
                coords.append((faceZ,faceR))
        self.O=np.array(O)
        self.N=np.array(N)
        self.A=np.array(A)
        self.D=np.array(D)
        self.axis=np.array(axis)
        self.sign=np.array(sign)
        self.kind=np.array(kind)
        self.coords=np.array(coords)
        self.I=np.flatnonzero(self.N>=0)
        self.B=np.flatnonzero(self.N<0)
        self.inlet=np.flatnonzero(self.kind=='inlet')
        self.outlet=np.flatnonzero(self.kind=='outlet')
        self.wall=np.flatnonzero((self.kind=='heated')|(self.kind=='outer'))
        self.hot=np.flatnonzero(self.kind=='heated')
        self.Oi=self.O[self.I]
        self.Ni=self.N[self.I]

    @property
    def surfaceNames(self) -> tuple[str, ...]:
        return ("inlet", "outlet", "heated", "outer")

    @property
    def cellCount(self) -> int:
        return self.n

    def plot(self):
        """Plot active control-volume cells in the physical meridional plane."""
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 4))
        values = np.ma.masked_where(~self.mask, self.mask)
        ax.pcolormesh(self.zf * 1000, self.rf * 1000, values, shading="flat", edgecolors="#64748b", linewidth=.3)
        ax.set_aspect("equal")
        ax.set(xlabel="z (mm)", ylabel="r (mm)")
        return fig

    def sumFaces(self,v):
        return np.bincount(self.O,weights=v,minlength=self.n)-np.bincount(self.Ni,weights=v[self.I],minlength=self.n)
    def faceValues(self,x):
        v=x[self.O].copy()
        v[self.I]=(v[self.I]+x[self.Ni])/2
        return v
    def grad(self,x,faces=(),values=0.):
        f=self.faceValues(x)
        f[faces]=values
        # Subtract constant local value to account for radial face-area difference.
        return np.column_stack([(self.sumFaces(f*self.A*self.sign*(self.axis==i))-x*self.sumFaces(self.A*self.sign*(self.axis==i)))/self.V for i in (0,1)])
    def laplacian(self,diff,faces=()):
        c=self.faceValues(diff)*self.A/self.D
        o,n=self.Oi,self.Ni
        v=c[self.I]
        diag=np.bincount(o,weights=v,minlength=self.n)+np.bincount(n,weights=v,minlength=self.n)
        if len(faces):
            diag+=np.bincount(self.O[faces],weights=c[faces],minlength=self.n)
        return diags(diag)+coo_matrix((np.r_[-v,-v],(np.r_[o,n],np.r_[n,o])),shape=(self.n,self.n)).tocsr()
