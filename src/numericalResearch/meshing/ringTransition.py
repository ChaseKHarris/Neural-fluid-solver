"""Constrained quality optimization of the gap strips outside inflation layers.

The two bounding contours and connectivity are immutable. Each section is
optimized deterministically, independently of the number/order of sections
passed in. The volume mesher separately verifies the complete swept Jacobian.
"""
from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray

Array=NDArray[np.float64]


@dataclass(frozen=True)
class RingTransition:
    """Interpolate contour correspondence and improve poor physical triangles."""
    iterations: int=24
    relaxation: float=.35
    contourBlend: float=0.

    def __post_init__(self):
        if self.iterations<0 or not 0<self.relaxation<=1 or not 0<=self.contourBlend<=1:
            raise ValueError("Invalid ring transition policy")

    @staticmethod
    def interpolate(rows: Array,start: int,shifts: Array,fractions: Array) -> Array:
        """Cartesian contour-to-contour interpolation at common periodic addresses."""
        out=rows.copy()
        def sample(row,delta):
            k=int(np.floor(delta));f=delta-k
            return (1-f)*np.roll(row,-k,axis=1)+f*np.roll(row,-k-1,axis=1)
        for j in range(start+1,rows.shape[1]-1):
            a=sample(rows[:,start],shifts[j]-shifts[start])
            b=sample(rows[:,-1],shifts[j]-shifts[-1])
            t=fractions[j-start]
            out[:,j]=(1-t)*a+t*b
        return out

    @staticmethod
    def _measures(p: Array,tri: NDArray[np.int64]):
        v=p[:,tri];a,b,c=v[:,:,0],v[:,:,1],v[:,:,2];u=b-a;w=c-a
        area=u[...,0]*w[...,1]-u[...,1]*w[...,0]
        length=np.sum(u*u+w*w+(c-b)**2,axis=-1)
        return v,area,length

    @staticmethod
    def _score(a,l):
        # Inverse-square mean-ratio barrier emphasizes the worst shapes.
        return -np.mean((l/np.maximum(a,1e-30*l))**2,axis=1)

    def improve(self,rows: Array,tri: NDArray[np.int64],start: int,
                shifts: Array,fractions: Array) -> Array:
        """Only move non-inflation interior nodes; reject inverted triangles.

        Uses a preconditioned gradient of inverse-square mean-ratio loss
        with a backtracking line search. No target metric is fitted to the
        changed shape. The minimum active triangle quality may not decrease
        by more than 0.1% at any accepted iteration.
        """
        if start>=rows.shape[1]-2:return rows.copy()
        shape=rows.shape;p=rows.reshape(len(rows),-1,2).copy();N=shape[2]
        free=np.arange((start+1)*N,(shape[1]-1)*N)
        tri=tri[np.any(np.isin(tri,free),axis=1)]
        if not len(tri):return rows.copy()
        _,area,length=self._measures(p,tri)
        valid=np.all(area>0,axis=1)
        if not valid.all():return rows.copy()
        if self.contourBlend:
            target=self.interpolate(rows,start,shifts,fractions).reshape(p.shape)
            trial=p+self.contourBlend*(target-p)
            _,a,l=self._measures(trial,tri)
            accept=(np.all(a>0,axis=1)&(self._score(a,l)>=self._score(area,length))&
                    (np.min(a/l,axis=1)>=.999*np.min(area/length,axis=1)))
            p[accept]=trial[accept]
            _,area,length=self._measures(p,tri)
        scale=np.zeros(p.shape[:2]);degree=np.zeros(p.shape[1])
        batch=np.arange(len(p))[:,None]
        for k in range(3):
            idx=tri[:,k];np.add.at(degree,idx,1)
            np.add.at(scale,(batch,idx[None,:]),length/3)
        scale/=np.maximum(degree,1)[None,:]
        for _ in range(self.iterations):
            v,a,l=self._measures(p,tri);old=self._score(a,l)
            grad=np.zeros_like(p);weight=(l/a)**2
            weight/=np.mean(weight,axis=1)[:,None]
            for k in range(3):
                b=v[:,:,(k+1)%3];c=v[:,:,(k+2)%3];u=v[:,:,k]
                da=np.stack((b[...,1]-c[...,1],c[...,0]-b[...,0]),axis=-1)
                d=(da/a[...,None]-2*(2*u-b-c)/l[...,None])*weight[...,None]
                np.add.at(grad,(batch,tri[None,:,k]),d)
            move=grad[:,free]*scale[:,free,None]/np.maximum(degree[free],1)[None,:,None]
            size=np.sqrt(scale[:,free]);mag=np.linalg.norm(move,axis=-1)
            move*=np.minimum(1.,.25*size/np.maximum(mag,1e-30))[...,None]
            pending=np.ones(len(p),bool);alpha=self.relaxation
            for _ in range(8):
                trial=p.copy();trial[:,free]+=alpha*move
                _,aa,ll=self._measures(trial,tri)
                accept=(pending&np.all(aa>0,axis=1)&
                        (self._score(aa,ll)>=old-1e-13)&
                        (np.min(aa/ll,axis=1)>=.999*np.min(a/l,axis=1)))
                p[accept]=trial[accept];pending[accept]=False
                if not pending.any():break
                alpha*=.5
        return p.reshape(shape)


    @staticmethod
    def coherentDisplacement(displacement: Array) -> Array:
        """Smooth the relocation along the sweep, never move fixed nodes.

        Axial stations here are uniformly spaced. A normalized five-point
        binomial stencil reduces section-to-section relocation jitter.
        """
        if len(displacement)<2:return displacement.copy()
        pad=np.pad(displacement,((2,2),)+((0,0),)*(displacement.ndim-1),mode="edge")
        return sum(w*pad[i:i+len(displacement)] for i,w in enumerate((1,4,6,4,1)))/16.
