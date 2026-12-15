"""Continuous cubic axial geometry on matching swept triangles.

Positive Bernstein coefficients (with local de Casteljau subdivision)
bound the determinant throughout each curved wedge, up to roundoff.
"""
from dataclasses import dataclass
from math import comb
import numpy as np
from scipy.interpolate import CubicSpline

@dataclass(frozen=True)
class CubicSweep:
    points: np.ndarray
    cells: np.ndarray
    blend: float=1.

    def __post_init__(self):
        if not 0<=self.blend<=1:raise ValueError('Blend outside [0,1]')
        z=np.unique(self.points[:,2]); n=len(self.points)//len(z);nz=len(z)-1
        if nz<1 or n*len(z)!=len(self.points):raise ValueError('Invalid sweep')
        p=self.points.reshape(len(z),n,3);tri=self.cells.reshape(-1,nz,6)[:,0,:3]
        expected=(np.column_stack((tri,tri+n))[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,6)
        if not np.array_equal(expected,self.cells) or not np.all(p[:,:,2]==z[:,None]):raise ValueError('Expected matching planar sweep')
        d=CubicSpline(z,p[:,:,:2],axis=0)(z,1);h=np.diff(z)[:,None,None];a=p[:-1,:,:2];b=p[1:,:,:2];delta=b-a
        c=np.stack((a,a+((1-self.blend)*delta+self.blend*h*d[:-1])/3,b-((1-self.blend)*delta+self.blend*h*d[1:])/3,b),axis=1)
        for k,v in dict(z=z,n=n,tri=tri,controls=c).items():object.__setattr__(self,k,v)

    def evaluate(self,k: int,t: float) -> tuple[np.ndarray,np.ndarray]:
        """Geometry coordinates and derivative with respect to local axial t."""
        u=1-t;w=np.array([u**3,3*u*u*t,3*u*t*t,t**3]);dw=np.array([-3*u*u,3*u*u-6*u*t,6*u*t-3*t*t,3*t*t])
        p=np.einsum('a,ani->ni',w,self.controls[k]);d=np.einsum('a,ani->ni',dw,self.controls[k])
        z=self.z[k]+t*(self.z[k+1]-self.z[k])
        return np.column_stack((p,np.full(self.n,z))),np.column_stack((d,np.full(self.n,self.z[k+1]-self.z[k])))

    @staticmethod
    def bound(coeff: np.ndarray,depth: int=4) -> np.ndarray:
        """Per-element lower bound with local de Casteljau subdivision."""
        lower=coeff.min(axis=0);bad=np.flatnonzero(lower<=0.)
        if depth and len(bad):
            q=coeff[:,bad].copy();left=[q[0]];right=[q[-1]]
            for _ in range(len(coeff)-1):
                q=(q[1:]+q[:-1])/2;left.append(q[0]);right.append(q[-1])
            lower[bad]=np.minimum(CubicSweep.bound(np.stack(left),depth-1),CubicSweep.bound(np.stack(right[::-1]),depth-1))
        return lower

    def determinantBounds(self,depth: int=4) -> dict:
        minimum=np.inf;uncertified=0;sampled=np.inf;volume=0.
        for k,C in enumerate(self.controls):
            u=C[:,self.tri[:,1]]-C[:,self.tri[:,0]];v=C[:,self.tri[:,2]]-C[:,self.tri[:,0]];h=self.z[k+1]-self.z[k]
            B=np.zeros((7,len(self.tri)))
            for i in range(4):
                for j in range(4):
                    B[i+j]+=comb(3,i)*comb(3,j)/comb(6,i+j)*(u[i,:,0]*v[j,:,1]-u[i,:,1]*v[j,:,0])*h
            lower=self.bound(B,depth);minimum=min(minimum,float(lower.min()));uncertified+=int(np.count_nonzero(lower<=0));volume+=float(B.mean(axis=0).sum()/2)
            for t in np.linspace(0,1,13):
                w=np.array([comb(6,i)*t**i*(1-t)**(6-i) for i in range(7)]);sampled=min(sampled,float((w@B).min()))
        return dict(blend=self.blend,bernsteinLowerBound=minimum,uncertifiedCells=uncertified,sampledMinimum=sampled,
                    volume=volume,geometryPlanes=len(self.z),nodes=len(self.points))

    def wallResidual(self,faces: np.ndarray,clearance) -> dict:
        z=self.points[faces,2];lo=z.min(axis=1);ids=np.argsort(z,axis=1)[:,:2];edges=np.take_along_axis(faces,ids,axis=1)%self.n;vals=[]
        for k in range(len(self.z)-1):
            e=edges[np.isclose(lo,self.z[k],rtol=0,atol=1e-12)]
            if not len(e):continue
            for t in (.125,.5,.875):
                p,_=self.evaluate(k,t)
                for s in (.125,.5,.875):vals.extend(np.abs(clearance((1-s)*p[e[:,0]]+s*p[e[:,1]])))
        v=np.asarray(vals)*1e6
        return dict(rmsUm=float(np.sqrt(np.mean(v*v))),p99Um=float(np.quantile(v,.99)),maxUm=float(v.max()))
