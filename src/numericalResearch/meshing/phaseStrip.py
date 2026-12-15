"""Phase-coherent triangulation between periodic sampled contours.

An ordered zipper connects two closed loops with the same topology at every
station. Neither loop has to have the same node count. All sampled phases and
the exact planar-wedge area polynomial participate in the topology selection.
"""
from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray

Array=NDArray[np.float64]


@dataclass(frozen=True)
class PhaseStripTopology:
    band: int=4
    seamTrials: int=1
    minimumArea: float=0.

    def __post_init__(self):
        if self.band<1 or self.seamTrials<0 or self.minimumArea<0:
            raise ValueError("Invalid phase topology controls")

    @staticmethod
    def quality(vertices: Array) -> tuple[Array,Array]:
        """Minimum sampled mean ratio and exact minimum signed double area."""
        def measure(p):
            u=p[...,1,:]-p[...,0,:];v=p[...,2,:]-p[...,0,:]
            a=u[...,0]*v[...,1]-u[...,1]*v[...,0]
            l=np.sum(u*u+v*v+(v-u)**2,axis=-1)
            return 2*np.sqrt(3)*a/np.maximum(l,1e-300),a
        q,a=measure(vertices)
        minimum=a.min(axis=0);quality=q.min(axis=0)
        if len(vertices)>1:
            qm,am=measure((vertices[1:]+vertices[:-1])*.5)
            c=a[:-1];b=4*am-3*c-a[1:];aa=2*(c+a[1:]-2*am)
            t=np.clip(-b/np.where(np.abs(aa)>1e-300,2*aa,1.),0.,1.)
            minimum=np.minimum(minimum,np.min(np.where(aa>0,c+b*t+aa*t*t,np.minimum(c,a[1:])),axis=0))
            quality=np.minimum(quality,qm.min(axis=0))
        return quality,minimum

    def strip(self,inner: Array,outer: Array) -> NDArray[np.int64]:
        """One periodic monotone zipper, jointly selected across all phases.

        Returns local IDs (inner row followed by outer row), same-row edge
        first and counterclockwise. The n+m triangle count is exact even
        for unequal row counts. No edge can cross another in the zipper.
        """
        if inner.ndim!=3 or outer.ndim!=3 or inner.shape[0]!=outer.shape[0] or inner.shape[-1]!=2 or outer.shape[-1]!=2:
            raise ValueError("Expected matching phase batches of XY contours")
        n,m=inner.shape[1],outer.shape[1]
        if min(n,m)<3:raise ValueError("Each contour requires >=3 nodes")
        p=np.concatenate((inner,outer),axis=1)
        best=None
        states=[(i,j) for i in range(n+1) for j in range(max(0,int(np.floor(i*m/n))-self.band),min(m,int(np.ceil(i*m/n))+self.band)+1)]
        idx=set(states)
        for shift in range(-self.seamTrials,self.seamTrials+1):
            edges=[];tr=[]
            for i,j in states:
                a=i%n;b=n+(j+shift)%m
                if (i+1,j) in idx:
                    edges.append(((i,j),(i+1,j)));tr.append(((i+1)%n,a,b))
                if (i,j+1) in idx:
                    edges.append(((i,j),(i,j+1)));tr.append((b,n+(j+shift+1)%m,a))
            tr=np.asarray(tr,int)
            q,area=self.quality(p[:,tr])
            adj={}
            for k,(u,v) in enumerate(edges):
                if area[k]>self.minimumArea and q[k]>0:adj.setdefault(u,[]).append((v,k))
            cost={(0,0):(0.,1.)};prev={}
            for u in states:
                if u not in cost:continue
                c,bottleneck=cost[u]
                for v,k in adj.get(u,()):
                    cand=(c+1/q[k]**2,min(bottleneck,q[k]))
                    if v not in cost or (cand[0],-cand[1])<(cost[v][0],-cost[v][1]):
                        cost[v]=cand;prev[v]=(u,k)
            end=(n,m)
            if end not in cost:continue
            path=[];v=end
            while v!=(0,0):v,k=prev[v];path.append(k)
            t=tr[path[::-1]]
            # Reject a wrapped path that revisits a periodic diagonal or
            # triangle (possible with extremely wide bands near the seam).
            if len(np.unique(np.sort(t,axis=1),axis=0))!=n+m:continue
            e,c=np.unique(np.sort(np.concatenate((t[:,[0,1]],t[:,[1,2]],t[:,[2,0]])),axis=1),axis=0,return_counts=True)
            required=np.sort(np.vstack((np.column_stack((np.arange(n),np.roll(np.arange(n),-1))),
                n+np.column_stack((np.arange(m),np.roll(np.arange(m),-1))))),axis=1)
            if c.max()>2 or set(map(tuple,e[c==1]))!=set(map(tuple,required)):continue
            key=(cost[end][0],-cost[end][1])
            if best is None or key<best[0]:best=(key,t)
        if best is None:raise RuntimeError("No phase-consistent positive triangle strip")
        return best[1]

    def rings(self,rows: Array) -> NDArray[np.int64]:
        """Equal-count ring adapter; strip() also supports variable counts."""
        n=rows.shape[2]
        return np.vstack([self.strip(rows[:,j],rows[:,j+1])+j*n for j in range(rows.shape[1]-1)])


@dataclass(frozen=True)
class ContourArcMap:
    """Monotone arclength parameterization of a reference transverse contour."""
    theta: Array
    arc: Array
    length: float

    @classmethod
    def fromPolar(cls,theta: Array,radius: Array) -> "ContourArcMap":
        points=radius[:,None]*np.column_stack((np.cos(theta),np.sin(theta)))
        arc=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
        if arc[-1]<=0:raise ValueError("Degenerate contour arc")
        keep=np.r_[True,np.diff(arc)>1e-13*arc[-1]]
        keep[-1]=True
        if arc[-1]-arc[np.flatnonzero(keep)[-2]]<=1e-13*arc[-1]:keep[np.flatnonzero(keep)[-2]]=False
        return cls(theta[keep],arc[keep]*(2*np.pi/arc[-1]),float(arc[-1]))

    def angle(self,parameter: Array,weight: float=1.) -> Array:
        """Preserve unwrapped address, so the phase map is continuous at 2π."""
        u=np.mod(parameter,2*np.pi)
        return parameter+weight*(np.interp(u,self.arc,self.theta)-u)

    def derivativeAtAngle(self,angle: Array,weight: float=1.) -> tuple[Array,Array]:
        """Inverse mapping and its derivative at a prescribed physical angle."""
        table=(1-weight)*self.arc+weight*self.theta
        x=np.mod(angle,2*np.pi)
        u=np.interp(x,table,self.arc)
        k=np.clip(np.searchsorted(table,x,side="right")-1,0,len(table)-2)
        return u,(table[k+1]-table[k])/(self.arc[k+1]-self.arc[k])
