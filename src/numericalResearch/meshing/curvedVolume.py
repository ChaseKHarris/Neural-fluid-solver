"""Superparametric wedge geometry: six solution nodes, shared edge geometry.

A linear wedge plus nine quadratic edge corrections has a conforming Q8
trace on its quadrilateral sides and T6 trace on its triangular ends.
This research map is evaluated independently of the production flow solver.
"""
from dataclasses import dataclass
from itertools import product
import numpy as np
import shapely as sh

EDGES=np.array([[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[0,3],[1,4],[2,5]])
G=np.array([[-1.,-1.],[1.,0.],[0.,1.]])

def wedgeGeometryRule(r: float,s: float,t: float):
    L=np.array([1-r-s,r,s]);N=np.r_[(1-t)*L,t*L]
    dN=np.column_stack((np.vstack(((1-t)*G,t*G)),np.r_[-L,L]))
    B=[];dB=[]
    for a in (1-t,t):
        da=-1 if len(B)==0 else 1
        for i,j in ((0,1),(1,2),(2,0)):
            v=4*L[i]*L[j]
            B.append(a*v);dB.append(np.r_[4*a*(G[i]*L[j]+L[i]*G[j]),da*v])
    for i in range(3):
        B.append(4*t*(1-t)*L[i]);dB.append(np.r_[4*t*(1-t)*G[i],4*(1-2*t)*L[i]])
    return N,dN,np.array(B),np.array(dB)


@dataclass(frozen=True)
class CurvedWedgeMap:
    points: np.ndarray
    cells: np.ndarray
    edges: np.ndarray
    cellEdges: np.ndarray
    displacement: np.ndarray

    @classmethod
    def fromWalls(cls,points,cells,faces,geometry,chordTolerance=1e-6):
        from numericalResearch.geometry.domainProfiles import bundleProfile
        g=bundleProfile(geometry)
        edges,inv=np.unique(np.sort(cells[:,EDGES],axis=-1).reshape(-1,2),axis=0,return_inverse=True)
        wall=np.unique(np.sort(np.stack((faces,np.roll(faces,-1,axis=1)),axis=-1),axis=-1).reshape(-1,2),axis=0)
        # Locate shared edges without a Python dictionary of every volume edge.
        n=len(points)
        keys=edges[:,0].astype(np.int64)*n+edges[:,1]
        ids=np.searchsorted(keys,wall[:,0].astype(np.int64)*n+wall[:,1])
        if np.any(ids>=len(edges)) or not np.array_equal(edges[ids],wall):raise ValueError("Missing wall edge")
        p=points[wall].mean(axis=1);target=p.copy()
        for z in np.unique(p[:,2]):
            i=np.flatnonzero(p[:,2]==z)
            boundary=g.section(float(z),chordTolerance).boundary
            target[i,:2]=sh.get_coordinates(sh.get_point(sh.shortest_line(sh.points(p[i,:2]),boundary),1))
        delta=np.zeros((len(edges),3));delta[ids]=target-p
        return cls(points,cells,edges,inv.reshape(-1,9),delta)

    def evaluate(self,ids,r,s,t,alpha=1.):
        N,dN,B,dB=wedgeGeometryRule(r,s,t)
        p=self.points[self.cells[ids]];d=self.displacement[self.cellEdges[ids]]*alpha
        return p.transpose(0,2,1)@dN+d.transpose(0,2,1)@dB,np.einsum("a,eai->ei",N,p)+np.einsum("a,eai->ei",B,d)

    def check(self,alpha=1.,resolution=4):
        """Sample full volume including boundary; not a certified global bound."""
        minimum=np.inf;scaled=1.;negative=0;volume=0.
        samples=[(i/resolution,j/resolution,k/resolution) for i in range(resolution+1)
                 for j in range(resolution+1-i) for k in range(resolution+1)]
        q,w=np.polynomial.legendre.leggauss(4);q=(q+1)/2;w=w/2
        for start in range(0,len(self.cells),10000):
            ids=np.arange(start,min(start+10000,len(self.cells)))
            p=self.points[self.cells[ids]];d=self.displacement[self.cellEdges[ids]]*alpha
            local=np.full(len(ids),np.inf)
            for r,s,t in samples:
                _,dn,_,db=wedgeGeometryRule(r,s,t);J=p.transpose(0,2,1)@dn+d.transpose(0,2,1)@db
                det=np.linalg.det(J);local=np.minimum(local,det)
                scaled=min(scaled,float(np.min(det/np.maximum(np.prod(np.linalg.norm(J,axis=1),axis=1),1e-300))))
            minimum=min(minimum,float(local.min()));negative+=int(np.count_nonzero(local<=0))
            for i,j,k in product(range(4),repeat=3):
                _,dn,_,db=wedgeGeometryRule(q[i],(1-q[i])*q[j],q[k])
                J=p.transpose(0,2,1)@dn+d.transpose(0,2,1)@db
                volume+=float(np.linalg.det(J).sum()*w[i]*w[j]*w[k]*(1-q[i]))
        return dict(alpha=alpha,sampledMinimumDeterminant=minimum,sampledScaledJacobian=scaled,
                    sampledNonpositiveCells=negative,volume=volume,samplesPerCell=len(samples),solutionNodes=len(self.points),
                    geometryEdges=int(np.count_nonzero(np.linalg.norm(self.displacement,axis=1))))

    def wallResidual(self,faces,geometry,alpha=1.):
        from numericalResearch.geometry.domainProfiles import bundleProfile
        from .curvedWall import quad8Shape
        g=bundleProfile(geometry);n=len(self.points)
        edge=np.sort(np.stack((faces,np.roll(faces,-1,axis=1)),axis=-1),axis=-1)
        keys=self.edges[:,0].astype(np.int64)*n+self.edges[:,1]
        idx=np.searchsorted(keys,edge[...,0].astype(np.int64)*n+edge[...,1])
        p=self.points[faces];mid=self.points[edge].mean(axis=-2)+alpha*self.displacement[idx]
        q=np.concatenate((p,mid),axis=1);values=[]
        for r,s in product((-.75,0.,.75),repeat=2):
            values.extend(np.abs(g.clearance(np.einsum("a,eai->ei",quad8Shape(r,s),q))[0]))
        v=np.asarray(values)*1e6
        return dict(rmsUm=float(np.sqrt(np.mean(v*v))),p99Um=float(np.quantile(v,.99)),maxUm=float(v.max()))


def analyticScrewAudit(points,cells,pitch,geometry,axialFactors=(1,2,4)):
    """Exact screw map for a concentric single pin; compare axial DOF counts.

    Cross-section remains polygonal. No flow error estimate is inferred.
    """
    from numericalResearch.geometry.domainProfiles import bundleProfile
    from .quality import prismQuality
    from .hybridSweep import sweepCells
    g=bundleProfile(geometry);z=np.unique(points[:,2]);nz=len(z)-1;n=len(points)//len(z)
    if len(g.pins)!=1 or g.duct.shape!="circle" or np.linalg.norm(g.pins[0].center)>1e-12:
        raise ValueError("Exact global screw only for centered single-pin geometry")
    ref=points[:n,:2];tri=cells.reshape(-1,nz,6)[:,0,:3];u=ref[tri[:,1]]-ref[tri[:,0]];v=ref[tri[:,2]]-ref[tri[:,0]]
    area=u[:,0]*v[:,1]-u[:,1]*v[:,0];k=g.pins[0].wire.handedness*2*np.pi/pitch
    edge=np.stack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]),axis=1).reshape(-1,2)
    e,c=np.unique(np.sort(edge,axis=1),axis=0,return_counts=True);mid=ref[e[c==1]].mean(axis=1)
    def rot(p,angle):
        c,s=np.cos(angle),np.sin(angle)
        return np.stack((c*p[...,0]-s*p[...,1],s*p[...,0]+c*p[...,1]),axis=-1)
    rows=[]
    for f in axialFactors:
        zz=np.linspace(z[0],z[-1],int(np.ceil(nz/f))+1);a=k*(zz-z[0])
        xy=rot(ref[None],a[:,None]);p=np.concatenate((xy,np.broadcast_to(zz[:,None,None],(len(zz),n,1))),axis=2).reshape(-1,3)
        chord=prismQuality(p,sweepCells(tri,n,len(zz)-1));midz=(zz[:-1]+zz[1:])/2
        exact=rot(mid[None],k*(midz[:,None]-z[0]));linear=(rot(mid[None],a[:-1,None])+rot(mid[None],a[1:,None]))/2
        def residual(q):
            xyz=np.concatenate((q,np.broadcast_to(midz[:,None,None],(*q.shape[:2],1))),axis=2)
            v=np.abs(g.clearance(xyz.reshape(-1,3))[0])*1e6
            return float(np.sqrt(np.mean(v*v))),float(v.max())
        rows.append(dict(axialFactor=f,stations=len(zz),nodes=len(p),prisms=len(chord["measure"]),
            chordMinimumDeterminant=float(chord["minimumDeterminant"].min()),mappedMinimumDeterminant=float(area.min()*np.diff(zz).min()),
            chordVolume=float(chord["measure"].sum()),mappedVolume=float(area.sum()/2*(zz[-1]-zz[0])),
            chordWallRmsUm=residual(linear)[0],mappedWallRmsUm=residual(exact)[0],mappedWallMaxUm=residual(exact)[1]))
    return rows
