"""Developing flow on a tensor-product helical coordinate discretization.

The scalar map x=R(k*z)q, z=z is analytic. Cartesian vector components
are interpolated on q,z, so physical gradients include the screw derivative
without having to rotate vector unknowns. No screw invariance of the flow,
periodic inlet, marching approximation or independent-plane solve is imposed.
"""
from dataclasses import dataclass
import numpy as np
from .flowElements import FlowElements, rule
from numericalResearch.execution import ExecutionSettings
from .assembly import createAssembly


def rotateXY(x,a):
    c,s=np.cos(a),np.sin(a)
    return np.stack((c*x[...,0]-s*x[...,1],s*x[...,0]+c*x[...,1]),axis=-1)


class HelicalFlowElements(FlowElements):
    """Prismatic basis on stationary reference triangles × axial intervals.

    Nodal mesh coordinates are used for visualization and boundary values.
    Integration uses the analytic map, not the straight-sided chordal wedge.
    All vector components and the equations are physical Cartesian quantities.
    """
    def __init__(self,mesh,pitch,axialQuadrature=4,execution=ExecutionSettings()):
        if mesh.cellType!="prism" or not np.isfinite(pitch) or pitch<=0:
            raise ValueError("A positive pitch and swept prism topology are required")
        if axialQuadrature<2: raise ValueError("At least two axial quadrature points required")
        self.mesh=mesh; self.cells=np.asarray(mesh.cells); self.points=np.asarray(mesh.points,float).copy()
        self.xyz=mesh.nodeCoordinates(np.arange(mesh.nodeCount));self.n=mesh.nodeCount;self.dim=3
        self.topology=mesh.faceTopology()
        self.nSection=int(mesh.metrics["sectionNodeCount"])
        self.stations=np.asarray(mesh.metrics["axialPlaneCoordinates"])
        self.pitch=pitch;self.kappa=2*np.pi/pitch
        self.reference=self.points[:self.nSection,:2].copy()
        n=self.nSection
        if len(self.stations)*n!=self.n or np.any(np.diff(self.stations)<=0) or self.topology.componentCount!=1:
            raise ValueError("Expected connected, increasing tensor-product planes")
        self.z0=self.stations[0]
        expected=rotateXY(self.reference[None,:,:],self.kappa*(self.stations[:,None]-self.z0))
        if not np.allclose(expected,self.points[:,:2].reshape(-1,n,2),rtol=0,atol=1e-10):
            raise ValueError("Mesh does not follow the stated helix")
        tri=self.cells[:,:3]%n
        if not np.array_equal(self.cells[:,3:],self.cells[:,:3]+n):
            raise ValueError("Incompatible axial connectivity")
        xy=self.reference[tri]; lo=self.points[self.cells[:,0],2];hi=self.points[self.cells[:,3],2];dz=hi-lo
        gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
        J=np.einsum("eai,aj->eij",xy,gt);det=np.linalg.det(J)
        if np.any(det<=0) or np.any(dz<=0): raise ValueError("Nonpositive mapped Jacobian")
        g=np.einsum("aj,eji->eai",gt,np.linalg.inv(J))
        nodes,weights=np.polynomial.legendre.leggauss(axialQuadrature)
        self.axialRule=list(zip((nodes+1)/2,weights/2))
        N=[];G=[];W=[]
        for t,wt in self.axialRule:
            theta=self.kappa*(lo+t*dz-self.z0)
            for q,_,wq in rule("triangle"):
                v=np.r_[(1-t)*q,t*q]
                gxy=np.concatenate(((1-t)*g,t*g),axis=1)
                dref=np.broadcast_to(np.r_[-q,q],(len(tri),6))/dz[:,None]
                r=np.einsum("a,eai->ei",q,xy)
                Jr=np.column_stack((-r[:,1],r[:,0]))
                gz=dref-self.kappa*np.einsum("eai,ei->ea",gxy,Jr)
                gp=rotateXY(gxy,theta[:,None])
                N.append(v); G.append(np.concatenate((gp,gz[...,None]),axis=-1)); W.append(wq*wt*det*dz)
        self.N=np.array(N);self.G=np.stack(G,axis=1);self.W=np.stack(W,axis=1)
        self.measure=self.W.sum(axis=1); self.h=self.measure**(1/3)
        self.assembly=createAssembly(self.cells,self.n,execution)
        self.minimumMappedDeterminant=float(np.min(det*dz))

    def faceRule(self,face):
        ids=np.unique(self.topology.faces[face])
        z=self.points[ids,2]
        if len(ids)==3:
            yield from super().faceRule(face); return
        if len(ids)!=4: raise ValueError("Expected swept quadrilateral")
        low=ids[z==z.min()];high=ids[z==z.max()]
        n=self.nSection
        if len(low)!=2 or not np.array_equal(high,low+n): raise ValueError("Unmatched wall face")
        ordered=np.r_[low,high[::-1]]
        a,b=self.reference[low%n]; edge=b-a
        owner=self.reference[self.cells[self.topology.owner[face],:3]%n].mean(axis=0)
        outward=np.array([edge[1],-edge[0]])
        sign=1 if outward@((a+b)/2-owner)>0 else -1
        lo,hi=z.min(),z.max();dz=hi-lo
        for s,ws in ((.5-.5/np.sqrt(3),.5),(.5+.5/np.sqrt(3),.5)):
            r=a+s*edge
            for t,wt in self.axialRule:
                zz=lo+t*dz;angle=self.kappa*(zz-self.z0);x=rotateXY(r,angle)
                ds=np.r_[rotateXY(edge,angle),0.]
                dt=dz*np.r_[self.kappa*np.array([-x[1],x[0]]),1.]
                A=sign*ws*wt*np.cross(ds,dt)
                N=np.array([(1-s)*(1-t),s*(1-t),s*t,(1-s)*t])
                yield ordered,N,np.r_[x,zz],A


@dataclass(frozen=True)
class HelicalPlaneSettings:
    """Independent axial DOF count on the same reference section.

    Linear chordal prism quality is reported for the visual mesh only;
    exact mapped integration uses a positive analytical Jacobian instead.
    """
    section: object
    planes: int
    pitch: float
    axialQuadrature: int=4
    stationFractions: tuple=()

    def generate(self,geometry):
        from numericalResearch.geometry.domainProfiles import bundleProfile
        from numericalResearch.meshing.mesh import SectionMesh
        from numericalResearch.meshing.prisms import buildPrismMesh
        from numericalResearch.meshing.quality import elementQuality
        g=bundleProfile(geometry)
        if len(g.pins)!=1 or g.duct.shape!="circle" or self.planes<5 or not np.isclose(g.length,self.pitch):
            raise ValueError("Expected one full-pitch concentric single-pin geometry and >=5 planes")
        s=self.section;d=elementQuality(s.points,s.cells)
        m=SectionMesh(0.,s.points,s.cells,s.edges,dict(inflationZones=[],coreElements=len(s.cells),minimumTriangleQuality=float(d["quality"].min())))
        m.bindSurfaces(g.components,{name:s.edges[s.tags==name] for name in ("pin","wire","duct")},approximate=True)
        fractions=np.linspace(0.,1.,self.planes) if not self.stationFractions else np.asarray(self.stationFractions,float)
        if len(fractions)!=self.planes or fractions[0]!=0 or fractions[-1]!=1 or np.any(np.diff(fractions)<=0):
            raise ValueError('Axial station fractions must be strictly increasing, spanning [0,1]')
        z=fractions*g.length
        xyz=np.vstack([np.column_stack((rotateXY(s.points,2*np.pi*zz/self.pitch),np.full(len(s.points),zz))) for zz in z])
        mesh=buildPrismMesh(g,m,xyz,z,0.)
        mesh.bindDomain(geometry)
        mesh.metrics.update(method="helical_mapped_planes",helicalPitch=self.pitch,axialQuadrature=self.axialQuadrature,
            visualChordalQuality=mesh.metrics["minimumPrismQuality"],referenceTriangleQuality=float(d["quality"].min()))
        return mesh
