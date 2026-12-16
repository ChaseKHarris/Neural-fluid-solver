"""Named physical boundary conditions for the mesh-based flow solver."""
from dataclasses import dataclass
import numpy as np


def valueAt(value,xyz,time,shape=()):
    a=np.asarray(value(xyz,time) if callable(value) else value,float)
    a=np.broadcast_to(a,(len(xyz),*shape)).copy()
    if not np.isfinite(a).all(): raise ValueError('Nonfinite boundary/source value')
    return a


@dataclass(frozen=True)
class Boundary:
    velocity: object = None  # vector in mesh-local coordinates, or f(xyz,t)
    pressure: object = None  # prescribed normal traction -p*n [Pa]
    temperature: object = None # K
    heatFlux: object = None # W/m² into fluid
    wall: bool = False
    k: object = None # m²/s²
    omega: object = None # 1/s
    traction: object = None # additional prescribed traction vector, Pa (pressure outlet only)

    def __post_init__(self):
        if (self.velocity is None)==(self.pressure is None) or self.wall and self.velocity is None or self.temperature is not None and self.heatFlux is not None: raise ValueError('Specify velocity or pressure traction, and at most one thermal condition')
        if self.traction is not None and self.pressure is None:raise ValueError('Additional traction requires pressure outlet')

    @classmethod
    def noSlip(cls,dimension=3,**kwargs): return cls(velocity=(0.,)*dimension,wall=True,**kwargs)

    @classmethod
    def inlet(cls,velocity,**kwargs): return cls(velocity=velocity,**kwargs)

    @classmethod
    def outlet(cls,pressure=0.,**kwargs): return cls(pressure=pressure,**kwargs)


class FlowBoundaries:
    def __init__(self,fe,boundaries):
        self.fe=fe; self.patches=[]; seen=set()
        for name,bc in boundaries.items():
            if not isinstance(bc,Boundary): raise TypeError('Expected Boundary values')
            facets=fe.mesh.surface(name).facets; faces=fe.topology.faceIds(facets,boundaryOnly=True)
            if len(np.unique(faces))!=len(faces) or seen.intersection(faces): raise ValueError('Duplicate boundary face')
            seen.update(faces); self.patches.append((bc,np.unique(facets),[r for f in faces for r in fe.faceRule(f)]))
        # Explicitly paired rotational seams have no physical boundary load:
        # their opposite flux terms cancel after cyclic DOF identification.
        periodic=set()
        for name in getattr(fe.mesh,'periodicSurfaceNames',()):
            periodic.update(fe.topology.faceIds(fe.mesh.surface(name).facets,boundaryOnly=True))
        if seen & periodic or seen|periodic!=set(fe.topology.boundaryIds): raise ValueError('Every physical boundary face must be assigned exactly once')
        self.closed=all(bc.pressure is None or not len(ids) for bc,ids,_ in self.patches)
        self.wallNodes=np.unique(np.concatenate([ids for bc,ids,_ in self.patches if bc.wall],dtype=int)) if any(bc.wall for bc,_,_ in self.patches) else np.empty(0,int)

    def fixed(self,field,time,wallOmega=None):
        d=self.fe.dim; assigned={}; priorities={}
        for bc,ids,_ in self.patches:
            value=getattr(bc,field); priority=1 if bc.wall else 0
            if bc.wall and field=='k': value=0.
            if bc.wall and field=='omega': value=lambda xyz,t:wallOmega[ids]
            if value is None or not len(ids): continue
            a=valueAt(value,self.fe.xyz[ids],time,(d,) if field=='velocity' else ())
            for i,v in zip(ids,a):
                if i in assigned and priorities[i]==priority and not np.allclose(v,assigned[i],rtol=1e-8,atol=1e-10): raise ValueError('Conflicting boundary values at shared node')
                if i not in assigned or priority>=priorities[i]: assigned[i]=v; priorities[i]=priority
        ids=np.array(sorted(assigned),int); values=np.array([assigned[i] for i in ids]).reshape((-1,d) if field=='velocity' else (-1,)); return ids,values

    def loads(self,time,density,heatCapacity):
        f=np.zeros((self.fe.n,self.fe.dim)); q=np.zeros(self.fe.n)
        for bc,_,rules in self.patches:
            for ids,N,xyz,A in rules:
                if bc.pressure is not None: f[ids]-=N[:,None]*A*valueAt(bc.pressure,xyz[None],time)[0]/density
                if bc.traction is not None: f[ids]+=N[:,None]*np.linalg.norm(A)*valueAt(bc.traction,xyz[None],time,(self.fe.dim,))[0]/density
                if bc.heatFlux is not None: q[ids]+=N*np.linalg.norm(A)*valueAt(bc.heatFlux,xyz[None],time)[0]/(density*heatCapacity)
        return f,q

    def flux(self,u):
        return float(sum((N@u[ids])@A for _,_,rules in self.patches for ids,N,_,A in rules))

    def wallDistances(self,nu):
        """Distance to piecewise-linear wall facets (quadrilaterals triangulated)."""
        from scipy.spatial import cKDTree
        p=self.fe.points; wall=self.wallNodes; d=np.full(len(p),np.inf); omega=np.zeros(len(p))
        if not len(wall): return d,omega
        facets=[]
        if hasattr(self.fe,"wallTriangles"):
            # A curved side is a 3x3 lattice; split it into eight triangles
            # for the same nearest-facet distance machinery as linear meshes.
            wallFaces=[]
            for bc,_,rules in self.patches:
                if bc.wall:
                    for ids in {tuple(r[0]) for r in rules}:
                        wallFaces.extend(self.fe.topology.faceIds(np.asarray([ids]),boundaryOnly=True))
            facets=self.fe.wallTriangles(wallFaces).tolist()
        for bc,_,rules in self.patches if not hasattr(self.fe,"wallTriangles") else []:
            if bc.wall:
                for ids in {tuple(r[0]) for r in rules}:
                    facets.append(ids[:3] if len(ids)==4 else ids)
                    if len(ids)==4: facets.append((ids[0],ids[2],ids[3]))
        f=p[np.array(facets)]; c=f.mean(axis=1); radius=np.linalg.norm(f-c[:,None],axis=-1).max(); tree=cKDTree(c); upper=cKDTree(p[wall]).query(p)[0]
        for i,x in enumerate(p):
            if upper[i]==0: d[i]=0; continue
            a=f[tree.query_ball_point(x,upper[i]+radius+1e-12)]; best=np.full(len(a),np.inf)
            for j in range(a.shape[1]):
                v=a[:,(j+1)%a.shape[1]]-a[:,j]; t=np.clip(np.sum((x-a[:,j])*v,axis=1)/np.sum(v*v,axis=1),0,1); best=np.minimum(best,np.linalg.norm(x-a[:,j]-t[:,None]*v,axis=1))
            if a.shape[1]==3:
                u=a[:,1]-a[:,0]; v=a[:,2]-a[:,0]; w=x-a[:,0]; uu=np.sum(u*u,axis=1); vv=np.sum(v*v,axis=1); uv=np.sum(u*v,axis=1); uw=np.sum(u*w,axis=1); vw=np.sum(v*w,axis=1); det=uu*vv-uv**2; s=(vv*uw-uv*vw)/det; t=(uu*vw-uv*uw)/det; mask=(s>=0)&(t>=0)&(s+t<=1); best[mask]=np.minimum(best[mask],np.linalg.norm(w[mask]-s[mask,None]*u[mask]-t[mask,None]*v[mask],axis=1))
            d[i]=best.min()
        interior=np.flatnonzero(d>0)
        if not len(interior): raise ValueError('SST requires off-wall nodes')
        spacing=cKDTree(p[interior]).query(p[wall])[0]; omega[wall]=60*nu/(.075*spacing**2)
        return d,omega

