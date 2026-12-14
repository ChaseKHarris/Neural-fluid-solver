"""Experimental lumped-mass stabilized projection on meridional triangles or 3D prisms.

Reuses the element quadrature and SST coefficients. Componentwise effective-
viscosity diffusion is a preliminary approximation to the full variable stress.
Not locally conservative; not a replacement for the established flow backends.
"""
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu,bicgstab,spilu,LinearOperator
from scipy.spatial import cKDTree
from .flowElements import rule
from .turbulence import SST
from numericalResearch.materials import Liquid
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.geometry.annularDomain import AnnularDomain
from numericalResearch.meshing.mesh import SectionMesh, PrismMesh

class Elements:
    def __init__(self,p,c,kind):
        self.p=p
        self.c=c
        self.kind=kind
        self.n=len(p)
        self.dim=p.shape[1]
        self.axisym=self.dim==2
        self.ax=0 if self.axisym else 2
        x=p[c]
        ns=[]
        gs=[]
        ws=[]
        rs=[]
        for N,G,w in rule(kind):
            J=np.einsum('eai,aj->eij',x,G)
            det=np.linalg.det(J)
            if np.any(det<=0):
                raise ValueError('Nonpositive Jacobian')
            r=x[:,:,1]@N if self.axisym else np.linalg.norm(np.einsum('a,eai->ei',N,x)[:,:2],axis=1)
            ns.append(N)
            gs.append(np.einsum('aj,eji->eai',G,np.linalg.inv(J)))
            ws.append(w*det*(2*np.pi*r if self.axisym else 1))
            rs.append(r)
        self.N=np.array(ns)
        self.G=np.stack(gs,axis=1)
        self.W=np.stack(ws,axis=1)
        self.r=np.stack(rs,axis=1)
        self.Nq=np.broadcast_to(self.N,self.G.shape[:-1])
        a=c.shape[1]
        self.rows=np.broadcast_to(c[:,:,None],(len(c),a,a)).ravel()
        self.cols=np.broadcast_to(c[:,None,:],(len(c),a,a)).ravel()
        self.mass=self.load(np.ones_like(self.W))
        self.K=self.diffusion(np.ones_like(self.W))
        self.B=[]
        for i in range(self.dim):
            h=self.G[...,i]+(self.Nq/self.r[...,None] if self.axisym and i==1 else 0.)
            self.B.append(self.bilinear(self.Nq,h))
    def at(self,x):
        return np.einsum('qa,ea...->eq...',self.N,x[self.c])
    def grad(self,x):
        return np.einsum('eqad,ea...->eq...d',self.G,x[self.c])
    def matrix(self,x):
        return coo_matrix((x.ravel(),(self.rows,self.cols)),shape=(self.n,self.n)).tocsr()
    def load(self,x):
        return np.bincount(self.c.ravel(),weights=np.einsum('eq,qa,eq->ea',self.W,self.N,x).ravel(),minlength=self.n)
    def bilinear(self,a,b):
        return self.matrix(np.einsum('eq,eqa,eqb->eab',self.W,a,b))
    def diffusion(self,d):
        return self.matrix(np.einsum('eq,eq,eqad,eqbd->eab',self.W,d,self.G,self.G))
    def advection(self,u):
        return self.bilinear(self.Nq,np.einsum('eqad,eqd->eqa',self.G,self.at(u)))
    def boundary(self,patch):
        """Lumped wall/inlet/outlet integrals on the named common mesh facets."""
        weights={k:np.zeros(self.n) for k in ('inlet','outlet','heated','outer')}
        for tag,facets in patch.items():
            for raw in facets:
                face=np.array(list(dict.fromkeys(raw.tolist())),int)
                x=self.p[face]
                r=x[:,1] if self.axisym else np.linalg.norm(x[:,:2],axis=1)
                if self.axisym:
                    l=np.linalg.norm(x[1]-x[0])
                    w=2*np.pi*l*np.array([2*r[0]+r[1],r[0]+2*r[1]])/6
                else:
                    area=np.linalg.norm(np.cross(x[1]-x[0],x[2]-x[0]))/2
                    if len(face)==4:
                        area+=np.linalg.norm(np.cross(x[2]-x[0],x[3]-x[0]))/2
                    w=np.full(len(face),area/len(face))
                weights[tag][face]+=w
        self.patch=patch
        return weights

class ProjectedFlow:
    """Shared 2D axisymmetric and 3D Cartesian transient research solver.

    The geometry supplies wall distance, inlet annular dimensions and area.
    A meridional mesh must be SectionMesh in plane y=0, local (r,z).
    """
    def __init__(self, geometry: AnnularDomain, mesh: SectionMesh | PrismMesh,
                 mode: str = 'laminar', speed: float = .05, heat: float = 20000.,
                 dt: float = .01, *, liquid: Liquid = Liquid(),
                 turbulenceIntensity: float = .05, turbulenceLengthScaleFraction: float = .07,
                 turbulentPrandtl: float = .9, pressureStabilization: float = .02,
                 progress: SolverProgress | None = None) -> None:
        """Configure the annular projection problem. Temperature is stored as a rise."""
        self.progress = progress
        if min(turbulenceIntensity, turbulenceLengthScaleFraction, turbulentPrandtl, pressureStabilization) <= 0:
            raise ValueError('Positive turbulence and stabilization inputs required')
        if mode not in ('laminar','sst') or dt<=0 or speed<=0 or heat<0:
            raise ValueError('Invalid flow controls')
        if mesh.cellType=='triangle':
            if mesh.axis!='y' or mesh.coordinate!=0:
                raise ValueError('Expected meridional (r,z) plane y=0')
            points,cells=mesh.points[:,::-1],mesh.cells[:,[0,2,1]]
        elif mesh.cellType=='prism':
            points,cells=mesh.points,mesh.cells
        else:
            raise ValueError('Expected meridional triangles or Z-plane prisms')
        patch={k:mesh.surface(k).facets for k in ('inlet','outlet','heated','outer')}
        self.e=E=Elements(points,cells,mesh.cellType)
        self.g=geometry
        self.mode=mode
        self.dt=dt
        self.heat=heat
        self.liquid=liquid
        self.nu=liquid.nu
        self.alpha=liquid.alpha
        self.turbulentPrandtl=turbulentPrandtl
        self.model=SST()
        self.speed=speed
        self.time=0.
        self.clips=0
        self.weights=w=E.boundary(patch)
        self.wall=np.flatnonzero(w['heated']+w['outer'])
        self.inlet=np.flatnonzero(w['inlet'])
        self.outlet=np.flatnonzero(w['outlet'])
        self.fixed=np.union1d(self.wall,self.inlet)
        self.free=np.setdiff1d(np.arange(E.n),self.fixed)
        self.pfree=np.setdiff1d(np.arange(E.n),self.outlet)
        self.thermalFree=np.setdiff1d(np.arange(E.n),self.inlet)
        r=points[:,1] if E.axisym else np.linalg.norm(points[:,:2],axis=1)
        z=points[:,E.ax]
        self.r=r
        self.distance=geometry.wallDistance(r,z)
        a,b=geometry.a,geometry.b
        log=np.log(b/a)
        u=b*b-r*r-(b*b-a*a)*np.log(b/r)/log
        u[self.wall]=0
        u*=speed*geometry.area/(w['inlet']@u)
        self.bc=np.zeros((E.n,E.dim))
        self.bc[self.inlet,E.ax]=u[self.inlet]
        self.bc[self.wall]=0
        self.u=self.bc.copy()
        self.p=np.zeros(E.n)
        self.T=np.zeros(E.n)
        self.kin,self.win=self.model.inlet(speed,turbulenceIntensity,turbulenceLengthScaleFraction*2*(b-a))
        self.k=np.full(E.n,self.kin)
        self.omega=np.full(E.n,self.win)
        self.kbc=self.k.copy()
        self.kbc[self.wall]=0
        self.wbc=self.omega.copy()
        h=cKDTree(points[self.free]).query(points[self.wall])[0]
        self.wbc[self.wall]=60*self.nu/(.075*h*h)
        self.k[self.fixed]=self.kbc[self.fixed]
        self.omega[self.fixed]=self.wbc[self.fixed]
        self.nut=np.zeros_like(E.W)
        self.C=pressureStabilization*dt*E.K
        M=diags(1/E.mass[self.free])
        S=self.C/dt
        for B in E.B:
            b=B[:,self.free]
            S=S+b@M@b.T
        self.pressureMatrix = S[self.pfree][:,self.pfree].tocsc()
        self.pressure = splu(self.pressureMatrix)
        self.mass=diags(E.mass/dt)
        self.base=self.mass+self.nu*E.K
        self.tbase=self.mass+self.alpha*E.K
        self.lu={}
        self.heatload=heat*w['heated']/(liquid.density*liquid.specificHeat)
    def monotone(self,A):
        off=A-diags(A.diagonal())
        D=off.maximum(off.T).maximum(0.)
        return A+diags(np.asarray(D.sum(axis=1)).ravel())-D
    def solve(self,A,b,fixed,free,bc,key):
        x=bc.copy()
        mat=A[free][:,free].tocsc()
        rhs=b[free]-A[free][:,fixed]@bc[fixed]
        iterations = 0
        method = 'LU'
        if len(free)<3500:
            x[free]=splu(mat).solve(rhs)
        else:
            if key not in self.lu:
                self.lu[key]=spilu(mat,drop_tol=.003,fill_factor=5)
            pre=LinearOperator(mat.shape,matvec=self.lu[key].solve)
            method = 'BiCGSTAB'
            def report(xk):
                nonlocal iterations
                iterations += 1
                if self.progress is not None:
                    residual = np.linalg.norm(mat @ xk - rhs) / max(np.linalg.norm(rhs), 1e-300)
                    self.progress.emit(key, 'relative algebraic residual', residual, iterations, method)
            v,info=bicgstab(mat,rhs,M=pre,rtol=2e-8,atol=1e-13,maxiter=200,callback=report)
            if info!=0 or not np.isfinite(v).all():
                v=splu(mat).solve(rhs)
                method = 'LU fallback'
            x[free]=v
        if self.progress is not None:
            residual = np.linalg.norm(mat @ x[free] - rhs) / max(np.linalg.norm(rhs), 1e-300)
            self.progress.emit(key, 'relative algebraic residual', residual, iterations if method == 'BiCGSTAB' else None, method)
        return x
    def closure(self) -> dict:
        """Evaluate the shared SST closure at integration points."""
        E=self.e
        u=E.grad(self.u)
        if E.axisym:
            G=np.zeros((*E.W.shape,3,3))
            G[...,:2,:2]=u
            G[...,2,2]=E.at(self.u[:,1])/E.r
            u=G
        r=E.r
        z=E.at(E.p[:,E.ax])
        d=self.g.wallDistance(r,z)
        return self.model.coefficients(self.nu,E.at(self.k),E.at(self.omega),d,u,E.grad(self.k),E.grad(self.omega))
    def step(self) -> None:
        """Advance one physical timestep: momentum, pressure, closure and energy."""
        E=self.e
        dt=self.dt
        if self.progress is not None:
            self.progress.begin(self.time + dt, dt)
        M=E.mass/dt
        ad=E.advection(self.u)
        diff=E.diffusion(self.nu+self.nut)
        A=self.mass+self.monotone(ad+diff)
        us=self.u.copy()
        for i,B in enumerate(E.B):
            Ai=A
            if E.axisym and i==1:
                Ai=Ai+diags(E.load((self.nu+self.nut)/E.r**2))
            us[:,i]=self.solve(Ai,M*self.u[:,i]+B.T@self.p,self.fixed,self.free,self.bc[:,i],f'u{i}')
        div=sum(B@us[:,i] for i,B in enumerate(E.B))
        rhs=-(div+self.C@self.p)/dt
        dp=np.zeros(E.n)
        dp[self.pfree]=self.pressure.solve(rhs[self.pfree])
        if self.progress is not None:
            pressureRhs = rhs[self.pfree]
            residual = np.linalg.norm(self.pressureMatrix @ dp[self.pfree] - pressureRhs) / max(np.linalg.norm(pressureRhs), 1e-300)
            self.progress.emit('pressure', 'relative algebraic residual', residual, method='LU')
        self.p+=dp
        for i,B in enumerate(E.B):
            us[self.free,i]+=dt*(B.T@dp)[self.free]/E.mass[self.free]
        # Advance closure variables using the corrected velocity.
        self.u=us
        ad=E.advection(us)
        if self.mode=='sst':
            c=self.closure()
            W=np.maximum(E.at(self.omega),self.model.omegaFloor)
            nut=c['nut']
            def scalar(old,diff,source,sink,bc,key):
                A=self.mass+self.monotone(ad+E.diffusion(diff))+diags(E.load(sink))
                return self.solve(A,M*old+E.load(source),self.fixed,self.free,bc,key)
            k=scalar(self.k,self.nu+c['sigmaK']*nut,c['production'],.09*W,self.kbc,'k')
            w=scalar(self.omega,self.nu+c['sigmaOmega']*nut,c['omegaProduction']+np.maximum(c['cross'],0),c['beta']*W+np.maximum(-c['cross'],0)/W,self.wbc,'w')
            self.clips+=int(np.count_nonzero(k[self.free]<1e-14)+np.count_nonzero(w[self.free]<1e-10))
            self.k[self.free]=np.maximum(k[self.free],1e-14)
            self.omega[self.free]=np.maximum(w[self.free],1e-10)
            self.nut=self.closure()['nut']
        # Advance passive temperature with bounded graph transport.
        out=self.weights['outlet']*np.maximum(us[:,E.ax],0)
        A=self.mass+self.monotone(-ad.T+diags(out)+E.diffusion(self.alpha+self.nut/self.turbulentPrandtl))
        b=M*self.T+self.heatload
        self.T=self.solve(A,b,self.inlet,self.thermalFree,np.zeros(E.n),'T')
        self.time+=dt
        if not np.isfinite(self.u).all() or np.max(abs(self.u))>5 or not np.isfinite(self.T).all():
            raise RuntimeError('Unstable solution')
        if self.progress is not None:
            metrics = self.metrics()
            self.progress.emit('continuity', 'RMS divergence (1/s)', metrics['divRMS'])
            self.progress.emit('continuity', 'absolute volume flux imbalance', abs(metrics['massError']))

    def metrics(self) -> dict:
        """Compute current integrated flow, wall and numerical diagnostics."""
        E=self.e
        w=self.weights
        u=self.u
        out=w['outlet']*u[:,E.ax]
        pos=np.maximum(out,0)
        vol=E.mass.sum()
        q=self.speed*self.g.area
        grad=E.grad(u)
        div=np.trace(grad,axis1=-2,axis2=-1)+(E.at(u[:,1])/E.r if E.axisym else 0)
        return dict(t=self.time,dp=self.liquid.density*w['inlet']@self.p/w['inlet'].sum(),bulkRise=pos@self.T/max(pos.sum(),1e-30),wallMean=w['heated']@self.T/w['heated'].sum(),wallMax=self.T[self.wall].max(),meanT=E.mass@self.T/vol,minT=self.T.min(),rmsU=np.sqrt(E.mass@np.sum(u*u,axis=1)/vol),massError=(out.sum()-q)/q,divRMS=np.sqrt(np.sum(E.W*div**2)/vol),nutMax=self.nut.max(),clips=self.clips)
