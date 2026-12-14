"""Rotationally periodic 3D prism projection, complete central-row stencils.

Restricts the full Cartesian FE operators to the two-cell rotationally invariant
subspace. All three vector components remain unknown; periodicity excludes
longer-wavelength circumferential modes. Only symmetric concentric geometry,
uniform boundary conditions and alternating angular diagonals are supported.
"""
import numpy as np
from scipy.sparse import coo_matrix,diags,bmat
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from .projectedFlow import Elements,ProjectedFlow
from .turbulence import SST
from numericalResearch.materials import Liquid
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.geometry.annularDomain import AnnularDomain
from numericalResearch.meshing.steppedMesh import PeriodicPrismStencil
from numericalResearch.meshing.quality import prismQuality
from numericalResearch.meshing.topology import CellTopology

class PeriodicPrismFlow:
    def __init__(self, g: AnnularDomain, stencil: PeriodicPrismStencil,
                 mode: str, dt: float = .02, heat: float = 20000., speed: float = .05,
                 *, liquid: Liquid = Liquid(), turbulenceIntensity: float = .05,
                 turbulenceLengthScaleFraction: float = .07,
                 turbulentPrandtl: float = .9, pressureStabilization: float = .02,
                 progress: SolverProgress | None = None) -> None:
        """Configure the rotationally periodic 3D annular projection problem."""
        self.progress = progress
        if min(turbulenceIntensity, turbulenceLengthScaleFraction, turbulentPrandtl, pressureStabilization) <= 0:
            raise ValueError('Positive turbulence and stabilization inputs required')
        if mode not in ('laminar','sst') or dt<=0 or heat<0 or speed<=0:
            raise ValueError('Invalid flow inputs')
        self.g=g
        self.mode=mode
        self.dt=dt
        self.heat=heat
        self.speed=speed
        self.liquid=liquid
        self.nu=liquid.nu
        self.alpha=liquid.alpha
        self.turbulentPrandtl=turbulentPrandtl
        self.model=SST()
        self.time=0.
        self.clips=0
        if not isinstance(stencil, PeriodicPrismStencil):
            raise TypeError('Expected prebuilt periodic prism mesh')
        self.stencil = stencil
        nt=stencil.angularPoints
        if nt<8 or nt%2 or not stencil.symmetricDiagonals:
            raise ValueError('Even angular count and symmetric diagonals required')
        p,c,kind,r,z=stencil.arrays(g,3)
        self.fullPoints=p
        self.fullCells=c
        self.r=r
        self.z=z
        self.nt=nt
        angle=np.mod(np.arctan2(p[:,1],p[:,0]),2*np.pi)
        k=np.rint(angle*nt/(2*np.pi)).astype(int)%nt
        rho=np.linalg.norm(p[:,:2],axis=1)
        ri=np.argmin(abs(rho[:,None]-r),axis=1)
        zi=np.argmin(abs(p[:,2,None]-z),axis=1)
        fullGroup=(zi*len(r)+ri)*2+k%2
        self.fullTheta=angle
        c=c[np.all(k[c]<=6,axis=1)]
        ids=np.unique(c)
        remap=np.full(len(p),-1,int)
        remap[ids]=np.arange(len(ids))
        c=remap[c]
        p=p[ids]
        k=k[ids]
        rho=rho[ids]
        group=fullGroup[ids]
        self.e=E=Elements(p,c,kind)
        mid=np.flatnonzero((k==2)|(k==3))
        self.mid=mid
        table={g:i for i,g in enumerate(group[mid])}
        self.map=np.array([table[x] for x in group])
        self.fullMap=np.array([table[x] for x in fullGroup])
        self.n=len(mid)
        self.R=coo_matrix((np.ones(len(p)),(np.arange(len(p)),self.map)),shape=(len(p),self.n)).tocsr()
        self.theta=k*2*np.pi/nt
        cs=np.cos(self.theta)
        sn=np.sin(self.theta)
        self.rot=np.zeros((len(p),3,3))
        self.rot[:,0,0]=cs
        self.rot[:,0,1]=-sn
        self.rot[:,1,0]=sn
        self.rot[:,1,1]=cs
        self.rot[:,2,2]=1
        self.B=[sum(E.B[i][mid]@diags(self.rot[:,i,j])@self.R for i in range(3)).tocsr() for j in range(3)]
        self.mass=E.mass[mid]
        self.K=self.reduce(E.K)
        # Physical boundary integrals; exclude artificial stencil cuts.
        topology=CellTopology.fromCells(c,kind,len(p))
        weights={tag:np.zeros(len(p)) for tag in ('inlet','outlet','heated','outer')}
        for raw in topology.faces[topology.boundaryIds]:
            f=np.array(list(dict.fromkeys(raw.tolist())),int)
            if np.all(k[f]==0) or np.all(k[f]==6):
                continue
            x=p[f]
            rr=rho[f]
            zz=x[:,2]
            tag='inlet' if np.allclose(zz,0,atol=1e-11,rtol=0) else 'outlet' if np.allclose(zz,g.length,atol=1e-11,rtol=0) else 'outer' if np.allclose(rr,g.b,atol=1e-11,rtol=0) else 'heated'
            area=np.linalg.norm(np.cross(x[1]-x[0],x[2]-x[0]))/2
            if len(f)==4:
                area+=np.linalg.norm(np.cross(x[2]-x[0],x[3]-x[0]))/2
            weights[tag][f]+=area/len(f)
        self.weights=w={tag:v[mid] for tag,v in weights.items()}
        self.wall=np.flatnonzero(w['heated']+w['outer'])
        self.inlet=np.flatnonzero(w['inlet'])
        self.outlet=np.flatnonzero(w['outlet'])
        self.fixed=np.union1d(self.wall,self.inlet)
        self.free=np.setdiff1d(np.arange(self.n),self.fixed)
        self.pfree=np.setdiff1d(np.arange(self.n),self.outlet)
        self.thermalFree=np.setdiff1d(np.arange(self.n),self.inlet)
        rr=rho[mid]
        a,b=g.a,g.b
        u=b*b-rr*rr-(b*b-a*a)*np.log(b/rr)/np.log(b/a)
        u[self.wall]=0
        u*=speed*g.area/(nt/2*(w['inlet']@u))
        self.bc=np.zeros((self.n,3))
        self.bc[self.inlet,2]=u[self.inlet]
        self.u=self.bc.copy()
        self.p=np.zeros(self.n)
        self.T=np.zeros(self.n)
        self.kin,self.win=self.model.inlet(speed,turbulenceIntensity,turbulenceLengthScaleFraction*2*(b-a))
        self.k=np.full(self.n,self.kin)
        self.omega=np.full(self.n,self.win)
        self.kbc=self.k.copy()
        self.kbc[self.wall]=0
        self.wbc=self.omega.copy()
        self.wbc[self.wall]=60*self.nu/(.075*cKDTree(p[np.isin(self.map,self.free)]).query(p[mid[self.wall]])[0]**2)
        self.k[self.fixed]=self.kbc[self.fixed]
        self.omega[self.fixed]=self.wbc[self.fixed]
        self.nut=np.zeros_like(E.W)
        self.C=pressureStabilization*dt*self.K
        M=diags(1/self.mass[self.free])
        S=self.C/dt
        for B in self.B:
            b=B[:,self.free]
            S=S+b@M@b.T
        self.pressureMatrix = S[self.pfree][:,self.pfree].tocsc()
        self.pressure = splu(self.pressureMatrix)
        self.massMatrix=diags(E.mass/dt)
        self.heatload=heat*w['heated']/(liquid.density*liquid.specificHeat)
        self.energyOut=0.
        self.energyInlet=0.
        self.energyError=0.
        q=prismQuality(self.fullPoints,self.fullCells)
        self.quality=dict(minQ=float(q['quality'].min()),q01=float(np.quantile(q['quality'],.01)),pctBelow005=float(100*np.mean(q['quality']<.05)),minSJ=float(q['scaledJacobian'].min()),minDet=float(q['minimumDeterminant'].min()))
    def reduce(self,A):
        return (A[self.mid]@self.R).tocsr()
    def expandU(self):
        return np.einsum('nij,nj->ni',self.rot,self.u[self.map])
    def vectorMatrix(self,A):
        a=A[self.mid].tocoo()
        i,j=a.row,a.col
        d=self.theta[j]-self.theta[self.mid[i]]
        col=self.map[j]
        n=self.n
        def mat(v):
            return coo_matrix((a.data*v,(i,col)),shape=(n,n)).tocsr()
        C,S,Z=mat(np.cos(d)),mat(np.sin(d)),mat(np.ones(len(i)))
        return bmat([[C,-S,None],[S,C,None],[None,None,Z]],format='csr')
    def monotone(self,A):
        return ProjectedFlow.monotone(self,A)
    def solve(self, A, b: np.ndarray, fixed: np.ndarray, free: np.ndarray, bc: np.ndarray, stage: str) -> np.ndarray:
        """Solve one constrained equation and report its true linear residual."""
        x = bc.copy()
        matrix = A[free][:, free].tocsc()
        rhs = b[free] - A[free][:, fixed] @ bc[fixed]
        x[free] = splu(matrix).solve(rhs)
        if self.progress is not None:
            residual = np.linalg.norm(matrix @ x[free] - rhs) / max(np.linalg.norm(rhs), 1e-300)
            self.progress.emit(stage, 'relative algebraic residual', residual, method='LU')
        return x
    def closure(self) -> dict:
        """Evaluate the shared SST closure at integration points."""
        E=self.e
        u=E.grad(self.expandU())
        k=self.k[self.map]
        w=self.omega[self.map]
        d=self.g.wallDistance(E.r,E.at(E.p[:,2]))
        return self.model.coefficients(self.nu,E.at(k),E.at(w),d,u,E.grad(k),E.grad(w))
    def step(self) -> None:
        """Advance one physical timestep: momentum, pressure, closure and energy."""
        E=self.e
        dt=self.dt
        if self.progress is not None:
            self.progress.begin(self.time + dt, dt)
        M=self.mass/dt
        ad=E.advection(self.expandU())
        diff=E.diffusion(self.nu+self.nut)
        A=self.vectorMatrix(self.massMatrix+self.monotone(ad+diff))
        rhs=np.concatenate([M*self.u[:,i]+B.T@self.p for i,B in enumerate(self.B)])
        fixed=np.concatenate([self.fixed+i*self.n for i in range(3)])
        free=np.concatenate([self.free+i*self.n for i in range(3)])
        us=self.solve(A,rhs,fixed,free,self.bc.T.ravel(),'momentum').reshape(3,-1).T.copy()
        div=sum(B@us[:,i] for i,B in enumerate(self.B))
        dp=np.zeros(self.n)
        pressureRhs = (-(div+self.C@self.p)/dt)[self.pfree]
        dp[self.pfree] = self.pressure.solve(pressureRhs)
        if self.progress is not None:
            residual = np.linalg.norm(self.pressureMatrix @ dp[self.pfree] - pressureRhs) / max(np.linalg.norm(pressureRhs), 1e-300)
            self.progress.emit('pressure', 'relative algebraic residual', residual, method='LU')
        self.p+=dp
        for i,B in enumerate(self.B):
            us[self.free,i]+=dt*(B.T@dp)[self.free]/self.mass[self.free]
        # Advance closure variables using the corrected velocity.
        self.u=us
        ad=E.advection(self.expandU())
        if self.mode=='sst':
            c=self.closure()
            W=np.maximum(E.at(self.omega[self.map]),self.model.omegaFloor)
            nut=c['nut']
            def scalar(old,diff,source,sink,bc,stage):
                A=self.reduce(self.massMatrix+self.monotone(ad+E.diffusion(diff))+diags(E.load(sink)))
                return self.solve(A,M*old+E.load(source)[self.mid],self.fixed,self.free,bc,stage)
            k=scalar(self.k,self.nu+c['sigmaK']*nut,c['production'],.09*W,self.kbc,'k')
            w=scalar(self.omega,self.nu+c['sigmaOmega']*nut,c['omegaProduction']+np.maximum(c['cross'],0),c['beta']*W+np.maximum(-c['cross'],0)/W,self.wbc,'omega')
            self.clips+=int(np.count_nonzero(k[self.free]<1e-14)+np.count_nonzero(w[self.free]<1e-10))
            self.k[self.free]=np.maximum(k[self.free],1e-14)
            self.omega[self.free]=np.maximum(w[self.free],1e-10)
            self.nut=self.closure()['nut']
        # Advance passive temperature with bounded graph transport.
        out=self.weights['outlet']*np.maximum(us[:,2],0)
        A=self.reduce(self.massMatrix+self.monotone(-ad.T+E.diffusion(self.alpha+self.nut/self.turbulentPrandtl)))+diags(out)
        b=M*self.T+self.heatload
        self.T=self.solve(A,b,self.inlet,self.thermalFree,np.zeros(self.n),'temperature')
        self.time+=dt
        residual=A@self.T-b
        self.energyInlet+=dt*residual[self.inlet].sum()
        self.energyOut+=dt*out@self.T
        self.energyError=(self.mass@self.T+self.energyOut-self.energyInlet-self.time*self.heatload.sum())/(self.time*self.heatload.sum())
        if not np.isfinite(self.u).all() or not np.isfinite(self.T).all() or np.max(abs(self.u))>5:
            raise RuntimeError('Unstable')
        if self.progress is not None:
            metrics = self.metrics()
            self.progress.emit('continuity', 'RMS divergence (1/s)', metrics['divRMS'])
            self.progress.emit('continuity', 'absolute volume flux imbalance', abs(metrics['massError']))

    def metrics(self) -> dict:
        """Compute current integrated flow, wall and numerical diagnostics."""
        E=self.e
        w=self.weights
        out=w['outlet']*self.u[:,2]
        pos=np.maximum(out,0)
        vol=self.mass.sum()
        q=self.speed*self.g.area
        grad=E.grad(self.expandU())
        div=np.trace(grad,axis1=-2,axis2=-1)
        return dict(t=self.time,dp=self.liquid.density*w['inlet']@self.p/w['inlet'].sum(),bulkRise=pos@self.T/max(pos.sum(),1e-30),wallMean=w['heated']@self.T/w['heated'].sum(),wallMax=self.T[np.flatnonzero(w['heated'])].max(),meanT=self.mass@self.T/vol,minT=self.T.min(),rmsU=np.sqrt(self.mass@np.sum(self.u*self.u,axis=1)/vol),massError=(out.sum()*self.nt/2-q)/q,divRMS=np.sqrt(np.sum(E.W*div**2)/E.W.sum()),nutMax=self.nut.max(),clips=self.clips,energyError=self.energyError,swirlMax=np.max(abs(self.u[:,1])))
    def fullFields(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Reconstruct Cartesian velocity, temperature rise and modified pressure."""
        u=self.u[self.fullMap]
        c=np.cos(self.fullTheta)
        s=np.sin(self.fullTheta)
        return np.column_stack((c*u[:,0]-s*u[:,1],s*u[:,0]+c*u[:,1],u[:,2])),self.T[self.fullMap],self.p[self.fullMap]
