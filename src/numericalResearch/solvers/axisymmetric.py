"""Conservative axisymmetric finite volume projection for stepped annuli."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from .turbulence import SST
from numericalResearch.materials import Liquid
from numericalResearch.meshing.axisymmetricGrid import AxisymmetricGrid
from numericalResearch.diagnostics.progress import SolverProgress

class AxisymmetricSolver:
    """Laminar or SST URANS, incremental pressure projection, no swirl."""
    def __init__(self, mesh: AxisymmetricGrid, mode: str, speed: float, heat: float,
                 liquid: Liquid, T0: float, dt: float, *,
                 turbulenceIntensity: float = .05, turbulenceLengthScaleFraction: float = .07,
                 turbulentPrandtl: float = .9, progress: SolverProgress | None = None) -> None:
        """Initialize the cell-centered solver on a prebuilt orthogonal mesh."""
        self.dt = dt
        self.progress = progress
        self.turbulentPrandtl = turbulentPrandtl
        rho, mu, conductivity, cp = liquid.density, liquid.viscosity, liquid.conductivity, liquid.specificHeat
        self.pressureMatrix = mesh.laplacian(np.ones(mesh.n), mesh.outlet).tocsc()
        self.pressureLU = splu(self.pressureMatrix)
        if mode not in ('laminar','sst'):
            raise ValueError('Unknown closure')
        self.m=mesh
        self.mode=mode
        self.model=SST()
        self.speed=speed
        self.heat=heat
        self.rho=rho
        self.nu=mu/rho
        self.alpha=conductivity/(rho*cp)
        self.conductivity=conductivity
        self.cp=cp
        self.T0=T0
        m=mesh
        a,b=m.a,m.b
        l=np.log(b/a)
        G=8*self.nu*speed/(a*a+b*b-(b*b-a*a)/l)
        r=m.coords[m.inlet,1]
        vel=G/(4*self.nu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/l)
        self.inletU=vel*(speed*np.pi*(b*b-a*a)/(m.A[m.inlet]@vel))
        self.Q=float(m.A[m.inlet]@self.inletU)
        self.fixed=np.r_[m.inlet,m.wall]
        self.uBC=np.r_[self.inletU,np.zeros(len(m.wall))]
        self.vBC=np.zeros(len(self.fixed))
        self.kIn,self.wIn=self.model.inlet(speed,turbulenceIntensity,turbulenceLengthScaleFraction*2*(b-a))
        self.kBC=np.r_[np.full(len(m.inlet),self.kIn),np.zeros(len(m.wall))]
        self.wBC=np.r_[np.full(len(m.inlet),self.wIn),60*self.nu/(.075*m.D[m.wall]**2)]
        self.u=np.zeros((m.n,2))
        self.p=np.zeros(m.n)
        self.T=np.zeros(m.n)
        self.k=np.full(m.n,self.kIn)
        self.w=np.full(m.n,self.wIn)
        self.t=0.
        self.flux=np.zeros(len(m.O))
        self.nut=np.zeros(m.n)
        self.clips=0
        self.energyError=0.
        self.cumIn=0.
        self.cumOut=0.
        self.cumDiff=0.
    def transport(self, old, flux, diff, dt, faces, values, source=0., sink=0., extra=0., stage='transport') -> np.ndarray:
        m = self.m
        o,n=m.Oi,m.Ni
        q=flux[m.I]
        qp=np.maximum(q,0)
        qm=np.minimum(q,0)
        diag=np.bincount(o,weights=qp,minlength=m.n)+np.bincount(n,weights=-qm,minlength=m.n)
        b=m.V*(old/dt+source)+extra
        # Boundary outflow: use interior upwind value; inlet uses prescribed value.
        bc=np.zeros(len(m.O))
        bc[faces]=values
        q=flux[m.B]
        diag+=np.bincount(m.O[m.B],weights=np.maximum(q,0),minlength=m.n)
        b=b+np.bincount(m.O[m.B],weights=-np.minimum(q,0)*bc[m.B],minlength=m.n)
        c=m.faceValues(diff)[faces]*m.A[faces]/m.D[faces]
        b+=np.bincount(m.O[faces],weights=c*bc[faces],minlength=m.n)
        A=m.laplacian(diff,faces)+diags(diag+m.V*(1/dt+sink))+coo_matrix((np.r_[qm,-qp],(np.r_[o,n],np.r_[n,o])),shape=(m.n,m.n)).tocsr()
        result = splu(A.tocsc()).solve(b)
        if self.progress is not None:
            residual = np.linalg.norm(A @ result - b) / max(np.linalg.norm(b), 1e-300)
            self.progress.emit(stage, 'relative algebraic residual', residual, method='LU')
        return result

    def closure(self):
        m=self.m
        G=np.zeros((m.n,3,3))
        G[:,0,:2]=m.grad(self.u[:,0],self.fixed,self.uBC)
        G[:,1,:2]=m.grad(self.u[:,1],self.fixed,self.vBC)
        G[:,2,2]=self.u[:,1]/m.r
        c=self.model.coefficients(self.nu,self.k,self.w,m.distance,G,m.grad(self.k,self.fixed,self.kBC),m.grad(self.w,self.fixed,self.wBC))
        return tuple(c[key] for key in ("nut","production","omegaProduction","beta","sigmaK","sigmaOmega","cross"))
    def step(self) -> None:
        """Advance one physical timestep and record equation residuals."""
        dt = self.dt
        if self.progress is not None:
            self.progress.begin(self.t + dt, dt)
        m=self.m
        gradp=m.grad(self.p,m.outlet,0.)
        nu=self.nu+self.nut
        old=self.u.copy()
        gNu=m.grad(nu)
        gu=[m.grad(old[:,i],self.fixed,bc) for i,bc in enumerate((self.uBC,self.vBC))]
        # Variable-viscosity transpose-gradient correction; cylindrical hoop term implicit.
        correction=np.column_stack([gNu[:,0]*gu[0][:,i]+gNu[:,1]*gu[1][:,i] for i in (0,1)])
        us=np.column_stack([self.transport(old[:,i],self.flux,nu,dt,self.fixed,bc,source=-gradp[:,i]+correction[:,i],sink=nu/m.r**2 if i==1 else 0., stage=f'momentum {i}') for i,bc in enumerate((self.uBC,self.vBC))])
        # Rhie-Chow-style face prediction using prior pressure gradient.
        fs=np.zeros(len(m.O))
        for i in (0,1):
            f=m.I[m.axis[m.I]==i]
            fs[f]=m.A[f]*(m.faceValues(us[:,i]+dt*gradp[:,i])[f]-dt*(self.p[m.N[f]]-self.p[m.O[f]])/m.D[f])
        f=m.outlet
        fs[f]=m.A[f]*(us[m.O[f],0]+dt*gradp[m.O[f],0]+dt*self.p[m.O[f]]/m.D[f])
        fs[m.inlet]=-m.A[m.inlet]*self.inletU
        rhs = -m.sumFaces(fs) / dt
        dp = self.pressureLU.solve(rhs)
        if self.progress is not None:
            residual = np.linalg.norm(self.pressureMatrix @ dp - rhs) / max(np.linalg.norm(rhs), 1e-300)
            self.progress.emit('pressure', 'relative algebraic residual', residual, method='LU')
        self.p += dp
        self.u = us - dt * m.grad(dp, m.outlet, 0.)
        f=m.I
        fs[f]-=dt*m.A[f]*(dp[m.N[f]]-dp[m.O[f]])/m.D[f]
        f=m.outlet
        fs[f]+=dt*m.A[f]*dp[m.O[f]]/m.D[f]
        self.flux=fs
        if self.mode=='sst':
            nut,P,wp,beta,sk,sw,cross=self.closure()
            w=np.maximum(self.w,1e-10)
            k=self.transport(self.k,fs,self.nu+sk*nut,dt,self.fixed,self.kBC,source=P,sink=.09*w,stage='k')
            omega=self.transport(self.w,fs,self.nu+sw*nut,dt,self.fixed,self.wBC,source=wp+np.maximum(cross,0),sink=beta*w+np.maximum(-cross,0)/w,stage='omega')
            self.clips+=int(np.count_nonzero(k<1e-14)+np.count_nonzero(omega<1e-10))
            self.k=np.maximum(k,1e-14)
            self.w=np.maximum(omega,1e-10)
            self.nut=self.closure()[0]
        thermal=self.alpha+self.nut/self.turbulentPrandtl
        extra=np.bincount(m.O[m.hot],weights=self.heat*m.A[m.hot]/(self.rho*self.cp),minlength=m.n)
        self.T=self.transport(self.T,fs,thermal,dt,m.inlet,np.zeros(len(m.inlet)),extra=extra,stage='temperature')
        self.t+=dt
        out=m.outlet
        self.cumOut+=dt*np.sum(np.maximum(fs[out],0)*self.T[m.O[out]])*self.rho*self.cp
        self.cumDiff+=dt*np.sum(thermal[m.O[m.inlet]]*m.A[m.inlet]/m.D[m.inlet]*self.T[m.O[m.inlet]])*self.rho*self.cp
        self.energyError=(self.rho*self.cp*(m.V@self.T)+self.cumOut+self.cumDiff-self.heat*m.A[m.hot].sum()*self.t)/(self.heat*m.A[m.hot].sum()*self.t)
        if self.progress is not None:
            self.progress.emit('continuity', 'relative cell flux residual', self.metrics()['massResidual'])

    def metrics(self) -> dict:
        m=self.m
        f=m.outlet
        out=self.flux[f]
        hot=m.hot
        Tw=self.T[m.O[hot]]+self.heat*m.D[hot]/(self.conductivity+self.rho*self.cp*self.nut[m.O[hot]]/self.turbulentPrandtl)
        return dict(t=self.t,dp=self.rho*np.average(self.p[m.O[m.inlet]],weights=m.A[m.inlet]),outletU=out.sum()/m.A[f].sum(),bulkRise=out@self.T[m.O[f]]/out.sum(),wallMean=np.average(Tw,weights=m.A[hot]),wallMax=Tw.max(),fluidMean=m.V@self.T/m.V.sum(),minimumT=self.T.min(),rmsU=np.sqrt(m.V@np.sum(self.u**2,axis=1)/m.V.sum()),massResidual=np.max(np.abs(m.sumFaces(self.flux)))/self.Q,energyError=self.energyError,nutMax=self.nut.max(),kMean=m.V@self.k/m.V.sum() if self.mode=='sst' else 0.,clips=self.clips,backflow=float(np.minimum(out,0).sum()/self.Q))
