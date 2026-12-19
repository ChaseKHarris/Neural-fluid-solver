"""Research incompressible laminar/RANS/URANS solver on linear elements and experimental steady quadratic volumes.
Equal-order stabilized Galerkin, Picard coupling, backward Euler; SI units.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import bmat, diags, coo_matrix, csr_matrix, hstack
from .flowElements import FlowElements, constrainedSolve
from .flowBoundary import FlowBoundaries, valueAt
from .turbulence import Laminar, SST, PrescribedSST
from .nonlinear import AndersonSettings, InexactLinearSettings, TemporalPredictorSettings
from .flowIteration import FlowIteration
from .conservation import ConservationSettings, BoundaryFluxMonitor
from .turbulenceIteration import TurbulenceIterationSettings
from numericalResearch.execution import ExecutionSettings


from numericalResearch.materials import Liquid
from numericalResearch.diagnostics.progress import SolverProgress


def _boundedBlockCSR(blocks, disk=False):
    """Pack a CSR block matrix one row block at a time, consuming its lists."""
    nrow=sum(row[0].shape[0] for row in blocks)
    ncol=sum(block.shape[1] for block in blocks[0])
    nnz=sum(block.nnz for row in blocks for block in row)
    indexType=np.int64 if max(nrow,ncol,nnz)>np.iinfo(np.int32).max else np.int32
    dtype=np.result_type(*(block.dtype for row in blocks for block in row))
    if disk and nnz:
        return _fileBlockCSR(blocks,nrow,ncol,nnz,dtype,indexType)
    data=np.empty(nnz,dtype=dtype)
    indices=np.empty(nnz,dtype=indexType)
    ptr=np.empty(nrow+1,dtype=indexType)
    ptr[0]=0
    i=k=0
    for j in range(len(blocks)):
        row=hstack(blocks[j],format='csr')
        blocks[j].clear()
        n=row.shape[0]; m=row.nnz
        data[k:k+m]=row.data
        indices[k:k+m]=row.indices
        np.add(row.indptr[1:],k,out=ptr[i+1:i+n+1])
        i+=n; k+=m
        del row
    if i!=nrow or k!=nnz:raise RuntimeError('Unexpected block CSR structure')
    return csr_matrix((data,indices,ptr),shape=(nrow,ncol))

 
def _fileBlockCSR(blocks,nrow,ncol,nnz,dtype,indexType):
    """Stream exact assembled row chunks to files; reopen as original CSR."""
    import os, shutil, tempfile
    ptr=np.zeros(nrow+1,dtype=indexType)
    required=nnz*(np.dtype(dtype).itemsize+np.dtype(indexType).itemsize)+ptr.nbytes
    with tempfile.TemporaryDirectory(prefix='momentum-csr-') as directory:
        if shutil.disk_usage(directory).free < required+512*1024**2:
            raise OSError('Insufficient scratch space for original momentum CSR')
        paths=[os.path.join(directory,name) for name in ('data','indices','indptr')]
        i=k=0
        with open(paths[0],'wb') as values,open(paths[1],'wb') as columns:
            cacheStart=0
            for blocksRow in blocks:
                for start in range(0,blocksRow[0].shape[0],8192):
                    row=hstack([block[start:start+8192] for block in blocksRow],format='csr')
                    row.data.astype(dtype,copy=False).tofile(values)
                    row.indices.astype(indexType,copy=False).tofile(columns)
                    n=row.shape[0]
                    np.add(row.indptr[1:],k,out=ptr[i+1:i+n+1],dtype=indexType)
                    i+=n; k+=row.nnz
                    if k-cacheStart >= 16_000_000 and hasattr(os,'posix_fadvise'):
                        for f,dt in ((values,dtype),(columns,indexType)):
                            os.fsync(f.fileno())
                            size=np.dtype(dt).itemsize
                            os.posix_fadvise(f.fileno(),cacheStart*size,(k-cacheStart)*size,os.POSIX_FADV_DONTNEED)
                        cacheStart=k
                blocksRow.clear()
            for f in (values,columns):os.fsync(f.fileno())
        if (i,k)!=(nrow,nnz):raise RuntimeError('Unexpected file-backed CSR structure')
        ptr.tofile(paths[2])
        A=csr_matrix((nrow,ncol),dtype=dtype)
        for name,path,dt,count in zip(('data','indices','indptr'),paths,(dtype,indexType,indexType),(nnz,nnz,nrow+1)):
            if os.stat(path).st_size!=count*np.dtype(dt).itemsize:raise OSError('Incomplete CSR scratch file')
            backing=np.memmap(path,dtype=dt,mode='r',shape=(count,))
            backing._cacheFile=open(path,'rb')
            setattr(A,name,backing)
        return A


@dataclass(frozen=True)
class FlowSettings:
    tolerance: float = 1e-7
    maxIterations: int = 100
    relaxation: float = .7
    stabilization: float = .5
    linearTolerance: float = 1e-9
    skewConvection: bool = False
    gradDiv: float = 0.
    pseudoIterations: int = 0
    pseudoTimeStep: float = .001
    pseudoGrowth: float = 1.5
    adaptiveRelaxation: bool = False
    quadraticStrongResidual: bool = True
    memoryBoundedMomentum: bool = False
    quadraticMixedPressure: bool = True
    thermalScheme: str = 'auto'
    anderson: AndersonSettings = AndersonSettings()
    inexactLinear: InexactLinearSettings = InexactLinearSettings()
    temporalPredictor: TemporalPredictorSettings = TemporalPredictorSettings()
    turbulenceIteration: TurbulenceIterationSettings = TurbulenceIterationSettings()
    conservation: ConservationSettings = ConservationSettings()
    def __post_init__(self):
        if not 0<self.tolerance<1 or not isinstance(self.maxIterations,int) or self.maxIterations<1 or not 0<self.relaxation<=1 or not 0<self.stabilization<=1 or not 0<self.linearTolerance<1: raise ValueError('Invalid flow settings')
        if not np.isfinite([self.gradDiv,self.pseudoTimeStep,self.pseudoGrowth]).all() or self.gradDiv<0 or self.pseudoTimeStep<=0 or self.pseudoGrowth<1 or not isinstance(self.pseudoIterations,int) or not 0<=self.pseudoIterations<self.maxIterations or self.thermalScheme not in ('auto','supg','conservativeGraph','conservativeGalerkin','conservativeSUPG'):
            raise ValueError('Invalid robust flow controls')


@dataclass(frozen=True)
class FlowState:
    velocity: np.ndarray
    pressure: np.ndarray # modified pressure Pa for SST
    temperature: np.ndarray
    k: np.ndarray
    omega: np.ndarray
    time: float
    meshId: str


@dataclass(frozen=True)
class FlowResult:
    state: FlowState
    iterations: int
    converged: bool
    relativeUpdate: float
    divergenceRMS: float
    netVolumeFlux: float
    clippedTurbulenceNodes: int
    def field(self,mesh,name):
        from numericalResearch.meshing.identity import MeshField
        if mesh.fingerprint()!=self.state.meshId: raise ValueError('Result belongs to a different mesh')
        return MeshField.fromMesh(mesh,getattr(self.state,name),entityAxis=0)


class IncompressibleSolver:
    """Same spatial operator for steady laminar/RANS and transient laminar/URANS.
    No LES, compressibility, buoyancy, periodic BC or transition model.
    The pressure outlet is a prescribed normal traction, not a nodal pressure BC.
    """
    def __init__(self,mesh,boundaries,liquid=Liquid(),model=Laminar(),settings=FlowSettings(),bodyForce=None, *, progress: SolverProgress | None = None, linearReducer=None, execution=ExecutionSettings()):
        self.execution = execution
        self.progress = progress
        self.linearReducer = linearReducer
        self.thermalDiagnostics = {}
        self.nonlinearDiagnostics = {}
        self._activeLinearTolerance = settings.linearTolerance
        if not isinstance(model,(Laminar,SST)): raise TypeError('Expected Laminar or SST')
        if mesh.metrics.get('method')=='quadratic_screw_volume':
            if not isinstance(model,Laminar):raise NotImplementedError('Quadratic volume SST transport has not been verified')
            from .quadraticFlowElements import QuadraticFlowElements
            self.fe=QuadraticFlowElements(mesh,execution=execution,deferMetric=settings.memoryBoundedMomentum)
            if settings.quadraticMixedPressure and linearReducer is not None and not getattr(linearReducer,'supportsInexact',False):
                raise NotImplementedError('Reduced-order mixed pressure is not verified')
        elif mesh.metrics.get('method')=='helical_mapped_planes':
            from .helicalPlanes import HelicalFlowElements
            self.fe=HelicalFlowElements(mesh,mesh.metrics['helicalPitch'],mesh.metrics['axialQuadrature'],execution=execution)
        else:
            self.fe=FlowElements(mesh,execution=execution)
        self.bc=FlowBoundaries(self.fe,boundaries); self.meshId=mesh.fingerprint(); self.liquid=liquid; self.model=model; self.settings=settings; self.bodyForce=bodyForce if bodyForce is not None else np.zeros(self.fe.dim)
        self.massFlux=BoundaryFluxMonitor(self.bc)
        self.distance,self.wallOmega=self.bc.wallDistances(liquid.nu) if isinstance(model,SST) else (None,None)

    def initial(self,velocity=None,pressure=0.,temperature=293.15,k=1e-6,omega=1.,time=0.):
        f=self.fe; u=valueAt(np.zeros(f.dim) if velocity is None else velocity,f.xyz,time,(f.dim,)); p=valueAt(pressure,f.xyz,time); T=valueAt(temperature,f.xyz,time); K=valueAt(k,f.xyz,time); W=valueAt(omega,f.xyz,time)
        if np.any(K<0) or np.any(W<=0): raise ValueError('Invalid initial turbulence fields')
        for name,a in [('velocity',u),('temperature',T)]+([('k',K),('omega',W)] if isinstance(self.model,SST) else []):
            i,v=self.bc.fixed(name,time,self.wallOmega); a[i]=v
        return FlowState(u,p,T,K,W,float(time),self.meshId)

    def solveLinearSystem(self,A,b,fixed,values,*,stage,field):
        if self.linearReducer is not None:
            tolerance = self._activeLinearTolerance
            if tolerance > self.settings.linearTolerance and getattr(self.linearReducer,'supportsInexact',False):
                return self.linearReducer.solve(A,b,fixed,values,tolerance,progress=self.progress,stage=stage,field=field,inexact=True)
            return self.linearReducer.solve(A,b,fixed,values,self.settings.linearTolerance,progress=self.progress,stage=stage,field=field)
        return constrainedSolve(A,b,fixed,values,self.settings.linearTolerance,progress=self.progress,stage=stage)

    def _scalar(self,w,diff,rate,old,source,reaction,fixed,values,extra=None):
        f=self.fe; N=f.shape; G=f.G; adv=np.einsum('eqad,eqd->eqa',G,w); tau=f.tau(w,diff,rate,self.settings.stabilization); test=N+tau[...,None]*adv
        A=f.bilinear(test,(rate+reaction)[...,None]*N+adv)+f.diffusion(diff)
        b=f.load(test,rate*f.at(old)+source)
        if extra is not None: b+=extra
        return self.solveLinearSystem(A,b,fixed,values,stage='temperature',field='temperature')

    def _positiveScalar(self,w,diff,rate,old,source,reaction,fixed,values,field):
        """Low-order monotone graph transport for positive closure variables.

        Lump mass/reaction and add symmetric edge diffusion to remove positive
        off-diagonal coefficients. This is intentionally diffusive, not FCT.
        """
        f=self.fe; N=f.shape; G=f.G; adv=np.einsum('eqad,eqd->eqa',G,w)
        A=f.bilinear(N,adv)+f.diffusion(diff)
        off=A-diags(A.diagonal()); edge=off.maximum(off.T).maximum(0.); edge.eliminate_zeros()
        A=A+diags(np.asarray(edge.sum(axis=1)).ravel())-edge
        mass=f.load(N,np.full(f.W.shape,rate)); sink=f.load(N,reaction)
        return self.solveLinearSystem(A+diags(mass+sink),mass*old+f.load(N,source),fixed,values,stage='SST transport',field=field)

    def _momentum(self,u,nut,rate,old,time,force):
        a=self.fe.assembly
        previous=getattr(a,'momentumScratchBounded',False)
        bounded=self.settings.memoryBoundedMomentum and self.settings.quadraticMixedPressure and not self.settings.skewConvection and hasattr(self.fe,'pressureProlongation')
        if bounded:a.momentumScratchBounded=True
        try:
            return self._momentumImpl(u,nut,rate,old,time,force)
        finally:
            if bounded:a.momentumScratchBounded=previous

    def _momentumImpl(self,u,nut,rate,old,time,force):
        assemblyStart = perf_counter()
        f=self.fe; d=f.dim; n=f.n; N=f.shape; G=f.G; w=f.at(u); nu=self.liquid.nu+nut; adv=np.einsum('eqad,eqd->eqa',G,w)
        mixed=self.settings.quadraticMixedPressure and hasattr(f,"pressureProlongation")
        bounded=self.settings.memoryBoundedMomentum and mixed and not self.settings.skewConvection
        if bounded:
            # Mixed non-skew assembly never uses tau. Avoid materializing
            # full-grid stabilization or zero rate arrays in steady solves.
            tau=None; test=N; op=adv if rate==0. else rate*N+adv
            P=f.pressureProlongation()
        else:
            tau=f.tau(w,nu,rate,self.settings.stabilization); test=N+tau[...,None]*adv; op=rate*N+adv
            if mixed:
                tau=np.zeros_like(tau);test=N
                P=f.pressureProlongation()
        diffusion=f.diffusion(nu)
        if self.settings.skewConvection:
            C=f.bilinear(N,adv)
            rows=[]; cols=[]; data=[]
            for bc,_,rules in self.bc.patches:
                if bc.wall: continue
                for ids,shape,_,A in rules:
                    flux=float((shape@u[ids])@A)
                    if bc.pressure is not None: flux=max(flux,0.)
                    a,b=np.meshgrid(ids,ids,indexing='ij')
                    rows.extend(a.ravel()); cols.extend(b.ravel())
                    data.extend((.5*flux*np.outer(shape,shape)).ravel())
            B=coo_matrix((data,(rows,cols)),shape=(n,n)).tocsr()
            base=f.bilinear(N,rate*N)+.5*(C-C.T)+B+f.bilinear(tau[...,None]*adv,op)+diffusion
        else:
            base=f.bilinear(test,op)+diffusion
        gamma=self.settings.gradDiv*(nu+f.h[:,None]*np.linalg.norm(w,axis=-1)) if self.settings.gradDiv else None
        strong=not mixed and self.settings.quadraticStrongResidual and hasattr(f,'ensureHessian')
        if strong:
            if not isinstance(self.model,Laminar):raise NotImplementedError('Strong residual assumes constant laminar viscosity')
            H=f.ensureHessian();lap=np.trace(H,axis1=-2,axis2=-1)
            # -div[nu(grad u + grad u.T)] in SUPG and PSPG strong residual.
            viscous=lambda i,j: -nu[...,None]*(H[...,i,j]+(lap if i==j else 0.))
        blockSpill=bounded and getattr(self.linearReducer,'spillMomentumBlocks',False)
        if blockSpill:
            from .rotationalOrbit import spillCSRBacking
            print('MOMENTUM_PHASE: assembling with exact per-block disk spill',flush=True)
        def keep(block):
            if blockSpill:spillCSRBacking(block)
            return block
        blocks=[]
        for i in range(d):
            row=[]
            for j in range(d):
                if blockSpill and hasattr(f,'bilinearScaledLeft') and type(f.assembly).__name__!='CompiledAssembly':
                    v=f.bilinearScaledLeft(G[...,j],G[...,i],nu)
                else:v=f.bilinear(G[...,j]*nu[...,None],G[...,i])
                if self.settings.gradDiv: v=v+f.bilinear(G[...,i]*gamma[...,None],G[...,j])
                if strong:v=v+f.bilinear(tau[...,None]*adv,viscous(i,j))
                row.append(keep(v+base if i==j else v))
            grad=-f.bilinear(G[...,i],N)
            row.append(keep(grad@P if mixed else grad+f.bilinear(tau[...,None]*adv,G[...,i])))
            blocks.append(row)
        prow=[]
        for j in range(d):
            v=f.bilinear(N,G[...,j])
            if not mixed:v=v+f.bilinear(tau[...,None]*G[...,j],op)
            if strong:
                for i in range(d):v=v+f.bilinear(tau[...,None]*G[...,i],viscous(i,j))
            prow.append(keep(P.T@v if mixed else v))
        if mixed:
            from scipy.sparse import csr_matrix
            pressureBlock=csr_matrix((P.shape[1],P.shape[1]))
        else:pressureBlock=f.diffusion(tau)
        blocks.append(prow+[pressureBlock])
        del row,prow,v,grad,pressureBlock,base,diffusion,gamma,op
        if self.settings.skewConvection:
            del C,B,rows,cols,data
        if bounded:
            del adv,w,nu
            print('MOMENTUM_PHASE: packing full CSR with row-block release',flush=True)
            A=_boundedBlockCSR(blocks,disk=getattr(self.linearReducer,'directFilePack',False))
        else:A=bmat(blocks,format='csr')
        del blocks
        source=f.at(force)+rate*f.at(old); traction,_=self.bc.loads(time,self.liquid.density,self.liquid.specificHeat)
        pressureLoad=np.zeros(P.shape[1]) if mixed else sum(f.load(tau[...,None]*G[...,i],source[...,i]) for i in range(d))
        b=np.concatenate([f.load(test,source[...,i])+traction[:,i] for i in range(d)]+[pressureLoad]); ids,v=self.bc.fixed('velocity',time)
        fixed=np.concatenate([ids+i*n for i in range(d)]); vals=v.T.ravel() if len(ids) else np.empty(0)
        if self.bc.closed:
            prescribed=np.zeros((n,d)); prescribed[ids]=v; flux=self.bc.flux(prescribed); scale=sum(np.linalg.norm(A) for _,_,rules in self.bc.patches for _,_,_,A in rules)*max(np.linalg.norm(prescribed,axis=1).max(),1e-15)
            if abs(flux)>1e-9*scale: raise ValueError('Closed velocity boundary has nonzero net flux')
            fixed=np.r_[fixed,d*n]; vals=np.r_[vals,0.]
        if self.progress is not None:
            self.progress.emit('momentum/pressure', 'assembly seconds', perf_counter()-assemblyStart)
        if mixed:
            if self.bc.closed and (P[0,0]!=1 or P[0].nnz!=1):raise ValueError('Mixed pressure gauge requires corner node zero')
        x=self.solveLinearSystem(A,b,fixed,vals,stage='momentum/pressure',field='momentum')
        p=P@x[d*n:] if mixed else x[d*n:]
        return x[:d*n].reshape(d,n).T,p*self.liquid.density

    def _closure(self,u,k,omega):
        f=self.fe; shape=f.W.shape
        if isinstance(self.model,Laminar): return dict(nut=np.zeros(shape))
        # No-wall homogeneous turbulence uses the outer coefficients.
        y=f.at(self.distance) if np.isfinite(self.distance).all() else np.full(shape,np.inf)
        return self.model.coefficients(self.liquid.nu,f.at(k),f.at(omega),y,f.grad(u),f.grad(k),f.grad(omega))

    def _turbulence(self,u,k,omega,old,rate,time):
        f=self.fe; m=self.model; c=self._closure(u,k,omega); w=f.at(u); z=np.zeros_like(c['nut']); nu=self.liquid.nu; K=np.maximum(f.at(k),m.kFloor); W=np.maximum(f.at(omega),m.omegaFloor)
        ik,vk=self.bc.fixed('k',time,self.wallOmega); iw,vw=self.bc.fixed('omega',time,self.wallOmega)
        if np.any(vk<0) or np.any(vw<=0): raise ValueError('Invalid turbulence boundary values')
        knew=self._positiveScalar(w,nu+c['sigmaK']*c['nut'],rate,old.k,c['production'],m.betaStar*W,ik,vk,'k')
        # Negative cross diffusion is lagged as a positive diagonal sink.
        onew=self._positiveScalar(w,nu+c['sigmaOmega']*c['nut'],rate,old.omega,c['omegaProduction']+np.maximum(c['cross'],0),c['beta']*W+np.maximum(-c['cross'],0)/W,iw,vw,'omega')
        freeK=np.ones(f.n,bool); freeK[ik]=False; freeW=np.ones(f.n,bool); freeW[iw]=False
        clipped=int(np.count_nonzero(knew[freeK]<m.kFloor)+np.count_nonzero(onew[freeW]<m.omegaFloor)); knew[freeK]=np.maximum(knew[freeK],m.kFloor); onew[freeW]=np.maximum(onew[freeW],m.omegaFloor); return knew,onew,clipped

    def _solve(self,old,dt,previousState=None):
        if self.progress is not None:
            self.progress.begin(old.time if dt is None else old.time + dt, 0. if dt is None else dt)
        if old.meshId!=self.meshId or self.fe.mesh.fingerprint()!=self.meshId: raise ValueError('Mesh identity changed')
        if old.velocity.shape!=(self.fe.n,self.fe.dim) or any(a.shape!=(self.fe.n,) for a in (old.pressure,old.temperature,old.k,old.omega)) or not all(np.isfinite(a).all() for a in (old.velocity,old.pressure,old.temperature,old.k,old.omega,old.time)) or np.any(old.k<0) or np.any(old.omega<=0): raise ValueError('Invalid flow state')
        self.thermalDiagnostics={}
        f=self.fe; s=self.settings; time=old.time if dt is None else old.time+dt
        rate=0. if dt is None else 1/dt
        force=valueAt(self.bodyForce,f.xyz,time,(f.dim,))
        iteration=FlowIteration(self,old,dt,previousState)
        self.nonlinearDiagnostics=iteration.diagnostics
        fields,it,converged,error,clipped=iteration.solve(force,rate)
        u,p=fields["velocity"],fields["pressure"]
        k=fields.get("k",old.k.copy()); omega=fields.get("omega",old.omega.copy())
        c=self._closure(u,k,omega); diff=self.liquid.alpha+c['nut']/self.model.turbulentPrandtl; i,v=self.bc.fixed('temperature',time); _,q=self.bc.loads(time,self.liquid.density,self.liquid.specificHeat)
        if dt is None and not len(i): raise ValueError('Steady thermal problem requires a temperature datum')
        # Do not run thermal transport on a rejected flow state when the
        # conservation gate is active. Return diagnostic fields only.
        if not converged and s.conservation.massImbalanceTolerance is not None:
            T=old.temperature.copy()
        elif dt is None and (s.thermalScheme in ('conservativeGalerkin','conservativeSUPG') or
                              (s.thermalScheme=='auto' and hasattr(f,'pressureProlongation'))):
            from .steadyEnergy import steadyEnergy
            T,self.thermalDiagnostics=steadyEnergy(self,u,scheme='conservative-galerkin' if s.thermalScheme=='conservativeGalerkin' else 'conservative-supg')
        elif s.thermalScheme=='conservativeGraph':
            from .thermalGraph import conservativeTemperature
            T=conservativeTemperature(self,u,diff,rate,old.temperature,q,i,v)
        else:
            T=self._scalar(f.at(u),diff,rate,old.temperature,np.zeros_like(diff),np.zeros_like(diff),i,v,q)
        div=np.trace(f.grad(u),axis1=-2,axis2=-1); rms=np.sqrt(np.sum(f.W*div**2)/f.W.sum()); state=FlowState(u,p,T,k,omega,time,self.meshId)
        if self.progress is not None:
            self.progress.emit('continuity', 'RMS divergence (1/s)', rms)
        return FlowResult(state,it,converged,error,float(rms),self.bc.flux(u),clipped)

    def steady(self,initial=None,raiseOnFailure=True):
        r=self._solve(self.initial() if initial is None else initial,None)
        if raiseOnFailure and not r.converged: raise RuntimeError(f'Steady Picard iteration failed: {r.relativeUpdate:g}')
        return r

    def step(self,state,dt,raiseOnFailure=True,*,previousState=None):
        """Advance using state as the old-time RHS; previousState is predictor-only."""
        if self.fe.mesh.metrics.get('method')=='quadratic_screw_volume':raise NotImplementedError('Quadratic volume transient mass/thermal transport has not been verified')
        if not np.isfinite(dt) or dt<=0: raise ValueError('Positive physical time step required')
        r=self._solve(state,dt,previousState)
        if raiseOnFailure and not r.converged: raise RuntimeError(f'Transient Picard iteration failed: {r.relativeUpdate:g}')
        return r

    def transient(self,state,dt,steps):
        """Yield accepted states one at a time; caller controls storage/callbacks."""
        if not isinstance(steps,int) or steps<1: raise ValueError('Positive step count required')
        previous=None
        for _ in range(steps):
            r=self.step(state,dt,previousState=previous); previous,state=state,r.state; yield r

