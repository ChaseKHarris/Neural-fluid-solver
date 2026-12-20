"""Damped Newton initializer for the existing steady laminar FE equations.

Analytic derivative of the skew Galerkin convection, outlet flux, grad-div
coefficient and equal-order SUPG/PSPG terms. The final original fixed-point
and conservation gate is still evaluated by FlowIteration; a Newton root
candidate alone cannot qualify a benchmark.
"""
import os
import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix, diags
from time import perf_counter

def extraJacobian(s,u,p,force,time=0.):
    f=s.fe;d=f.dim;N=f.shape;G=f.G;w=f.at(u);gu=f.grad(u);gp=f.grad(p)
    mixed=s.settings.quadraticMixedPressure and hasattr(f,'pressureProlongation')
    if not s.settings.skewConvection:raise ValueError("Newton initializer requires skew convection")
    if not mixed and s.settings.quadraticStrongResidual and hasattr(f,'ensureHessian'):
        raise ValueError("Strong residual equal-order Newton not implemented")
    nu=np.full(f.W.shape,s.liquid.nu)
    speed=np.linalg.norm(w,axis=-1)
    adv=np.einsum('eqad,eqd->eqa',G,w)
    div=np.trace(gu,axis1=-2,axis2=-1)
    dg=s.settings.gradDiv*f.h[:,None,None]*np.divide(w,speed[...,None],out=np.zeros_like(w),where=speed[...,None]>0)
    tau=f.tau(w,nu,0.,s.settings.stabilization)
    dtau=-4*tau[...,None]**3*w/(s.settings.stabilization**2*f.h[:,None,None]**2)
    strong=np.einsum('eqk,eqik->eqi',w,gu)+gp-f.at(force)
    # Face derivatives for the original positive-outflow flux in the Oseen form.
    rr=[];cc=[];vv=[]
    for bc,_,rules in s.bc.patches:
        if bc.wall:continue
        for ids,shape,_,area in rules:
            vel=shape@u[ids];flux=vel@area
            if bc.pressure is not None and flux<=0:continue
            outer=.5*np.outer(shape,shape)
            for i in range(d):
                for k in range(d):
                    rr.extend(np.repeat(ids+i*f.n,len(ids)));cc.extend(np.tile(ids+k*f.n,len(ids)))
                    vv.extend((outer*vel[i]*area[k]).ravel())
    face=coo_matrix((vv,(rr,cc)),shape=(d*f.n,d*f.n)).tocsr()
    blocks=[]
    for i in range(d):
        row=[]
        for k in range(d):
            J=.5*(f.bilinear(N,N*gu[...,i,k,None])-f.bilinear(G[...,k],N*w[...,i,None]))
            if s.settings.gradDiv:
                J+=f.bilinear(G[...,i],N*(dg[...,k]*div)[...,None])
            if not mixed:
                # Differentiate both the streamline test and the strong
                # advective term. Physical diffusion is constant.
                J+=f.bilinear((dtau[...,k,None]*adv+tau[...,None]*G[...,k])*strong[...,i,None],N)
                J+=f.bilinear(tau[...,None]*adv,N*gu[...,i,k,None])
            row.append(J+face[i*f.n:(i+1)*f.n,k*f.n:(k+1)*f.n])
        row.append(csr_matrix((f.n,f.pressureProlongation().shape[1] if mixed else f.n)))
        blocks.append(row)
    prow=[]
    for k in range(d):
        if mixed:prow.append(csr_matrix((f.pressureProlongation().shape[1],f.n)))
        else:
            J=sum(f.bilinear(G[...,i],N*(dtau[...,k]*strong[...,i]+tau*gu[...,i,k])[...,None]) for i in range(d))
            prow.append(J)
    npres=f.pressureProlongation().shape[1] if mixed else f.n
    blocks.append(prow+[csr_matrix((npres,npres))])
    return bmat(blocks,format='csr')

def mixedExtraJacobianAction(s,u,du,chunk=256,actedOn=None):
    """Apply D[A(u)](du)u for mixed Q2/Q1 skew convection, without global assembly."""
    f=s.fe
    if not (s.settings.quadraticMixedPressure and hasattr(f,'pressureProlongation') and s.settings.skewConvection):
        raise ValueError('Analytic matrix-free action requires mixed quadratic skew convection')
    out=np.zeros_like(u)
    for first in range(0,len(f.cells),chunk):
        sec=slice(first,first+chunk)
        ids=f.cells[sec]; N=f.shape[sec]; G=f.G[sec]; W=f.W[sec]
        local=u[ids]; perturb=du[ids]
        actionLocal=local if actedOn is None else actedOn[ids]
        w=np.einsum('eqa,eai->eqi',N,local)
        transported=w if actedOn is None else np.einsum('eqa,eai->eqi',N,actionLocal)
        dw=np.einsum('eqa,eai->eqi',N,perturb)
        grad=np.einsum('eqak,eai->eqik',G,actionLocal)
        conv=.5*np.einsum('eqik,eqk->eqi',grad,dw)
        adv=np.einsum('eqak,eqk->eqa',G,dw)
        part=np.einsum('eq,eqa,eqi->eai',W,N,conv)-.5*np.einsum('eq,eqa,eqi->eai',W,adv,transported)
        if s.settings.gradDiv:
            speed=np.linalg.norm(w,axis=-1)
            ds=np.divide(np.sum(w*dw,axis=-1),speed,out=np.zeros_like(speed),where=speed>0)
            gd=s.settings.gradDiv*f.h[sec,None]*ds*np.trace(grad,axis1=-2,axis2=-1)
            part+=np.einsum('eq,eqai,eq->eai',W,G,gd)
        np.add.at(out,ids,part)
    for bc,_,rules in s.bc.patches:
        if bc.wall:continue
        for ids,shape,_,area in rules:
            vel=shape@u[ids]
            if bc.pressure is not None and vel@area<=0:continue
            df=(shape@du[ids])@area
            value=vel if actedOn is None else shape@actedOn[ids]
            np.add.at(out,ids,.5*shape[:,None]*df*value)
    return out

def _trustRefit(a,b,D,p,radius):
    """Minimize ||az-b|| under ||Dz+p|| <= radius in the flux nullspace."""
    k=a.shape[1]
    R=np.linalg.qr(np.column_stack((a,b)),mode='r')
    S=np.linalg.qr(np.column_stack((D,p)),mode='r')
    M,h=R[:,:k],R[:,k]
    N,q=S[:,:k],S[:,k]
    def solve(lam):
        z,_,rank,_=np.linalg.lstsq(np.vstack((M,lam*N)),np.r_[h,-lam*q],rcond=1e-10)
        return z,rank,float(np.linalg.norm(N@z+q))
    z,rank,norm=solve(0.)
    if norm<=radius:return z,rank,0.,norm
    hi=max(np.linalg.norm(M)/max(np.linalg.norm(N),1e-300),1e-30)
    for _ in range(24):
        candidate=solve(hi)
        if candidate[2]<=radius:break
        hi*=4.
    else:raise ValueError('Flux-constrained trust radius is infeasible')
    lo=0.
    for _ in range(20):
        mid=(lo+hi)*.5
        trial=solve(mid)
        if trial[2]<=radius:
            hi,candidate=mid,trial
        else:lo=mid
    return candidate[0],candidate[1],hi,candidate[2]


def _exactOocScreen(merit0, local0, trialMerit, trialLocal, fraction, massPassed):
    return bool(massPassed and np.isfinite(trialMerit) and np.isfinite(trialLocal)
                and trialMerit<merit0*(1.-1e-4*fraction) and trialLocal<=local0)


def _exactOocNativeGate(trial, limits, linearTolerance):
    return bool(trial['mass']['passed'] and np.isfinite(trial['linearDefect'])
                and trial['linearDefect']<=linearTolerance
                and all(np.isfinite(trial['updates'][field]) and trial['updates'][field]<limits[field]
                        for field in ('velocity','pressure')))


def _residualBlendCoefficients(left, midpoint, right):
    q=2.*(left+right-2.*midpoint)
    return left,right-left-q,q


def _convexNativeFit(blocks,limits):
    """Minimize velocity defect with convex norm limits, in compressed coordinates."""
    from scipy.optimize import minimize
    k=blocks[0][0].shape[1]
    pairs=[]
    for a,b in blocks:
        R=np.linalg.qr(np.column_stack((a,b)),mode='r')
        pairs.append((R[:,:k],R[:,k]))
    _,sv,vh=np.linalg.svd(np.vstack([a for a,_ in pairs]),full_matrices=False)
    keep=sv>1e-12*sv[0]
    if not np.any(keep):return None
    scale=vh[keep].T/sv[keep]
    compact=[(a@scale,b) for a,b in pairs]
    def val(pair,q):
        a,b=pair
        r=a@q+b
        return float(r@r),2*(a.T@r)
    constraints=[]
    for pair,limit in zip(compact[1:],limits):
        constraints.append(dict(type='ineq',fun=lambda q,p=pair,l=limit:l*l-val(p,q)[0],
                                jac=lambda q,p=pair:-val(p,q)[1]))
    opt=minimize(lambda q:val(compact[0],q),np.zeros(scale.shape[1]),jac=True,
                 constraints=constraints,method='SLSQP',options={'maxiter':120,'ftol':1e-12})
    norms=[float(np.sqrt(max(0.,val(pair,opt.x)[0]))) for pair in compact]
    if not np.all(np.isfinite(norms)) or any(a>b+1e-8 for a,b in zip(norms[1:],limits)):
        return None
    return scale@opt.x,norms,int(opt.nit)


def _transportDerivativeAdjoint(s,u,actedOn,dual,chunk=256):
    """Adjoint in d of d -> A'(u;d) actedOn, on the active outlet branch."""
    f=s.fe
    out=np.zeros_like(u)
    for first in range(0,len(f.cells),chunk):
        sec=slice(first,first+chunk)
        ids=f.cells[sec]; N=f.shape[sec]; G=f.G[sec]; W=f.W[sec]
        uq=np.einsum('eqa,eai->eqi',N,u[ids])
        aq=np.einsum('eqa,eai->eqi',N,actedOn[ids])
        lq=np.einsum('eqa,eai->eqi',N,dual[ids])
        Ga=np.einsum('eqak,eai->eqik',G,actedOn[ids])
        Gl=np.einsum('eqak,eai->eqik',G,dual[ids])
        q=.5*(np.einsum('eqik,eqi->eqk',Ga,lq)-np.einsum('eqik,eqi->eqk',Gl,aq))
        if s.settings.gradDiv:
            speed=np.linalg.norm(uq,axis=-1)
            divProduct=np.trace(Ga,axis1=-2,axis2=-1)*np.trace(Gl,axis1=-2,axis2=-1)
            weight=np.divide(s.settings.gradDiv*f.h[sec,None]*divProduct,speed,
                             out=np.zeros_like(speed),where=speed>0.)
            q+=weight[:,:,None]*uq
        np.add.at(out,ids,np.einsum('eq,eqa,eqi->eai',W,N,q))
    for bc,_,rules in s.bc.patches:
        if bc.wall:continue
        for ids,shape,_,area in rules:
            if bc.pressure is not None and (shape@u[ids])@area<=0:continue
            contraction=float((shape@actedOn[ids])@(shape@dual[ids]))
            np.add.at(out,ids,.5*contraction*shape[:,None]*area)
    return out


def _projectContinuityAdjoint(factor, gradient, continuityRows):
    dual=factor.solveTranspose(gradient)
    dual=np.where(continuityRows,dual,0.)
    return gradient-(factor.matrix.T@(dual/factor.rows))/factor.cols


def _projectContinuityDirection(factor, direction, continuityRows):
    """Remove B d using one saddle backsolve, preserving zero fixed DOFs."""
    action=(factor.matrix@(direction/factor.cols))/factor.rows
    rhs=np.where(continuityRows,action,0.)
    return direction-factor.solve(rhs)


def steadyNewton(s,state,*,maximumIterations=16,wallLimit=0.,checkpoint=None,
                 velocityRegularization=0., velocityMassShift=False, matrixFree=False, matrixFreeRestart=8, matrixFreeCentral=False, matrixFreeAnalytic=False, matrixFreeBalanced=False, modelStep=False, signedModelStep=False, meritSubspace=False, krylovMerit=0, probeMerit=False, tailMerit=False, axialTailMerit=False, outletTailMerit=False):
    """Decrease the assembled steady residual, optionally regularizing the step.

    Regularization modifies only the velocity block of the Newton direction.
    The merit, trial residuals, and returned state use the original equations.
    """
    restartLimit=64 if matrixFreeAnalytic else 16
    if not isinstance(matrixFreeRestart,int) or not 1 <= matrixFreeRestart <= restartLimit:
        raise ValueError(f'Matrix-free restart must be between 1 and {restartLimit}')
    if matrixFreeAnalytic and (not matrixFree or matrixFreeCentral):
        raise ValueError('Analytic Jv requires matrix-free mode without centered differences')
    if matrixFreeBalanced and not matrixFreeAnalytic:
        raise ValueError('Balanced inner solve requires the analytic action')
    if modelStep and not matrixFreeAnalytic:
        raise ValueError('Model step requires the analytic matrix-free action')
    if signedModelStep and not modelStep:
        raise ValueError('Signed model step requires model-step mode')
    if meritSubspace and not (matrixFreeAnalytic and modelStep):
        raise ValueError('Merit subspace requires analytic model-step mode')
    if krylovMerit and (not matrixFreeAnalytic or not modelStep or meritSubspace or not 2<=krylovMerit<=56):
        raise ValueError('Krylov merit needs analytic model-step mode, 2–56 vectors, and no two-axis fit')
    if probeMerit and not matrixFreeAnalytic:
        raise ValueError('Measured merit sweep requires analytic matrix-free action')
    if tailMerit and not krylovMerit:
        raise ValueError('Tail residual enrichment needs a Krylov merit projection')
    if axialTailMerit and not tailMerit:
        raise ValueError('Axial tail enrichment needs residual-tail mode')
    if outletTailMerit and not axialTailMerit:
        raise ValueError('Outlet tail split needs axial-tail mode')
    from dataclasses import replace
    from .turbulence import Laminar
    if not isinstance(s.model,Laminar):raise ValueError("Newton initializer is steady laminar only")
    f=s.fe;n=f.n;d=f.dim;mixed=s.settings.quadraticMixedPressure and hasattr(f,'pressureProlongation')
    P=f.pressureProlongation() if mixed else None
    force=np.zeros((n,d));nut=np.zeros(f.W.shape)
    def pack(u,p):return np.r_[u.T.ravel(),p[f.pressureCornerIds] if mixed else p]
    def unpack(x):
        return x[:d*n].reshape(d,n).T, P@x[d*n:] if mixed else x[d*n:]
    def assemble(x):
        u,p=unpack(x)
        A,b,fixed,values=s._momentum(u,nut,0.,u,state.time,force,assembleOnly=True)
        return A,b,fixed,values,A@x-b
    history=[];start=perf_counter()
    progressPath=os.environ.get('B4_NEWTON_TIMINGS')
    def mark(phase,**details):
        if not progressPath:return
        import json
        msg=json.dumps(dict(phase=phase,seconds=perf_counter()-start,**details))
        print('NATIVE_TIMING',msg,flush=True)
        with open(progressPath,'a') as timing:timing.write(msg+'\n')
    mark('initial-assembly-start')
    x=pack(state.velocity,state.pressure/s.liquid.density)
    A,b,fixed,values,res=assemble(x);x[fixed]=values
    del A
    mark('initial-assembly-finish')
    A,b,fixed,values,res=assemble(x)
    mark('initial-fixed-assembly-finish')
    free=np.ones(len(x),bool);free[fixed]=False
    # A fixed initial row scale for line-search merit; original residual
    # and final strict Oseen gate are separately retained.
    scale=1/np.maximum(np.asarray(abs(A[free][:,free]).max(axis=1).toarray()).ravel(),1e-30)
    ref=max(np.linalg.norm(scale*(b-A@np.where(free,0.,x))[free]),1e-30)
    def merit(r):return float(np.linalg.norm(scale*r[free])/ref)
    def continuityAudit(r,velocity):
        raw=r[d*n:]
        fs=scale[np.flatnonzero(free)>=d*n]
        return dict(rawNorm=float(np.linalg.norm(raw)),rawMax=float(np.max(np.abs(raw))),rawSum=float(np.sum(raw)),
                    fixedMeritScaleRange=[float(fs.min()),float(fs.max())],
                    massImbalanceTolerance=s.settings.conservation.massImbalanceTolerance,
                    strictMassGate=s.massFlux.measure(velocity,s.settings.conservation))
    constrainFlux=outletTailMerit and os.environ.get("B4_NEWTON_CONSTRAIN_FLUX")=="1"
    protectLocal=constrainFlux and os.environ.get('B4_NEWTON_PROTECT_LOCAL')=='1'
    nativeTail=protectLocal and os.environ.get('B4_NEWTON_NATIVE_TAIL')=='1'
    nativeAccept=nativeTail and os.environ.get('B4_NEWTON_NATIVE_ACCEPT')=='1'
    nativeTangent=nativeAccept and os.environ.get('B4_NEWTON_NATIVE_TANGENT')=='1'
    if nativeTangent and velocityRegularization!=0:
        raise ValueError('Exact native fixed-point tangent requires an unshifted factor')
    adaptiveNative=nativeTangent and os.environ.get('B4_NEWTON_ADAPTIVE_NATIVE')=='1'
    splitNative=nativeTangent and os.environ.get('B4_NEWTON_SPLIT_NATIVE')=='1'
    localizedNative=splitNative and os.environ.get('B4_NEWTON_LOCALIZED_NATIVE')=='1'
    fractionalNative=adaptiveNative and os.environ.get('B4_NEWTON_FRACTIONAL_NATIVE')=='1'
    velocityPriority=fractionalNative and os.environ.get('B4_NEWTON_VELOCITY_PRIORITY')=='1'
    nativeFractions=(.125,.25,.375,.5,.625,.75) if velocityPriority else (.25,.5,.75)
    nativeKrylov=velocityPriority and os.environ.get('B4_NEWTON_NATIVE_KRYLOV')=='1'
    convexNative=nativeKrylov and os.environ.get('B4_NEWTON_CONVEX_NATIVE')=='1'
    curvatureNative=convexNative and os.environ.get('B4_NEWTON_CURVATURE_REFIT')=='1'
    replaceDormant=convexNative and os.environ.get('B4_NEWTON_REPLACE_DORMANT')=='1'
    budgetNative=replaceDormant and os.environ.get('B4_NEWTON_BUDGET_NATIVE')=='1'
    recyclePath=os.environ.get('B4_NEWTON_RECYCLE_STATE') if budgetNative else None
    momentumNative=nativeKrylov and os.environ.get('B4_NEWTON_MOMENTUM_NATIVE')=='1'
    fullNative=momentumNative and os.environ.get('B4_NEWTON_FULL_NATIVE')=='1'
    if fullNative:nativeFractions+=(.875,1.)
    solenoidalNative=fullNative and os.environ.get('B4_NEWTON_SOLENOIDAL_NATIVE')=='1'
    reseedNative=solenoidalNative and os.environ.get('B4_NEWTON_RESEED_NATIVE')=='1'
    nativeAdjoint=solenoidalNative and os.environ.get('B4_NEWTON_NATIVE_ADJOINT')=='1'
    residualAdjoint=nativeAdjoint and os.environ.get('B4_NEWTON_RESIDUAL_ADJOINT')=='1'
    pressureAdjoint=residualAdjoint and os.environ.get('B4_NEWTON_PRESSURE_ADJOINT')=='1'
    tailAdjoint=pressureAdjoint and os.environ.get('B4_NEWTON_TAIL_ADJOINT')=='1'
    transverseTailAdjoint=tailAdjoint and os.environ.get('B4_NEWTON_TRANSVERSE_TAIL_ADJOINT')=='1'
    blendNative=pressureAdjoint and os.environ.get('B4_NEWTON_QUADRATIC_BLEND')=='1'
    exactNativeScreen=residualAdjoint and os.environ.get('B4_NEWTON_EXACT_SCREEN')=='1'
    balanceScreen=exactNativeScreen and os.environ.get('B4_NEWTON_BALANCE_SCREEN')=='1'
    componentTail=protectLocal and os.environ.get('B4_NEWTON_COMPONENT_TAIL')=='1'
    trustRefit=protectLocal and os.environ.get('B4_NEWTON_TRUST_REFIT')=='1'
    probePicard=constrainFlux and os.environ.get('B4_NEWTON_PICARD_PROBE')=='1'
    conservation=s.settings.conservation
    def fluxMeasure(v):return s.massFlux.measure(unpack(v)[0],conservation)
    def nativeMapStats(v,delta,defect):
        from .nonlinear import FieldLayout
        u,p=unpack(v)
        um,pm=unpack(v+delta)
        fields={'velocity':u,'pressure':p*s.liquid.density}
        layout=FieldLayout(fields)
        q=layout.pack(fields)
        qm=layout.pack({'velocity':um,'pressure':pm*s.liquid.density})
        return dict(updates=layout.updates(q,qm,layout.scales(q,qm)),
                    linearDefect=defect,mass=fluxMeasure(v+delta))
    originalContinuity=continuityAudit(res,unpack(x)[0]) if outletTailMerit else None
    if not np.isfinite(velocityRegularization) or velocityRegularization < 0:
        raise ValueError("Invalid steady Newton velocity regularization")
    if velocityMassShift and velocityRegularization:
        # Positive diagonal of the consistent velocity mass: a pseudo-time
        # term in the Newton direction only. The trial merit remains steady.
        local=np.einsum('eq,eqa,eqa->ea',f.W,f.shape,f.shape)
        nodal=np.bincount(f.cells.ravel(),weights=local.ravel(),minlength=n)
        massDiagonal=np.tile(nodal,d)
    else:
        massDiagonal=None
    profile=os.environ.get("B4_PROFILE_EXACT_J")
    if profile in ("oseen","assembled"):
        from resource import getrusage, RUSAGE_SELF
        from hashlib import sha256
        from scipy.sparse.linalg import LinearOperator, gmres
        from .pardisoSymbolic import PardisoSymbolic
        outOfCore=os.environ.get("B4_PROFILE_OOC")=="1"
        symbolicOnly=outOfCore and os.environ.get("B4_PROFILE_SYMBOLIC_ONLY")=="1"
        stepProbe=outOfCore and not symbolicOnly and profile=="assembled" and os.environ.get("B4_OOC_SINGLE_STEP")=="1"
        trustCompare=stepProbe and os.environ.get("B4_OOC_TRUST_COMPARISON")=="1"
        class SymbolicDone(Exception):
            pass
        class ProfiledPardiso(PardisoSymbolic):
            def _call(self,phase,matrix,rhs):
                if symbolicOnly and phase==22:
                    raise RuntimeError("Numeric phase is forbidden in symbolic-only profile")
                if phase not in (11,22):
                    return super()._call(phase,matrix,rhs)
                if outOfCore and phase==11:
                    # pypardiso starts with iparm[0]=0 (defaults), which
                    # would overwrite custom settings on PARDISO entry.
                    # Populate MKL defaults first, then select OOC (C index 59).
                    import ctypes as ct
                    init=self.solver.libmkl.pardisoinit
                    init.argtypes=(ct.c_void_p,ct.POINTER(ct.c_int32),ct.POINTER(ct.c_int32))
                    init.restype=None
                    mtype=ct.c_int32(11)
                    init(ct.c_void_p(self.solver.pt.ctypes.data),ct.byref(mtype),
                         self.solver.iparm.ctypes.data_as(ct.POINTER(ct.c_int32)))
                    self.solver.iparm[0]=1
                    self.solver.iparm[59]=2
                    if symbolicOnly or os.environ.get("B4_OOC_NUMERIC_DISK_GUARD")=="1":
                        self.solver.iparm[17]=-1
                if outOfCore and phase==22 and os.environ.get("B4_OOC_NUMERIC_DISK_GUARD")=="1":
                    from pathlib import Path
                    from shutil import disk_usage
                    from pathlib import PurePosixPath
                    available=next(int(v.split()[1])*1024 for v in Path("/proc/meminfo").read_text().splitlines()
                                   if v.startswith("MemAvailable:"))
                    root=Path("/sys/fs/cgroup")
                    for entry in Path("/proc/self/cgroup").read_text().splitlines():
                        if not entry.startswith("0::"): continue
                        leaf=root/PurePosixPath(entry[3:]).as_posix().lstrip("/")
                        for folder in (leaf,*leaf.parents):
                            if not folder.is_relative_to(root):continue
                            cap=folder/"memory.max"; use=folder/"memory.current"
                            if cap.is_file() and use.is_file():
                                value=cap.read_text().strip()
                                if value!="max":available=min(available,int(value)-int(use.read_text()))
                    coreBudget=int(os.environ["MKL_PARDISO_OOC_MAX_CORE_SIZE"])*1024**2
                    ramReserve=1280*1024**2
                    mark("profile-ooc-numeric-ram-check",headroomBytes=available,
                         configuredCoreBytes=coreBudget,reserveBytes=ramReserve)
                    if available<coreBudget+ramReserve:
                        raise ValueError("Insufficient fresh RAM headroom for OOC internal cap and guard")
                    count=int(self.solver.iparm[17])
                    freeBytes=disk_usage(Path(os.environ["MKL_PARDISO_OOC_FILE_NAME"]).parent).free
                    if count<=0 or self.solver.iparm[59]!=2:
                        raise ValueError("No valid forced-OOC factor count before phase 22")
                    estimate=max(16*count,int(1.5*2784436224*count/302998540))
                    mark("profile-ooc-numeric-disk-check",factorNonzeros=count,freeBytes=freeBytes,
                         estimatedScratchBytes=estimate,reserveBytes=2*1024**3)
                    if freeBytes<estimate+2*1024**3:
                        raise ValueError("Insufficient fresh disk margin for exact OOC phase 22")
                t=perf_counter()
                mark("profile-factor-start",kind=profile,phaseNumber=phase,
                     nnz=matrix.nnz,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
                result=super()._call(phase,matrix,rhs)
                if outOfCore:
                    a=self.solver.iparm
                    if a[59]!=2:
                        raise ValueError("PARDISO did not retain forced OOC mode")
                    mark("profile-ooc-settings",phaseNumber=phase,mode=int(a[59]),
                         peakSymbolicKiB=int(a[14]),permanentSymbolicKiB=int(a[15]),
                         inCoreNumericKiB=int(a[16]),minOocNumericKiB=int(a[62]),
                         factorNonzeros=int(a[17]))
                mark("profile-factor-finish",kind=profile,phaseNumber=phase,
                     elapsed=perf_counter()-t,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
                if symbolicOnly and phase==11:
                    mark("profile-symbolic-only-complete",peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
                    raise SymbolicDone()
                return result
        u,p=unpack(x)
        rhs=-res[free]
        base=A[free][:,free].tocsr()
        A=None
        def jv(v):
            full=np.zeros(len(x))
            full[free]=v
            extra=mixedExtraJacobianAction(s,u,full[:d*n].reshape(d,n).T)
            return base@v+np.r_[extra.T.ravel(),np.zeros(len(x)-d*n)][free]
        rhsNorm=max(np.linalg.norm(scale*rhs),1e-300)
        shift=np.zeros(len(rhs))
        if trustCompare and velocityRegularization:
            if not velocityMassShift or massDiagonal is None:
                raise ValueError("Trust comparison requires physical lumped velocity mass")
            shift=np.r_[velocityRegularization*massDiagonal,np.zeros(len(x)-d*n)][free]
        fingerprint=sha256()
        for array in (base.data,base.indices,base.indptr,rhs,scale):
            fingerprint.update(memoryview(np.ascontiguousarray(array)))
        mark("profile-baseline",kind=profile,nodes=n,dofs=len(rhs),fingerprint=fingerprint.hexdigest(),
             scaledRhsNorm=rhsNorm,nnz=base.nnz,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
        pairedMode=os.environ.get("B4_PROFILE_NATIVE_METRIC")
        if pairedMode in ("oseen","exact"):
            if not outOfCore or symbolicOnly or not mixed or massDiagonal is None or velocityRegularization!=150.:
                raise ValueError("Paired native pilot expects mixed Q2, forced OOC and 150 s^-1 lumped mass")
            startPair=perf_counter()
            rows=np.flatnonzero(free)
            cr=rows>=d*n
            def lift(z):
                v=np.zeros_like(x)
                v[free]=z
                return v
            def normalSpan(fac,grads):
                columns=[]
                for grad in grads:
                    pg=_projectContinuityAdjoint(fac,grad,cr)
                    q=-_projectContinuityDirection(fac,fac.solve(fac.solveTranspose(pg)),cr)
                    length=float(np.linalg.norm(q))
                    if not np.isfinite(length) or length<=0. or grad@q>=0.:
                        raise ValueError("Non-descent normal-metric direction")
                    columns.append(q/length)
                return np.column_stack(columns)
            mark("metric-factor-start",kind="original-oseen")
            origin=PardisoSymbolic()
            try:
                origin.factor(base,4)
                g0=origin.solve(rhs)
                err0=float(np.linalg.norm(base@g0-rhs)/max(np.linalg.norm(rhs),1e-300))
                incumbent=nativeMapStats(x,lift(g0),err0)
                if not incumbent["mass"]["passed"] or not np.isfinite(err0) or err0>s.settings.linearTolerance:
                    raise ValueError("Original native baseline fails strict checks")
                W=unpack(x+lift(g0))[0]
                raw=lift(g0)
                targets=[np.r_[raw[:d*n],np.zeros(len(x)-d*n)][free],
                         np.r_[np.zeros(d*n),P.T@(P@raw[d*n:])][free]]
                gradients=[]
                for v in targets:
                    dual=origin.solveTranspose(v)
                    tr=float(np.linalg.norm(base.T@dual-v)/max(np.linalg.norm(v),1e-300))
                    if not np.isfinite(tr) or tr>s.settings.linearTolerance:
                        raise ValueError("Original native transpose strict residual failed")
                    ad=_transportDerivativeAdjoint(s,u,W,unpack(lift(dual))[0])
                    gradients.append(-v-np.r_[ad.T.ravel(),np.zeros(len(x)-d*n)][free])
                meritDual=scale*scale*res[free]
                ad=_transportDerivativeAdjoint(s,u,u,unpack(lift(meritDual))[0])
                gradients.append(base.T@meritDual+np.r_[ad.T.ravel(),np.zeros(len(x)-d*n)][free])
                span=normalSpan(origin,gradients) if pairedMode=="oseen" else None
            finally:
                origin.close()
            mark("metric-factor-release",kind="original-oseen",**incumbent)
            if pairedMode=="exact":
                exact=ProfiledPardiso()
                J=base+extraJacobian(s,u,p,force,state.time)[free][:,free]
                md=np.r_[150.*massDiagonal,np.zeros(len(x)-d*n)][free]
                J.setdiag(J.diagonal()+md)
                try:
                    exact.factor(J,4)
                    q=rhs/max(np.linalg.norm(rhs),1e-300)
                    dres=float(np.linalg.norm(J@exact.solve(q)-q))
                    tres=float(np.linalg.norm(J.T@exact.solveTranspose(q)-q))
                    if not np.isfinite(dres+tres) or max(dres,tres)>s.settings.linearTolerance:
                        raise ValueError("Exact shifted forward or transpose strict residual failed")
                    span=normalSpan(exact,gradients)
                    mark("metric-exact-check",forwardResidual=dres,transposeResidual=tres)
                finally:
                    exact.close()
                del J
                from pathlib import Path
                scratch=Path(os.environ["MKL_PARDISO_OOC_FILE_NAME"]).parent
                if any(f.is_file() and f.stat().st_blocks for f in scratch.iterdir()):
                    raise ValueError("Exact factor scratch remains after release")
                mark("metric-factor-release",kind="exact-shifted-ooc")
            continuityAction=float(np.max(np.abs((base@span)[cr,:])))
            del base
            limits=incumbent["updates"]
            err=merit(res);local=float(np.linalg.norm(res[d*n:]))
            directions=[np.eye(3)[i] for i in range(3)]+[
                np.array([a,b,c],float) for a in (-1,1) for b in (-1,1) for c in (-1,0,1)]
            predicted=[]
            budget=.1*float(np.linalg.norm(g0))
            for coeff in directions:
                q=span@coeff
                length=float(np.linalg.norm(q))
                if length<=1e-20:continue
                q=q*(budget/length)
                slopes=[float(grad@q) for grad in gradients]
                if all(v<0. for v in slopes):
                    for fraction in (1.,.25):
                        predicted.append((fraction*slopes[0],fraction,coeff,q))
            measured=[]
            screens=[]
            for _,fraction,coeff,q in sorted(predicted,key=lambda item:item[0])[:6]:
                if wallLimit and perf_counter()-start>=wallLimit-200.:break
                v=x+fraction*lift(q)
                v[fixed]=values
                At,_,_,_,r=assemble(v)
                del At
                actual=merit(r)
                localTrial=float(np.linalg.norm(r[d*n:]))
                mass=fluxMeasure(v)
                passing=_exactOocScreen(err,local,actual,localTrial,fraction,mass["passed"])
                record=dict(fraction=fraction,coefficients=coeff.tolist(),merit=actual,
                            local=localTrial,mass=mass,eligible=passing)
                screens.append(record)
                mark("metric-physical-screen",**record)
                if passing:measured.append((v,record))
            checked=[]
            accepted=[]
            for v,record in measured[:2]:
                if wallLimit and perf_counter()-start>=wallLimit-120.:break
                At,_,_,_,r=assemble(v)
                K=At[free][:,free].tocsr()
                del At
                fac=PardisoSymbolic()
                try:
                    fac.factor(K,4)
                    z=fac.solve(-r[free])
                    defect=float(np.linalg.norm(K@z+r[free])/max(np.linalg.norm(r[free]),1e-300))
                    candidate=nativeMapStats(v,lift(z),defect)
                finally:
                    fac.close()
                del K
                ok=_exactOocNativeGate(candidate,limits,s.settings.linearTolerance)
                result=dict(accepted=ok,physical=record,native=candidate)
                checked.append(result)
                if ok:accepted.append(result)
                mark("metric-native-result",**result)
            chosen=min(accepted,key=lambda a:a["native"]["updates"]["velocity"]) if accepted else None
            report=dict(kind=pairedMode,incumbent=incumbent,continuityAction=continuityAction,
                        predictedCandidates=len(predicted),physicalProbes=len(screens),nativeChecks=len(checked),
                        chosen=chosen,elapsed=perf_counter()-startPair,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
            mark("profile-native-metric-result",**report)
            return replace(state,velocity=u,pressure=p*s.liquid.density),dict(
                newtonHistory=[report],newtonScaledResidual=err,profileOnly=True)
        expected=os.environ.get("B4_PROFILE_EXPECTED_HASH")
        if expected and expected!=fingerprint.hexdigest():
            raise ValueError("Frozen matrix/RHS fingerprint differs from incumbent profile")
        factor=ProfiledPardiso()
        t=perf_counter()
        try:
            if profile=="oseen":
                factor.factor(base,4)
                op=LinearOperator(base.shape,matvec=lambda y:scale*jv(factor.solve(y/scale)),dtype=float)
                y,info=gmres(op,scale*rhs,restart=14,maxiter=1,rtol=s.settings.linearTolerance,atol=0.)
                delta=factor.solve(y/scale)
                actionError=None
            else:
                jac=base+extraJacobian(s,u,p,force,state.time)[free][:,free]
                if np.any(shift):jac.setdiag(jac.diagonal()+shift)
                mark("profile-exact-assembled", nnz=jac.nnz,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
                factor.factor(jac,4)
                del jac
                delta=factor.solve(rhs)
                packed=(factor.matrix@(delta/factor.cols))/factor.rows
                actionError=float(np.linalg.norm(scale*(packed-jv(delta)-shift*delta))/rhsNorm)
                if actionError>1e-9 or not np.isfinite(actionError):
                    raise ValueError("Exact assembled and matrix-free derivative disagree")
                info=0
            originalLinear=jv(delta)
            ratio=float(np.linalg.norm(scale*(originalLinear-rhs))/rhsNorm)
            shiftedRatio=float(np.linalg.norm(scale*(originalLinear+shift*delta-rhs))/rhsNorm)
            fullCorrection=np.zeros_like(x)
            fullCorrection[free]=delta
            result=dict(kind=profile,relativeOriginalScaledResidual=ratio,relativeShiftedScaledResidual=shiftedRatio,
                        directionShift=velocityRegularization if trustCompare else 0.,
                        velocityDirectionL2=float(np.linalg.norm(fullCorrection[:d*n])),
                        actionRelativeDifference=actionError,solverInfo=int(info),
                        elapsed=perf_counter()-t,peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
            if outOfCore and (not np.isfinite(shiftedRatio) or shiftedRatio>s.settings.linearTolerance):
                raise ValueError("OOC factor failed original scaled linear gate")
            mark("profile-result",**result)
        except SymbolicDone:
            result=dict(kind=profile,symbolicOnly=True,elapsed=perf_counter()-t,
                        peakKiB=getrusage(RUSAGE_SELF).ru_maxrss)
        except Exception as exc:
            mark("profile-error",errorType=type(exc).__name__,error=str(exc))
            raise
        finally:
            factor.close()
        if stepProbe:
            from pathlib import Path
            scratch=Path(os.environ["MKL_PARDISO_OOC_FILE_NAME"]).parent
            if any(path.is_file() and path.stat().st_blocks for path in scratch.iterdir()):
                raise RuntimeError("Exact factor scratch remains after release; refusing native factor")
            mark("exact-ooc-factor-released")
            # A hash-verified exact incumbent checkpoint may carry its
            # already measured original strict native map to avoid a refactor.
            if trustCompare and os.environ.get("B4_OOC_ARCHIVED_BASELINE")!="1":
                native0=PardisoSymbolic()
                try:
                    native0.factor(base,4)
                    dz=native0.solve(rhs)
                    algebra=(native0.matrix@(dz/native0.cols))/native0.rows-rhs
                    nativeError=float(np.linalg.norm(algebra)/max(np.linalg.norm(rhs),1e-300))
                    nd=np.zeros_like(x)
                    nd[free]=dz
                    originalNative=nativeMapStats(x,nd,nativeError)
                finally:
                    native0.close()
                if (not originalNative["mass"]["passed"] or not np.isfinite(nativeError)
                        or nativeError>s.settings.linearTolerance):
                    raise ValueError("Medium unshifted native baseline failed strict physical checks")
                limits=originalNative["updates"]
                mark("exact-ooc-trust-native-baseline",**originalNative)
            else:
                limits={k:float(os.environ["B4_OOC_BASELINE_"+k.upper()]) for k in ("velocity","pressure")}
            if not all(np.isfinite(v) and v>0. for v in limits.values()):
                raise ValueError("Invalid verified incumbent native map updates")
            mark("exact-ooc-step-baseline",nativeUpdates=limits,merit=merit(res),
                 archived=os.environ.get("B4_OOC_ARCHIVED_BASELINE")=="1",
                 local=float(np.linalg.norm(res[d*n:])))
            del base
            merit0=merit(res)
            local0=float(np.linalg.norm(res[d*n:]))
            direction=np.zeros_like(x)
            direction[free]=delta
            trials=[]
            best=None
            for fraction in (1.,.5,.25,.125,.0625,.03125):
                if wallLimit and perf_counter()-start>=wallLimit-220.:break
                v=x+fraction*direction
                v[fixed]=values
                Bt,_,_,_,r=assemble(v)
                del Bt
                m=merit(r)
                local=float(np.linalg.norm(r[d*n:]))
                mass=fluxMeasure(v)
                possible=_exactOocScreen(merit0,local0,m,local,fraction,mass["passed"])
                trial=dict(fraction=fraction,merit=m,local=local,candidateMass=mass,eligible=possible)
                if trustCompare:
                    trial["nonlinearRemainderRatio"]=float(np.linalg.norm(scale*(r[free]-res[free]-fraction*originalLinear))/rhsNorm)
                trials.append(trial)
                mark("exact-ooc-step-screen",**trial)
                if possible and (best is None or m<best[0]):
                    best=(m,v,trial)
            result.update(accepted=False,trials=trials,baselineNativeUpdates=limits)
            if best is not None and (not wallLimit or perf_counter()-start<wallLimit-205.):
                m,v,trial=best
                Bt,_,_,_,r=assemble(v)
                nativeMatrix=Bt[free][:,free].tocsr()
                del Bt
                native=PardisoSymbolic()
                try:
                    mark("exact-ooc-native-map-start",fraction=trial["fraction"])
                    native.factor(nativeMatrix,4)
                    del nativeMatrix
                    nativeDelta=native.solve(-r[free])
                    algebra=(native.matrix@(nativeDelta/native.cols))/native.rows+r[free]
                    defect=float(np.linalg.norm(algebra)/max(np.linalg.norm(r[free]),1e-300))
                    fullDelta=np.zeros_like(x)
                    fullDelta[free]=nativeDelta
                    stats=nativeMapStats(v,fullDelta,defect)
                finally:
                    native.close()
                mark("exact-ooc-native-map-finish",**stats)
                result.update(nativeMap=stats,trialFraction=trial["fraction"],trialMerit=m)
                if (_exactOocScreen(merit0,local0,merit(r),float(np.linalg.norm(r[d*n:])),
                                   trial["fraction"],fluxMeasure(v)["passed"])
                        and _exactOocNativeGate(stats,limits,s.settings.linearTolerance)
                        and np.all(np.isfinite(v))):
                    x,res=v,r
                    u,p=unpack(x)
                    result["accepted"]=True
                    if checkpoint:checkpoint(dict(velocity=u,pressure=p*s.liquid.density),1,merit(res))
            result["seedOnly"]=True
            mark("exact-ooc-step-result",accepted=result["accepted"],merit=merit(res),
                 fraction=result.get("trialFraction"),trialNative=result.get("nativeMap"))
        return replace(state,velocity=u,pressure=p*s.liquid.density),dict(
            newtonHistory=[result],newtonScaledResidual=merit(res),profileOnly=not stepProbe)
    referenceRegularization = velocityRegularization
    for k in range(maximumIterations):
        err=merit(res)
        u,p=unpack(x)
        if checkpoint and not constrainFlux:checkpoint(dict(velocity=u,pressure=p*s.liquid.density),k,err)
        if err<1e-9 or (wallLimit and perf_counter()-start>=wallLimit):break
        directionDetails = {}
        linearModel = None
        if probePicard:
            from .pardisoSymbolic import PardisoSymbolic
            factor=PardisoSymbolic()
            pre=A[free][:,free].tocsr()
            A=None
            try:
                factor.factor(pre,4)
                del pre
                delta=np.zeros_like(x)
                delta[free]=factor.solve(-res[free])
                defect=factor.matrix@(delta[free]/factor.cols)+factor.rows*res[free]
                solveResidual=float(np.linalg.norm(defect/factor.rows)/max(np.linalg.norm(res[free]),1e-300))
            finally:
                factor.close()
            lineSearch=[]
            best=None
            initialLocal=float(np.linalg.norm(res[d*n:]))
            for fraction in (1.,.5,.25,.125,.0625):
                trial=x+fraction*delta
                trial[fixed]=values
                Bt,bt,ft,vt,rt=assemble(trial)
                del Bt
                measured=merit(rt)
                mass=fluxMeasure(trial)
                rawLocal=float(np.linalg.norm(rt[d*n:]))
                lineSearch.append(dict(fraction=fraction,actualMerit=measured,strictMassGate=mass,rawLocalContinuityNorm=rawLocal))
                if (solveResidual<=s.settings.linearTolerance and mass['passed']
                    and rawLocal<=initialLocal and measured<err*(1.-1e-4*fraction)
                    and (best is None or measured<best[0])):
                    best=(measured,fraction,trial,rt)
            accepted=best is not None
            if accepted:
                measured,fraction,x,res=best
                uc,pc=unpack(x)
                if checkpoint:checkpoint(dict(velocity=uc,pressure=pc*s.liquid.density),k+1,measured)
            history.append(dict(iteration=k+1,merit=err,accepted=accepted,
                strictPicardDefectResidual=solveResidual,lineSearch=lineSearch,
                step=best[1] if accepted else None,trialMerit=best[0] if accepted else None))
            break
        if matrixFree:
            from scipy.sparse.linalg import LinearOperator, gmres
            from .pardisoSymbolic import PardisoSymbolic
            baseDiagonal = A.diagonal()[:d*n].copy()
            pre = A[free][:,free].tocsr()
            A = None
            nativeDelta=None
            def measureNativeFactor(nativeFactor):
                delta=nativeFactor.solve(-res[free])
                raw=(nativeFactor.matrix@(delta/nativeFactor.cols))/nativeFactor.rows+res[free]
                nativeError=float(np.linalg.norm(raw)/max(np.linalg.norm(res[free]),1e-300))
                directionDetails['nativeDefectSolveRelativeResidual']=nativeError
                directionDetails['nativeDefectDirectionNorm']=float(np.linalg.norm(delta))
                if not np.isfinite(nativeError) or nativeError>s.settings.linearTolerance:return None
                if nativeAccept:
                    packedDelta=np.zeros_like(x)
                    packedDelta[free]=delta
                    directionDetails['baselineNativeMap']=nativeMapStats(x,packedDelta,nativeError)
                return delta
            if nativeTail and not nativeTangent:
                nativeFactor=PardisoSymbolic()
                try:
                    mark('native-baseline-factor-start')
                    nativeFactor.factor(pre,4)
                    nativeDelta=measureNativeFactor(nativeFactor)
                    mark('native-baseline-factor-finish')
                finally:
                    nativeFactor.close()
            diagonal = np.zeros(len(x))
            if velocityRegularization:
                diagonal[:d*n] = velocityRegularization * (massDiagonal if massDiagonal is not None else np.abs(baseDiagonal))
                pre.setdiag(pre.diagonal()+diagonal[free])
            directionDetails['directionShiftMaxDiagonal']=float(np.max(np.abs(diagonal[free])))
            directionDetails['directionShiftNonzeroRows']=int(np.count_nonzero(diagonal[free]))
            factor = PardisoSymbolic()
            try:
                mark('search-factor-start')
                factor.factor(pre,4)
                del pre
                mark('search-factor-finish')
                if nativeTangent:
                    nativeDelta=measureNativeFactor(factor)
                    mark('native-baseline-reused-factor')
                # Left weighting is for the linear direction only; merit still uses scale.
                innerWeight = factor.rows if matrixFreeBalanced else scale
                savedDirections=[];savedImages=[]
                def matvec(y,saveTail=False):
                    direction = np.zeros(len(x))
                    direction[free] = factor.solve(y/innerWeight)
                    if matrixFreeAnalytic:
                        dv=direction[:d*n].reshape(d,n).T
                        extra=np.r_[mixedExtraJacobianAction(s,u,dv).T.ravel(),np.zeros(len(x)-d*n)]
                        shiftedOseen=(factor.matrix@(direction[free]/factor.cols))/factor.rows
                        action=shiftedOseen+extra[free]
                        if saveTail or len(savedDirections)<krylovMerit:
                            norm=np.linalg.norm(direction[free])
                            if norm>0:
                                savedDirections.append(direction[free]/norm)
                                savedImages.append((action-diagonal[free]*direction[free])/norm)
                        return innerWeight*action
                    norm = np.linalg.norm(direction)
                    if not norm:
                        return np.zeros_like(y)
                    eps = np.finfo(float).eps
                    h = (np.cbrt(eps) if matrixFreeCentral else np.sqrt(eps))*max(1.,np.linalg.norm(x))/norm
                    plus = assemble(x+h*direction)[-1]
                    if matrixFreeCentral:
                        minus = assemble(x-h*direction)[-1]
                        derivative = (plus-minus)/(2*h)
                        if 'fdAsymmetry' not in directionDetails:
                            scaled = scale*derivative[free]
                            directionDetails['fdAsymmetry'] = float(np.linalg.norm(
                                scale*((plus+minus-2*res)/(2*h))[free])/max(np.linalg.norm(scaled),1e-300))
                            directionDetails['fdStep'] = float(h)
                    else:
                        derivative = (plus-res)/h
                    return scale*(derivative+diagonal*direction)[free]

                nr = int(free.sum())
                op = LinearOperator((nr,nr),matvec=matvec,dtype=float)
                gmresHistory=[]
                # Use the requested projection budget even when the shifted
                # equations alone would stop early. Exact breakdown still stops.
                forcing=0. if krylovMerit>=24 else .15
                mark('gmres-start')
                y, gmresInfo = gmres(op,-innerWeight*res[free],restart=matrixFreeRestart,maxiter=1,rtol=forcing,atol=0.,
                                     callback=gmresHistory.append,callback_type='pr_norm')
                mark('gmres-finish',vectors=len(gmresHistory))
                directionDetails.update(gmresRestart=matrixFreeRestart,gmresInfo=int(gmresInfo),
                                        gmresRelativeResiduals=[float(v) for v in gmresHistory],centralDifference=matrixFreeCentral,analyticJv=matrixFreeAnalytic)
                directionDetails['balancedInner']=matrixFreeBalanced
                if matrixFreeAnalytic:
                    linearResidual=matvec(y)/innerWeight+res[free]
                    isMomentum=np.flatnonzero(free)<d*n
                    for label,mask in [('momentum',isMomentum),('continuity',~isMomentum)]:
                        lhs=np.linalg.norm(linearResidual[mask])
                        rhs=np.linalg.norm(res[free][mask])
                        directionDetails[label+'LinearResidualNorm']=float(lhs)
                        directionDetails[label+'LinearRhsNorm']=float(rhs)
                    directionDetails['originalScaledRelativeLinearResidual']=float(
                        np.linalg.norm(scale*linearResidual)/max(np.linalg.norm(scale*res[free]),1e-300))
                candidate = x.copy()
                candidate[free] += factor.solve(y/innerWeight)
                if matrixFreeAnalytic:
                    linearModel = linearResidual-res[free]-diagonal[free]*(candidate-x)[free]
                    nativeSplitIndices={}
                    recycleIndex=None
                    if recyclePath and nativeDelta is not None:
                        with np.load(recyclePath,allow_pickle=False) as previous:
                            if previous['points'].shape!=f.mesh.points.shape or not np.allclose(previous['points'],f.mesh.points,rtol=0.,atol=1e-15):
                                raise ValueError('Recycled checkpoint mesh coordinates changed')
                            older=pack(previous['velocity'],previous['pressure']/s.liquid.density)
                        displacement=(x-older)[free]
                        size=float(np.linalg.norm(displacement))
                        if np.isfinite(size) and size>1e-12*max(np.linalg.norm(x[free]),1.):
                            q=displacement/size
                            # The original full defect repeats the first unshifted
                            # Krylov input; exchange it only for a nonparallel chord.
                            nativeNorm=np.linalg.norm(nativeDelta)
                            overlap=abs(float(q@nativeDelta))/max(nativeNorm,1e-300)
                            if overlap<1.-1e-6:
                                rrec=(factor.matrix@(q/factor.cols))/factor.rows
                                before=len(savedDirections)
                                matvec(innerWeight*rrec,saveTail=True)
                                if len(savedDirections)>before:
                                    recycleIndex=before
                                    directionDetails['recycledDirection']=dict(norm=size,nativeOverlap=overlap)
                    if nativeDelta is not None and recycleIndex is None:
                        rhsNative=(factor.matrix@(nativeDelta/factor.cols))/factor.rows
                        oldCount=len(savedDirections)
                        nativeAxisIndex=oldCount
                        matvec(innerWeight*rhsNative,saveTail=True)
                        directionDetails['nativeDefectDirectionAdded']=len(savedDirections)>oldCount
                        # The shifted solve only maps this independent axis
                        # into the already existing exact unshifted Jv path.
                        if len(savedDirections)>oldCount:
                            directionDetails['nativeDefectDirectionRoundTrip']=float(np.linalg.norm(
                                savedDirections[-1]-nativeDelta/np.linalg.norm(nativeDelta)))
                    if nativeKrylov and nativeDelta is not None and np.linalg.norm(nativeDelta)>0.:
                        g=np.zeros_like(x)
                        g[free]=nativeDelta
                        mapVelocity=u+unpack(g)[0]
                        first=nativeDelta/np.linalg.norm(nativeDelta)
                        if momentumNative:
                            velocityRows=np.flatnonzero(free)<d*n
                            forcing=np.where(velocityRows,-scale*res[free],0.)
                            if not np.any(forcing):
                                raise ValueError('Weighted momentum defect is zero')
                            momentumSeed=factor.solve(forcing)
                            # Probe the native velocity block, not the pressure-dominated
                            # state direction from a separate native fixed-point map.
                            momentumSeed[~velocityRows]=0.
                            nms=float(np.linalg.norm(momentumSeed))
                            if not np.isfinite(nms) or nms<=0.:
                                raise ValueError('Weighted momentum seed is not usable')
                            weightedFirst=momentumSeed/nms
                            directionDetails['nativeMomentumSeedOverlap']=abs(float(first@weightedFirst))
                            first=weightedFirst
                        if solenoidalNative:
                            continuityRows=np.flatnonzero(free)>=d*n
                            solenoidalFirst=_projectContinuityDirection(factor,first,continuityRows)
                            firstSize=float(np.linalg.norm(solenoidalFirst))
                            if not np.isfinite(firstSize) or firstSize<=1e-10:
                                raise ValueError('Velocity Arnoldi seed disappeared under continuity projection')
                            first=solenoidalFirst/firstSize
                        basis=[first]
                        added=[]
                        mark('native-krylov-start')
                        if nativeAdjoint:
                            # Gradient of half the squared velocity defect:
                            # g'(x)^T g_v = -g_v - K(u+g)^T A^{-T} g_v.
                            target=np.where(continuityRows,0.,nativeDelta)
                            adjointPacked=np.zeros_like(x)
                            adjointPacked[free]=factor.solveTranspose(target)
                            transposeResidual=(factor.matrix.T@(adjointPacked[free]/factor.rows))/factor.cols-target
                            tError=float(np.linalg.norm(transposeResidual)/max(np.linalg.norm(target),1e-300))
                            if not np.isfinite(tError) or tError>s.settings.linearTolerance:
                                raise ValueError('Native transpose solve did not pass the strict residual gate')
                            action=_transportDerivativeAdjoint(s,u,mapVelocity,unpack(adjointPacked)[0])
                            gradient=-target-np.r_[action.T.ravel(),np.zeros(len(x)-d*n)][free]
                            projected=_projectContinuityAdjoint(factor,gradient,continuityRows)
                            q=-_projectContinuityDirection(factor,projected,continuityRows)
                            dn=float(np.linalg.norm(q))
                            if not np.isfinite(dn) or dn<=1e-12*max(np.linalg.norm(gradient),1e-300):
                                raise ValueError('Native adjoint has no continuity-preserving descent')
                            q/=dn
                            slope=float(gradient@q)
                            if not slope<0.:raise ValueError('Native adjoint slope is not negative')
                            basis=[q]
                            nativeRhs=(factor.matrix@(q/factor.cols))/factor.rows
                            before=len(savedDirections)
                            matvec(innerWeight*nativeRhs,saveTail=True)
                            if len(savedDirections)>before:added.append(before)
                            directionDetails['nativeVelocityAdjoint']=dict(slope=slope,linearResidual=tError)
                        if residualAdjoint:
                            weightedDual=scale*scale*res[free]
                            weightedDual/=max(np.linalg.norm(weightedDual),1e-300)
                            pDual=np.zeros_like(x)
                            pDual[free]=weightedDual
                            ad=_transportDerivativeAdjoint(s,u,u,unpack(pDual)[0])
                            rGrad=(factor.matrix.T@(weightedDual/factor.rows))/factor.cols
                            rGrad+=np.r_[ad.T.ravel(),np.zeros(len(x)-d*n)][free]
                            rProjected=_projectContinuityAdjoint(factor,rGrad,continuityRows)
                            rAxis=-_projectContinuityDirection(factor,rProjected,continuityRows)
                        for j in range(3 if nativeAdjoint else 4):
                            direction=None
                            if tailAdjoint and j==0:
                                rows=np.flatnonzero(free)
                                zmesh=np.asarray(f.mesh.points)[:,-1]
                                down=(rows<d*n)&(zmesh[rows%n]>.5*(zmesh.min()+zmesh.max()))
                                originalWeighted=scale*res[free]
                                scopes=[down&(rows//n==i) for i in range(d)]
                                norms=[float(np.linalg.norm(originalWeighted[m])) for m in scopes]
                                comp=int(np.argmax(norms))
                                scope=(scopes[0]|scopes[1]) if transverseTailAdjoint and d==3 else scopes[comp]
                                if np.any(originalWeighted[scope]):
                                    dual=np.where(scope,scale*originalWeighted,0.)
                                    dual/=max(np.linalg.norm(dual),1e-300)
                                    pack=np.zeros_like(x)
                                    pack[free]=dual
                                    ad=_transportDerivativeAdjoint(s,u,u,unpack(pack)[0])
                                    tg=(factor.matrix.T@(dual/factor.rows))/factor.cols
                                    tg+=np.r_[ad.T.ravel(),np.zeros(len(x)-d*n)][free]
                                    proj=_projectContinuityAdjoint(factor,tg,continuityRows)
                                    qt=-_projectContinuityDirection(factor,proj,continuityRows)
                                    for _ in range(2):
                                        for ax in basis:qt-=ax*np.dot(ax,qt)
                                    tn=float(np.linalg.norm(qt))
                                    if np.isfinite(tn) and tn>1e-9*max(np.linalg.norm(tg),1e-300):
                                        qt/=tn
                                        ts=float(tg@qt)
                                        if np.isfinite(ts) and ts!=0.:
                                            direction=qt if ts<0. else -qt
                                            directionDetails['tailMeritAdjoint']=dict(
                                                component=('transverse' if transverseTailAdjoint and d==3 else comp),downstreamNorms=norms,slope=-abs(ts),
                                                independentNorm=tn,globalSlope=float(rGrad@direction))
                            if pressureAdjoint and j==1:
                                # Native pressure defect norm is measured on all nodes.
                                # Pull its covector back through the mixed pressure prolongation.
                                target=np.zeros_like(x)
                                target[d*n:]=P.T@(P@g[d*n:]) if mixed else g[d*n:]
                                target=target[free]
                                if np.linalg.norm(target)>0.:
                                    adjointPacked=np.zeros_like(x)
                                    adjointPacked[free]=factor.solveTranspose(target)
                                    defect=(factor.matrix.T@(adjointPacked[free]/factor.rows))/factor.cols-target
                                    pe=float(np.linalg.norm(defect)/np.linalg.norm(target))
                                    if not np.isfinite(pe) or pe>s.settings.linearTolerance:
                                        raise ValueError('Pressure transpose solve did not pass the strict residual gate')
                                    act=_transportDerivativeAdjoint(s,u,mapVelocity,unpack(adjointPacked)[0])
                                    pg=-target-np.r_[act.T.ravel(),np.zeros(len(x)-d*n)][free]
                                    projected=_projectContinuityAdjoint(factor,pg,continuityRows)
                                    qp=-_projectContinuityDirection(factor,projected,continuityRows)
                                    for _ in range(2):
                                        for ax in basis:qp-=ax*np.dot(ax,qp)
                                    ln=float(np.linalg.norm(qp))
                                    if np.isfinite(ln) and ln>1e-9*max(np.linalg.norm(pg),1e-300):
                                        qp/=ln
                                        ps=float(pg@qp)
                                        if np.isfinite(ps) and ps!=0.:
                                            direction=qp if ps<0. else -qp
                                            directionDetails['nativePressureAdjoint']=dict(
                                                slope=-abs(ps),linearResidual=pe,independentNorm=ln,
                                                velocitySlope=float(gradient@direction))
                            if residualAdjoint and j==2:
                                qRes=rAxis.copy()
                                for _ in range(2):
                                    for oldAxis in basis:qRes-=oldAxis*np.dot(oldAxis,qRes)
                                lr=float(np.linalg.norm(qRes))
                                if np.isfinite(lr) and lr>1e-9*max(np.linalg.norm(rAxis),1e-300):
                                    qRes/=lr
                                    slope=float(rGrad@qRes)
                                    if np.isfinite(slope) and slope!=0.:
                                        direction=qRes if slope<0. else -qRes
                                        directionDetails['originalMeritAdjoint']=dict(
                                            slope=-abs(slope),independentNorm=lr,
                                            velocitySlope=float(gradient@direction))
                            if reseedNative and j==2:
                                rows=np.flatnonzero(free)
                                bestSeed=0.
                                for comp in range(d):
                                    masked=np.where((rows//n)==comp,nativeDelta,0.)
                                    q=_projectContinuityDirection(factor,masked,continuityRows)
                                    for _ in range(2):
                                        for oldAxis in basis:q-=oldAxis*np.dot(oldAxis,q)
                                    width=float(np.linalg.norm(q))
                                    if width>bestSeed and width>1e-7*max(np.linalg.norm(masked),1e-300):
                                        bestSeed=width
                                        direction=q
                                        directionDetails['nativeRestartComponent']=comp
                                        directionDetails['nativeRestartIndependentNorm']=width
                            if direction is None:
                                axis=np.zeros_like(x)
                                axis[free]=basis[-1]
                                v=unpack(axis)[0]
                                av=mixedExtraJacobianAction(s,u,v,actedOn=mapVelocity)
                                reduced=np.r_[av.T.ravel(),np.zeros(len(x)-d*n)][free]
                                # Native fixed-point derivative, directly in state coordinates.
                                # This is -d - A^{-1}[A'(d)(u+g)]; no second factor is live.
                                direction=-basis[-1]-factor.solve(reduced)
                                if solenoidalNative:
                                    direction=_projectContinuityDirection(factor,direction,continuityRows)
                            originalLength=np.linalg.norm(direction)
                            for _ in range(2):
                                for q in basis:direction-=q*np.dot(q,direction)
                            length=np.linalg.norm(direction)
                            if length<=1e-9*max(originalLength,1e-300):break
                            direction/=length
                            basis.append(direction)
                            nativeRhs=(factor.matrix@(direction/factor.cols))/factor.rows
                            before=len(savedDirections)
                            matvec(innerWeight*nativeRhs,saveTail=True)
                            if len(savedDirections)>before:added.append(before)
                        directionDetails['nativeDerivativeKrylovColumns']=len(added)
                        if reseedNative:
                            rr0=scale*res[free]
                            rrNorm=max(np.linalg.norm(rr0),1e-300)
                            directionDetails['nativeArnoldiOriginalCosines']=[
                                float(rr0@(scale*savedImages[idx])/max(rrNorm*np.linalg.norm(scale*savedImages[idx]),1e-300))
                                for idx in added]
                        if solenoidalNative:
                            directionDetails['nativeSolenoidalAxisContinuityNorms']=[
                                float(np.linalg.norm(((factor.matrix@(q/factor.cols))/factor.rows)[continuityRows]))
                                for q in basis]
                        mark('native-krylov-finish',columns=len(added))
                    else:
                        added=[]
                    if splitNative and nativeDelta is not None:
                        rows=np.flatnonzero(free)
                        nativeMasks=[('pressure',rows>=d*n)]
                        if not replaceDormant:nativeMasks.insert(0,('transverse',rows<(d-1)*n))
                        if localizedNative:
                            zmesh=np.asarray(f.mesh.points)[:,-1]
                            axial=((d-1)*n<=rows)&(rows<d*n)
                            downstream=axial&(zmesh[rows%n]>.5*(zmesh.min()+zmesh.max()))
                            # Only split when a nonzero upstream axial remainder
                            # makes the localized axis independent of the existing split.
                            if not replaceDormant and np.any(nativeDelta[downstream]) and np.any(nativeDelta[axial&~downstream]):
                                nativeMasks.append(('axialDownstream',downstream))
                            directionDetails['nativeAxialDownstreamShare']=float(np.linalg.norm(nativeDelta[downstream])/
                                max(np.linalg.norm(nativeDelta[axial]),1e-300))
                        for name,mask in nativeMasks:
                            axis=np.where(mask,nativeDelta,0.)
                            if not np.any(axis):continue
                            rhsAxis=(factor.matrix@(axis/factor.cols))/factor.rows
                            index=len(savedDirections)
                            matvec(innerWeight*rhsAxis,saveTail=True)
                            if len(savedDirections)>index:nativeSplitIndices[name]=index
                        directionDetails['nativeSplitAxes']=list(nativeSplitIndices)
                    if tailMerit:
                        rr=res[free]
                        originalRows=np.flatnonzero(free)
                        xyz=np.asarray(f.mesh.points)
                        z=np.r_[np.tile(xyz[:,2],d),xyz[f.pressureCornerIds,2]][free]
                        zz=(z-z.min())/max(z.max()-z.min(),1e-30)
                        section=np.minimum((zz*8).astype(int),7)
                        directionDetails['weightedResidualEnergyByAxialOctant']={}
                        directionDetails['weightedResidualTailEnergyShare']={}
                        directionDetails['axialTailAxisRows']={}
                        for name,mask in [('momentum',originalRows<d*n),('continuity',originalRows>=d*n)]:
                            ids=np.flatnonzero(mask)
                            if not ids.size:continue
                            power=(scale[ids]*rr[ids])**2
                            energy=float(power.sum())
                            directionDetails['weightedResidualEnergyByAxialOctant'][name]=np.bincount(
                                section[ids],weights=power,minlength=8).tolist()
                            if energy<=0.:continue
                            nTail=max(1,(ids.size+19)//20)
                            local=np.argpartition(power,-nTail)[-nTail:]
                            directionDetails['weightedResidualTailEnergyShare'][name]=float(power[local].sum()/energy)
                            forcing=np.zeros_like(rr)
                            forcing[ids[local]]=-innerWeight[ids[local]]*rr[ids[local]]
                            if np.any(forcing):
                                matvec(forcing,saveTail=True)
                            if axialTailMerit:
                                # B4 audit: momentum dominates in downstream half;
                                # continuity residual concentrates in inlet octant.
                                cut=section[ids[local]]
                                if name=='momentum' and outletTailMerit:
                                    zones=[('momentumOctants5to7',(cut>=4)&(cut<7)),('momentumOctant8',cut==7)]
                                    if componentTail:
                                        components=np.flatnonzero(free)[ids[local]]//n
                                        zones += [(f'momentumDownstreamComponent{j+1}',
                                                   (cut>=4)&(components==j)) for j in range(d)]
                                        directionDetails['weightedDownstreamTailEnergyByComponent']=np.bincount(
                                            components[cut>=4],weights=power[local[cut>=4]],minlength=d).tolist()
                                    if protectLocal:
                                        zones += [(f'momentumOctant{j+1}',cut==j) for j in range(4,7)]
                                else:
                                    zones=[(name,cut>=4 if name=='momentum' else cut==0)]
                                for label,zone in zones:
                                    selected=ids[local[zone]]
                                    if selected.size and selected.size<nTail:
                                        regional=np.zeros_like(rr)
                                        regional[selected]=-innerWeight[selected]*rr[selected]
                                        if np.any(regional):
                                            matvec(regional,saveTail=True)
                                            directionDetails['axialTailAxisRows'][label]=int(selected.size)
                    if outletTailMerit:
                        # The constant-pressure test integrates the continuity
                        # defect over the domain. Add a direction aimed at its
                        # signed mean, not at the largest absolute rows.
                        continuityRows=np.flatnonzero(np.flatnonzero(free)>=d*n)
                        if continuityRows.size:
                            meanDefect=float(np.mean(res[free][continuityRows]))
                            if meanDefect:
                                signedFluxForcing=np.zeros_like(rr)
                                signedFluxForcing[continuityRows]=-innerWeight[continuityRows]*meanDefect
                                matvec(signedFluxForcing,saveTail=True)
                                directionDetails['signedContinuityAxisRows']=int(continuityRows.size)
                                directionDetails['signedContinuityAxisRawMean']=meanDefect
                    if krylovMerit and len(savedDirections)>=2:
                        r0=scale*res[free]
                        images=np.column_stack(savedImages)
                        columns=scale[:,None]*images
                        coeff,_,rank,_=np.linalg.lstsq(columns,-r0,rcond=1e-10)
                        if constrainFlux:
                            row=[]
                            directionVector=np.zeros_like(x)
                            for axis in savedDirections:
                                directionVector[free]=axis
                                row.append(fluxMeasure(directionVector)['netVolumeFlux'])
                            row=np.array(row)
                            size=float(np.linalg.norm(row))
                            if not size or not np.isfinite(size):
                                raise ValueError("No feasible net-flux direction")
                            _,_,vh=np.linalg.svd((row/size)[None,:],full_matrices=True)
                            particular=-(fluxMeasure(x)['netVolumeFlux']/size)*(row/size)
                            Z=vh[1:].T
                            lhs=columns@Z
                            rhs=-r0-columns@particular
                            if nativeTangent:
                                if nativeDelta is None:
                                    raise ValueError('Strict native defect unavailable for tangent fit')
                                nativePacked=np.zeros_like(x)
                                nativePacked[free]=nativeDelta
                                gVelocity,gPressure=unpack(nativePacked)
                                def nativeMetric(perturb):
                                    gu,gp=unpack(perturb)
                                    return np.r_[gu.ravel()/max(np.linalg.norm(gVelocity),1e-300),
                                                 gp/max(np.linalg.norm(gPressure),1e-300)]
                                defectMetric=nativeMetric(nativePacked)
                                tangentImages=[]
                                mark('tangent-start',columns=len(savedDirections))
                                for axis,image in zip(savedDirections,savedImages):
                                    if wallLimit and perf_counter()-start>=wallLimit:raise ValueError('Tangent column budget reached')
                                    perturb=np.zeros_like(x)
                                    perturb[free]=axis
                                    dVelocity=unpack(perturb)[0]
                                    ag=mixedExtraJacobianAction(s,u,dVelocity,actedOn=gVelocity)
                                    agFull=np.r_[ag.T.ravel(),np.zeros(len(x)-d*n)]
                                    imageFull=np.zeros_like(x)
                                    imageFull[free]=factor.solve(-image-agFull[free])
                                    tangentImages.append(nativeMetric(imageFull))
                                    if len(tangentImages)%4==0:mark('tangent-progress',columns=len(tangentImages))
                                mark('tangent-finish',columns=len(tangentImages))
                                tangentColumns=np.column_stack(tangentImages)
                                del tangentImages
                                tangentLhs=tangentColumns@Z
                                tangentBase=defectMetric+tangentColumns@particular
                                if velocityPriority:
                                    nativeFitLhs=tangentLhs.copy()
                                    nativeFitBase=tangentBase.copy()
                                    nativeFitLhs[d*n:]*=.4
                                    nativeFitBase[d*n:]*=.4
                                    directionDetails['nativeFitPressureWeight']=.4
                                else:
                                    nativeFitLhs,nativeFitBase=tangentLhs,tangentBase
                                nativeWeightScale=float(os.environ.get('B4_NEWTON_NATIVE_WEIGHT_SCALE','1'))
                                if not np.isfinite(nativeWeightScale) or nativeWeightScale<=0.:
                                    raise ValueError('Native tangent weight scale must be finite and positive')
                                tangentWeight=nativeWeightScale*np.linalg.norm(r0)/max(np.linalg.norm(defectMetric),1e-300)
                                directionDetails['nativeTangentWeightScale']=nativeWeightScale
                                directionDetails['nativeTangentColumns']=len(savedDirections)
                                directionDetails['nativeTangentWeight']=float(tangentWeight)
                            if protectLocal:
                                mask=np.flatnonzero(free)>=d*n
                                c=res[free][mask]
                                # Balance raw continuity and original merit for
                                # direction selection only; acceptance still
                                # requires decreased measured original merit.
                                g=np.linalg.norm(r0)/max(np.linalg.norm(c),1e-300)
                                C=images[mask,:]
                                CL=C@Z
                                cr=c+C@particular
                                best=None
                                if trustRefit or adaptiveNative:
                                    directionBasis=np.column_stack(savedDirections)
                                    DZ=directionBasis@Z
                                    dp=directionBasis@particular
                                    radius=.5*float(np.linalg.norm((candidate-x)[free]))
                                    radius=float(os.environ.get('B4_NEWTON_TRUST_RADIUS',radius))
                                    if not np.isfinite(radius) or radius<=0:
                                        raise ValueError('Projected trust radius must be positive and finite')
                                    directionDetails['projectedTrustRadius']=radius
                                directionDetails['localTradeoffCandidates']=[]
                                nativeScales=(.5,.65,.85,1.,1.5,2.) if fractionalNative else ((.5,1.,1.5,2.) if adaptiveNative else (1.,))
                                for weight,nativeScale in (() if convexNative else ((w,m) for w in (0.,.03,.3,1.) for m in nativeScales)):
                                    mark('projection-fit-start',weight=weight,nativeScale=nativeScale)
                                    gw=g*weight
                                    a=np.vstack((lhs,gw*CL)) if gw else lhs
                                    bfit=np.r_[rhs,-gw*cr] if gw else rhs
                                    if nativeTangent:
                                        a=np.vstack((a,nativeScale*tangentWeight*nativeFitLhs))
                                        bfit=np.r_[bfit,-nativeScale*tangentWeight*nativeFitBase]
                                    if trustRefit:
                                        z,rk,lam,stepNorm=_trustRefit(a,bfit,DZ,dp,radius)
                                    else:
                                        z,_,rk,_=np.linalg.lstsq(a,bfit,rcond=1e-10)
                                    del a,bfit
                                    mark('projection-fit-finish',weight=weight)
                                    local=float(np.linalg.norm(cr+CL@z)/max(np.linalg.norm(c),1e-300))
                                    score=float(np.linalg.norm(lhs@z-rhs))
                                    directionDetails['localTradeoffCandidates'].append(dict(weight=weight,
                                        predictedContinuityRatio=local,predictedOriginalNorm=score,
                                        **({'trustPenalty':lam,'projectedStepNorm':stepNorm} if trustRefit else {})))
                                    nativePred=float(np.linalg.norm(tangentBase+tangentLhs@z)) if nativeTangent else score
                                    if nativeTangent:
                                        directionDetails['localTradeoffCandidates'][-1]['predictedNativeDefectNorm']=nativePred
                                    ordering=(local>1. or score>=np.linalg.norm(r0), nativePred if local<=1. else local) if nativeTangent else (local>1., score if local<=1. else local)
                                    if adaptiveNative:
                                        cn=float(np.linalg.norm(dp+DZ@z))
                                        limit=float(np.linalg.norm((candidate-x)[free]))
                                        tau=min(1.,limit/max(cn,1e-300))
                                        cv=cr+CL@z-c
                                        rv=lhs@z-rhs-r0
                                        nv=tangentBase+tangentLhs@z-defectMetric
                                        trials=[]
                                        for frac in nativeFractions:
                                            vpred=defectMetric+frac*tau*nv
                                            vv=float(np.linalg.norm(vpred[:d*n]))
                                            pp=float(np.linalg.norm(vpred[d*n:]))
                                            cle=float(np.linalg.norm(c+frac*tau*cv)/max(np.linalg.norm(c),1e-300))
                                            original=float(np.linalg.norm(r0+frac*tau*rv)/max(np.linalg.norm(r0),1e-300))
                                            trials.append((original>=1.-(1e-4*frac if fractionalNative else 0.) or cle>1., vv>=1. or pp>=1.,
                                                           vv if localizedNative else max(vv,pp),original,frac,vv,pp,cle))
                                        trial=min(trials)
                                        fullRatio=float(np.linalg.norm(r0+tau*rv)/max(np.linalg.norm(r0),1e-300))
                                        ordering=trial if fractionalNative else (fullRatio>=1.,)+trial
                                        directionDetails['localTradeoffCandidates'][-1].update(nativeScale=nativeScale,
                                            cappedFullOriginalRatio=fullRatio, predictedBestFraction=trial[4],
                                            predictedNativeVelocityRatio=trial[5],predictedNativePressureRatio=trial[6],
                                            predictedCappedContinuityRatio=trial[7], predictedFractionOriginalRatio=trial[3])
                                    if best is None or ordering<best[0]:
                                        best=(ordering,z,rk,weight,nativeScale)
                                if convexNative:
                                    convexChoices=[]
                                    pressureMargin=float(os.environ.get('B4_NEWTON_CONVEX_PRESSURE_MARGIN','1e-6'))
                                    if not np.isfinite(pressureMargin) or not 0.<pressureMargin<1.:
                                        raise ValueError('Projected native pressure margin must be in (0,1)')
                                    directionDetails['convexPressureMargin']=pressureMargin
                                    rn=max(np.linalg.norm(r0),1e-300)
                                    cn=max(np.linalg.norm(c),1e-300)
                                    limit=max(np.linalg.norm((candidate-x)[free]),1e-300)
                                    fitFractions=(.125,.1875,.25,.375,.5,.75,1.) if curvatureNative else ((.25,.5,.75,1.) if fullNative else (.25,.5,.75))
                                    for frac in fitFractions:
                                        mark('convex-native-fit-start',fraction=frac)
                                        bNative=defectMetric+frac*(tangentBase-defectMetric)
                                        blocks=[(frac*tangentLhs[:d*n],bNative[:d*n]),
                                                (frac*tangentLhs[d*n:],bNative[d*n:]),
                                                (frac*lhs/rn,(r0+frac*(-rhs-r0))/rn),
                                                (frac*CL/cn,(c+frac*(cr-c))/cn),
                                                (DZ/limit,dp/limit)]
                                        # Reserve room for O(alpha^2) nonlinear momentum curvature.
                                        # This changes the fitted direction, not the measured Armijo test.
                                        reserve=.02*frac*frac if curvatureNative else 0.
                                        fit=_convexNativeFit(blocks,[1.-pressureMargin,1.-1e-4*frac-1e-6-reserve,.995,.98])
                                        del blocks
                                        mark('convex-native-fit-finish',fraction=frac,feasible=fit is not None)
                                        if fit is None:continue
                                        zc,norms,iterations=fit
                                        vv,pp,original,cle,cappedNorm=norms
                                        directionDetails['localTradeoffCandidates'].append(dict(fraction=frac,
                                            predictedNativeVelocityRatio=vv,predictedNativePressureRatio=pp,
                                            predictedFractionOriginalRatio=original,predictedCappedContinuityRatio=cle,
                                            projectedStepRatio=cappedNorm,convexIterations=iterations,originalCurvatureReserve=reserve))
                                        ordering=(False,vv>=1.,vv,original,frac,vv,pp,cle)
                                        if blendNative and vv<1.:
                                            convexChoices.append((original,frac,zc))
                                        if best is None or ordering<best[0]:
                                            best=(ordering,zc,Z.shape[1],0.,0.)
                                    if best is None:
                                        raise ValueError('No feasible convex native fit at tested fractions')
                                selectedOrdering,reduced,rank,weight,nativeScale=best
                                if fractionalNative:
                                    directionDetails['fractionalNativeModelEligible']=not any(selectedOrdering[:2])
                                    directionDetails['fractionalNativeSelectedFraction']=selectedOrdering[4]
                                if adaptiveNative:directionDetails['selectedNativeFitScale']=nativeScale
                                directionDetails['rawLocalContinuityWeight']=float(g*weight)
                            else:
                                reduced,_,rank,_=np.linalg.lstsq(lhs,rhs,rcond=1e-10)
                            coeff=particular+Z@reduced
                            rank+=1
                            directionDetails['netFluxConstraintError']=float(row@coeff+fluxMeasure(x)['netVolumeFlux'])
                        directionDetails['krylovMeritVectors']=len(savedDirections)
                        directionDetails['krylovMeritRank']=int(rank)
                        if rank>=2 and np.all(np.isfinite(coeff)):
                            directions=np.column_stack(savedDirections)
                            correction=directions@coeff
                            originalNorm=np.linalg.norm((candidate-x)[free])
                            correctionNorm=np.linalg.norm(correction)
                            if correctionNorm>0 and originalNorm>0:
                                trustFactor=min(1.,originalNorm/correctionNorm)
                                directionDetails['krylovMeritTrustFactor']=float(trustFactor)
                                directionDetails['krylovMeritRawStepNorm']=float(correctionNorm)
                                directionDetails['krylovMeritReferenceStepNorm']=float(originalNorm)
                                if constrainFlux and trustFactor<1 and not fluxMeasure(x+np.bincount(np.flatnonzero(free),weights=trustFactor*correction,minlength=len(x)))['passed']:
                                    raise ValueError('Flux constraint infeasible at the current trust cap')
                                coeff*=trustFactor
                                one=scale*linearModel
                                a1=float(np.clip(-(r0@one)/max(one@one,1e-300),-1.,1.))
                                baseNorm=np.linalg.norm(r0)
                                ratio=np.linalg.norm(r0+columns@coeff)/max(baseNorm,1e-300)
                                singleRatio=np.linalg.norm(r0+a1*one)/max(baseNorm,1e-300)
                                directionDetails.update(krylovMeritPredictedRatio=float(ratio),
                                                        krylovMeritSingleRatio=float(singleRatio))
                                if (directionDetails.get('fractionalNativeModelEligible',False) if fractionalNative
                                    else ratio<(1. if constrainFlux else min(1.,singleRatio))):
                                    if exactNativeScreen:nativeScreenDelta=tangentColumns@coeff
                                    blendAlternative=None
                                    if blendNative and convexNative:
                                        distinct=[row for row in convexChoices if row[1]!=selectedOrdering[4]]
                                        if distinct:
                                            alt=min(distinct,key=lambda row:row[0])
                                            ac=particular+Z@alt[2]
                                            an=float(np.linalg.norm(directions@ac))
                                            if np.isfinite(an) and an>0.:
                                                ac*=min(1.,originalNorm/an)
                                                blendAlternative=(alt[1],directions@ac,images@ac,tangentColumns@ac)
                                    candidate[free]=x[free]+directions@coeff
                                    linearModel=images@coeff
                                    directionDetails['krylovMeritSelected']=True
                                    if added:
                                        directionDetails['nativeDerivativeSelectedCoefficients']=[float(coeff[idx]) for idx in added]
                                    if recycleIndex is not None:
                                        directionDetails['recycledDirection']['selectedCoefficient']=float(coeff[recycleIndex])
                                    if nativeSplitIndices:
                                        directionDetails['nativeSplitSelectedCoefficients']={name:float(coeff[idx]) for name,idx in nativeSplitIndices.items()}
                                    if directionDetails.get('nativeDefectDirectionAdded'):
                                        directionDetails['nativeDefectSelectedCoefficient']=float(coeff[nativeAxisIndex])
                    if meritSubspace:
                        # Reuse the same factor for a second direction, the
                        # first preconditioned residual. Fit the original,
                        # unshifted linearized residual in their span.
                        y0=-innerWeight*res[free]
                        d0=factor.solve(y0/innerWeight)
                        j0=matvec(y0)/innerWeight-diagonal[free]*d0
                        columns=scale[:,None]*np.column_stack((linearModel,j0))
                        r0=scale*res[free]
                        coeff,_,rank,_=np.linalg.lstsq(columns,-r0,rcond=1e-10)
                        directionDetails['subspaceRank']=int(rank)
                        if rank==2 and np.all(np.isfinite(coeff)):
                            coeff/=max(1.,np.max(np.abs(coeff)))
                            improvement=np.linalg.norm(r0+columns@coeff)/max(np.linalg.norm(r0),1e-300)
                            directionDetails['subspacePredictedResidualRatio']=float(improvement)
                            one=columns[:,0]
                            oneFraction=float(np.clip(-(r0@one)/max(one@one,1e-300),-1.,1.))
                            oneRatio=np.linalg.norm(r0+oneFraction*one)/max(np.linalg.norm(r0),1e-300)
                            if improvement<min(1.,oneRatio):
                                candidate[free]=x[free]+coeff[0]*(candidate-x)[free]+coeff[1]*d0
                                linearModel=coeff[0]*linearModel+coeff[1]*j0
                                directionDetails['subspaceCoefficients']=[float(c) for c in coeff]
            except (RuntimeError,ValueError) as exc:
                history.append(dict(iteration=k+1,merit=err,error=str(exc)))
                break
            finally:
                factor.close()
        else:
            J=A+extraJacobian(s,u,p,force,state.time)
            if velocityRegularization:
                diagonal = np.zeros(len(x))
                diagonal[:d*n] = velocityRegularization * (massDiagonal if massDiagonal is not None else np.abs(A.diagonal()[:d*n]))
                J += diags(diagonal, format='csr')
            # Solve for new absolute state, not a zero-RHS correction, so warm
            # guesses and BC treatment use the exact existing reducer interface.
            rhs=J@x-res
            try:
                candidate=s.solveLinearSystem(J,rhs,fixed,values,stage='steady Newton',field='momentum')
            except (RuntimeError,ValueError) as exc:
                history.append(dict(iteration=k+1,merit=err,error=str(exc)))
                break
            del J
        step=1.;accepted=False;lineSearch=[]
        if constrainFlux and not directionDetails.get('krylovMeritSelected'):
            history.append(dict(iteration=k+1,merit=err,accepted=False,error='No original-merit descent in flux-constrained projection',**directionDetails));break
        if modelStep and not constrainFlux and linearModel is not None:
            q=scale*linearModel
            denominator=float(q@q)
            optimum=-float((scale*res[free])@q)/denominator if denominator>0 else 0.
            if np.isfinite(optimum) and (optimum>0 or (signedModelStep and optimum<0)):
                step=float(np.clip(optimum,-1.,1.))
            directionDetails['modelOptimumFraction']=float(optimum) if np.isfinite(optimum) else None
            directionDetails['initialTrialFraction']=step
        if probeMerit:
            sign=np.copysign(1.,step)
            fractions=nativeFractions if nativeAccept else sorted({step,sign*.25,sign*.5,sign*.75,sign},key=abs)
            if velocityPriority:
                predictedFraction=directionDetails['fractionalNativeSelectedFraction']
                fractions=sorted(fractions,key=lambda a:(abs(a-predictedFraction),a))[:3]
            best=None
            initialLocal=np.linalg.norm(res[d*n:])
            if exactNativeScreen:
                if blendNative and blendAlternative is not None and (not wallLimit or perf_counter()-start<wallLimit-240.):
                    af,av,aj,at=blendAlternative
                    bf=predictedFraction
                    left=x+bf*(candidate-x)
                    right=x.copy()
                    right[free]+=af*av
                    left[fixed]=right[fixed]=values
                    if fluxMeasure(left)['passed'] and fluxMeasure(right)['passed']:
                        l=scale*assemble(left)[-1][free]
                        h=scale*assemble(.5*(left+right))[-1][free]
                        r=scale*assemble(right)[-1][free]
                        a,b,c=_residualBlendCoefficients(l,h,r)
                        choices=[]
                        for t in np.linspace(0.,1.,17):
                            ff=(1.-t)*bf+t*af
                            model=defectMetric+(1.-t)*bf*nativeScreenDelta+t*af*at
                            vm=float(np.linalg.norm(model[:d*n]))
                            pm=float(np.linalg.norm(model[d*n:]))
                            mm=float(np.linalg.norm(a+t*(b+t*c))/ref)
                            if vm<1. and pm<1. and mm<err*(1.-1e-4*ff):
                                choices.append((vm,mm,t,ff))
                        if choices:
                            vm,mm,t,ff=min(choices)
                            if t>0.:
                                candidate=x+((1.-t)*(left-x)+t*(right-x))/ff
                                linearModel=((1.-t)*bf*linearModel+t*af*aj)/ff
                                nativeScreenDelta=((1.-t)*bf*nativeScreenDelta+t*af*at)/ff
                                predictedFraction=ff
                            directionDetails['quadraticBlend']=dict(weight=float(t),fraction=float(ff),modelMerit=mm)
                            mark('quadratic-blend-selected',**directionDetails['quadraticBlend'])
                        del l,h,r,a,b,c
                    del left,right
                modelCenter=predictedFraction
                eligible=[]
                directionDetails['exactNativeScreen']=[]
                grid=sorted({min(1.,max(.0625,modelCenter+k*.0625)) for k in range(-3,3)})
                for frac in grid:
                    if wallLimit and perf_counter()-start>=wallLimit:break
                    screen=x+frac*(candidate-x)
                    screen[fixed]=values
                    sr=assemble(screen)[-1]
                    measured=merit(sr)
                    mr=fluxMeasure(screen)
                    local=float(np.linalg.norm(sr[d*n:])/max(initialLocal,1e-300))
                    model=defectMetric+frac*nativeScreenDelta
                    vratio=float(np.linalg.norm(model[:d*n]))
                    pratio=float(np.linalg.norm(model[d*n:]))
                    passed=(np.isfinite(measured) and measured<err*(1.-1e-4*frac)
                            and mr['passed'] and local<=1. and vratio<1. and pratio<1.)
                    record=dict(fraction=frac,measuredOriginalMerit=measured,localRatio=local,
                                netMassPassed=mr['passed'],predictedNativeVelocityRatio=vratio,
                                predictedNativePressureRatio=pratio,eligible=bool(passed))
                    directionDetails['exactNativeScreen'].append(record)
                    mark('exact-merit-screen',**record)
                    if passed:eligible.append((vratio,measured,frac))
                ranked=sorted(eligible)
                if balanceScreen and ranked:
                    incumbent=ranked[0]
                    # Reserve room for the next accepted step when the fastest
                    # trial otherwise spends almost all original-merit descent.
                    guarded=[row for row in ranked if 1.-row[0]>=.65*(1.-incumbent[0])]
                    balanced=min(guarded,key=lambda row:(row[1],row[0]))
                    # Credit extra exact original descent only if it repays the modeled
                    # native velocity gain sacrificed, in relative units.
                    if (incumbent[1]-balanced[1])/err>max(.002,balanced[0]-incumbent[0]):
                        ranked.remove(balanced)
                        ranked.insert(0,balanced)
                        directionDetails['originalMeritScreenTradeoff']=dict(
                            velocityFirstFraction=incumbent[2],balancedFraction=balanced[2],
                            predictedVelocityGainRetained=(1.-balanced[0])/(1.-incumbent[0]),
                            additionalMeasuredOriginalGain=(incumbent[1]-balanced[1])/err)
                fractions=[item[2] for item in ranked[:3]]
                if fractions:predictedFraction=fractions[0]
            for fraction in fractions:
                if nativeTangent and wallLimit and perf_counter()-start>=wallLimit:
                    mark('trial-budget-reached');break
                mark('trial-assembly-start',fraction=fraction)
                v=x+fraction*(candidate-x);v[fixed]=values
                Bt,_,_,_,r=assemble(v)
                measured=merit(r)
                pred=float(np.linalg.norm(scale*(res[free]+fraction*linearModel))/ref)
                mProbe=fluxMeasure(v) if constrainFlux else None
                rProbe=float(np.linalg.norm(r[d*n:])/max(initialLocal,1e-300)) if protectLocal else None
                mark('trial-residual',fraction=fraction,merit=measured,localRatio=rProbe,mass=mProbe)
                lineSearch.append(dict(fraction=fraction,actualMerit=measured if np.isfinite(measured) else None,
                                       predictedMerit=pred if np.isfinite(pred) else None,
                                       **({'strictMassGate':mProbe} if constrainFlux else {}),
                                       **({'rawLocalContinuityRatio':rProbe} if protectLocal else {})))
                if (np.isfinite(measured) and measured<err*(1-1e-4*abs(fraction))
                    and (not constrainFlux or mProbe['passed']) and (not protectLocal or rProbe<=1.)):
                    score=measured
                    if nativeAccept:
                        base=directionDetails.get('baselineNativeMap')
                        if base is None:
                            del Bt
                            continue
                        Ft=PardisoSymbolic()
                        mt=Bt[free][:,free].tocsr()
                        del Bt
                        try:
                            mark('trial-native-factor-start',fraction=fraction)
                            Ft.factor(mt,4)
                            del mt
                            dt=np.zeros_like(x)
                            dt[free]=Ft.solve(-r[free])
                            lt=(Ft.matrix@(dt[free]/Ft.cols))/Ft.rows+r[free]
                            strict=float(np.linalg.norm(lt)/max(np.linalg.norm(r[free]),1e-300))
                            trial=nativeMapStats(v,dt,strict)
                        finally:
                            Ft.close()
                        mark('trial-native-factor-finish',fraction=fraction,velocity=trial['updates']['velocity'])
                        lineSearch[-1]['nativeMap']=trial
                        if (not np.isfinite(strict) or strict>s.settings.linearTolerance or not trial['mass']['passed']
                            or not all(trial['updates'][f]<base['updates'][f] for f in ('velocity','pressure'))):
                            continue
                        score=trial['updates']['velocity']
                    if best is None or score<best[0]:
                        best=(score,fraction)
                        if nativeTangent and checkpoint:
                            up,pp=unpack(v)
                            checkpoint(dict(velocity=up,pressure=pp*s.liquid.density),k+1,measured)
                            mark('accepted-candidate-checkpoint',fraction=fraction,merit=measured,nativeVelocity=score)
                    if budgetNative and fraction==predictedFraction:
                        model=next((item for item in directionDetails['exactNativeScreen' if exactNativeScreen else 'localTradeoffCandidates']
                                    if item.get('fraction')==fraction),None)
                        if model is not None:
                            predictedGain=1.-model['predictedNativeVelocityRatio']
                            actualGain=1.-score/base['updates']['velocity']
                            if predictedGain>0. and actualGain>=.75*predictedGain:
                                directionDetails['nativeEarlyStop']=dict(fraction=fraction,predictedGain=predictedGain,
                                    actualGain=actualGain,remainingMapsSkipped=len(fractions)-len(lineSearch))
                                mark('native-early-stop',**directionDetails['nativeEarlyStop'])
                                break
                    if nativeAccept:continue
                del Bt
            e=min(t['actualMerit'] for t in lineSearch if t['actualMerit'] is not None) if any(t['actualMerit'] is not None for t in lineSearch) else np.inf
            if best is not None:
                step=best[1]
                v=x+step*(candidate-x);v[fixed]=values
                B,g,fi,va,r=assemble(v);e=merit(r)
                if (np.isfinite(e) and e<err*(1-1e-4*abs(step))
                    and (not constrainFlux or fluxMeasure(v)['passed'])
                    and (not protectLocal or np.linalg.norm(r[d*n:])<=initialLocal)):
                    x,A,b,fixed,values,res=v,B,g,fi,va,r;accepted=True
                del B
        if not accepted and not (probeMerit and protectLocal):
            for _ in range(12):
                v=x+step*(candidate-x);v[fixed]=values
                B,g,fi,va,r=assemble(v);e=merit(r)
                trialFlux=fluxMeasure(v) if constrainFlux else None
                localRatio=float(np.linalg.norm(r[d*n:])/max(np.linalg.norm(res[d*n:]),1e-300)) if protectLocal else None
                predicted = None if linearModel is None else float(np.linalg.norm(scale*(res[free]+step*linearModel))/ref)
                lineSearch.append(dict(fraction=step,actualMerit=e if np.isfinite(e) else None,
                                       predictedMerit=predicted if predicted is not None and np.isfinite(predicted) else None,
                                       **({'strictMassGate':trialFlux} if constrainFlux else {}),
                                       **({'rawLocalContinuityRatio':localRatio} if protectLocal else {})))
                if np.isfinite(e) and e<err*(1-1e-4*abs(step)) and (not constrainFlux or trialFlux['passed']) and (not protectLocal or localRatio<=1.):
                    x,A,b,fixed,values,res=v,B,g,fi,va,r;accepted=True;break
                del B
                step*=.5
        history.append(dict(iteration=k+1,merit=err,trialMerit=e,step=step,accepted=accepted,
                            velocityRegularization=velocityRegularization,lineSearch=lineSearch,**directionDetails))
        if constrainFlux and accepted:
            uc,pc=unpack(x)
            history[-1]['acceptedContinuityAudit']=continuityAudit(res,uc)
            if checkpoint:checkpoint(dict(velocity=uc,pressure=pc*s.liquid.density),k+1,merit(res))
        if s.progress is not None:s.progress.emit('steady Newton','scaled FE residual',e,k+1,'Newton')
        if matrixFree and not accepted:
            break
        if velocityRegularization:
            if accepted and abs(step) >= .5:
                velocityRegularization = max(referenceRegularization * 1e-6, velocityRegularization * .5)
            elif not accepted or abs(step) < .125:
                velocityRegularization = min(referenceRegularization * 1e4, velocityRegularization * 4.)
        elif not accepted:
            break
    u,p=unpack(x)
    if checkpoint and not constrainFlux:checkpoint(dict(velocity=u,pressure=p*s.liquid.density),len(history),merit(res))
    return replace(state,velocity=u,pressure=p*s.liquid.density),dict(newtonHistory=history,newtonScaledResidual=merit(res),newtonRegularizationKind="mass" if velocityMassShift else "operator-diagonal",
        **({"newtonContinuityAudit":{"initial":originalContinuity,"returned":continuityAudit(res,u),"fixedMeritRef":float(ref)}} if outletTailMerit else {}))
