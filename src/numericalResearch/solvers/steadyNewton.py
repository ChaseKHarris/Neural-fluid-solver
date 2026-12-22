"""Damped Newton initializer for the existing steady laminar FE equations.

Analytic derivative of the skew Galerkin convection, outlet flux, grad-div
coefficient and equal-order SUPG/PSPG terms. The final original fixed-point
and conservation gate is still evaluated by FlowIteration; a Newton root
candidate alone cannot qualify a benchmark.
"""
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

def _velocityShift(A, velocityUnknowns, amount):
    """Row-scaled velocity shift for a Newton direction only; no pressure shift."""
    diagonal=np.zeros(A.shape[0])
    diagonal[:velocityUnknowns]=amount*np.asarray(abs(A[:velocityUnknowns,:velocityUnknowns]).max(axis=1).toarray()).ravel()
    return diags(diagonal,format="csr")

def _scaledCauchyDirection(J, free, scale, residual):
    """Column-normalized steepest descent for the unchanged scaled merit."""
    K=J[free][:,free].multiply(scale[:,None]).tocsr()
    r=scale*residual[free]
    g=K.T@r
    norm2=np.asarray(K.power(2).sum(axis=0)).ravel()
    p=-np.divide(g,norm2,out=np.zeros_like(g),where=norm2>0)
    q=K@p
    denom=float(q@q)
    if denom>0:
        p*=max(0.,-float(r@q)/denom)
    out=np.zeros(J.shape[0]);out[free]=p
    return out,float(np.linalg.norm(g))

def _scaledLeastSquaresDirection(J, free, scale, residual, damping=1.e-3, maxiter=120):
    """Damped least-squares descent in the original fixed scaled merit.

    Column normalization keeps pressure and velocity increments comparable.
    No normal equations are assembled; LSMR uses the exact free-row J and
    its transpose. This is a globalization direction, not a qualified solve.
    """
    from scipy.sparse.linalg import lsmr, LinearOperator
    K=J[free][:,free].multiply(scale[:,None]).tocsr()
    r=scale*residual[free]
    col=np.sqrt(np.asarray(K.power(2).sum(axis=0)).ravel())
    inv=np.divide(1.,col,out=np.zeros_like(col),where=col>0.)
    operator=LinearOperator(K.shape,matvec=lambda z:K@(inv*z),
                            rmatvec=lambda z:inv*(K.T@z),dtype=float)
    z,stop,it,*_=lsmr(operator,-r,damp=damping,atol=1.e-7,btol=1.e-7,maxiter=maxiter)
    p=inv*z
    q=K@p
    slope=float(r@q)
    predicted=float(np.linalg.norm(r+q)/max(np.linalg.norm(r),1.e-30))
    out=np.zeros(J.shape[0]);out[free]=p
    return out,dict(lsmrStop=int(stop),lsmrIterations=int(it),directionalSlope=slope,
                    predictedRelativeResidual=predicted,damping=float(damping))

def steadyNewton(s,state,*,maximumIterations=16,wallLimit=0.,checkpoint=None,
                 shiftedDirections=False, incrementalDirections=False):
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
    x=pack(state.velocity,state.pressure/s.liquid.density)
    A,b,fixed,values,res=assemble(x);x[fixed]=values
    A,b,fixed,values,res=assemble(x)
    free=np.ones(len(x),bool);free[fixed]=False
    # A fixed initial row scale for line-search merit; original residual
    # and final strict Oseen gate are separately retained.
    scale=1/np.maximum(np.asarray(abs(A[free][:,free]).max(axis=1).toarray()).ravel(),1e-30)
    ref=max(np.linalg.norm(scale*(b-A@np.where(free,0.,x))[free]),1e-30)
    def merit(r):return float(np.linalg.norm(scale*r[free])/ref)
    history=[];start=perf_counter();lastShift=0.;cauchyCount=0
    for k in range(maximumIterations):
        err=merit(res)
        u,p=unpack(x)
        if checkpoint:checkpoint(dict(velocity=u,pressure=p*s.liquid.density),k,err)
        if err<1e-9 or (wallLimit and perf_counter()-start>=wallLimit):break
        J=A+extraJacobian(s,u,p,force,state.time)
        # A velocity-diagonal shift regularizes the direction, not the
        # original residual. Only accept a line-searched decrease in the
        # unmodified steady FE equations; pressure/continuity are unshifted.
        shifts=[0.]
        if shiftedDirections:
            shifts=list(dict.fromkeys([max(0.,lastShift*.25),0.,.01,.1,1.,10.]))
        best=None;trials=[]
        for shift in shifts:
            if wallLimit and perf_counter()-start>=wallLimit:break
            D=J+_velocityShift(A,d*n,shift) if shift else J
            rhs=-res if incrementalDirections else D@x-res
            try:
                if incrementalDirections:
                    delta=s.solveLinearSystem(D,rhs,fixed,np.zeros_like(values),stage='steady Newton increment',field='momentum')
                    candidate=x+delta
                else:
                    candidate=s.solveLinearSystem(D,rhs,fixed,values,stage='steady Newton',field='momentum')
                    delta=candidate-x
            except (RuntimeError,ValueError) as exc:
                trials.append(dict(shift=shift,error=str(exc)))
                continue
            step=1.;accepted=False
            defect=None;directionalError=None
            if incrementalDirections:
                # Independent homogeneous correction defect on free rows.
                defect=float(np.linalg.norm(scale*(D@delta+res)[free])/max(np.linalg.norm(scale*res[free]),1e-30))
                if not np.isfinite(defect) or defect>=1e-6:
                    trials.append(dict(shift=shift,error="incremental defect",relativeIncrementDefect=defect))
                    continue
                # Actual full assembled FE directional derivative at the first
                # unshifted attempt, without retaining additional FE matrices.
                if k==0 and shift==0.:
                    h=min(1.e-4,1.e-6*max(np.linalg.norm(x[free]),1.)/max(np.linalg.norm(delta[free]),1.e-30))
                    rp=assemble(x+h*delta)[-1]
                    rm=assemble(x-h*delta)[-1]
                    fd=scale*(rp-rm)[free]/(2*h)
                    jd=scale*(J@delta)[free]
                    directionalError=float(np.linalg.norm(fd-jd)/max(np.linalg.norm(fd),np.linalg.norm(jd),1e-30))
            for _ in range(24 if incrementalDirections else 12):
                v=x+step*(candidate-x);v[fixed]=values
                B,g,fi,va,r=assemble(v);e=merit(r)
                if np.isfinite(e) and e<err*(1-1e-4*step):
                    if best is None or e<best[0]:best=(e,step,shift,v,B,g,fi,va,r)
                    accepted=True;break
                step*=.5
            trials.append(dict(shift=shift,trialMerit=float(e) if np.isfinite(e) else None,
                               step=step,accepted=accepted,relativeIncrementDefect=defect,directionalDerivativeError=directionalError))
            # Prefer a useful decrease, not an arbitrarily short step at a
            # near-singular tangent. A tiny decrease is retained as fallback.
            if accepted and (not shiftedDirections or step>=1./32):break
        if incrementalDirections and (best is None or best[1]<1./32) and (not wallLimit or perf_counter()-start<wallLimit):
            # Near a singular tangent a velocity-only shift need not provide
            # descent. Seek a damped least-squares direction in the same
            # fixed merit, and retain only a true original-FE decrease.
            delta,diagnostic=_scaledLeastSquaresDirection(J,free,scale,res)
            if (diagnostic["lsmrStop"]==7 and diagnostic["predictedRelativeResidual"]>.98
                and (not wallLimit or perf_counter()-start<wallLimit)):
                # The short LSMR solve can terminate before resolving an
                # ill-conditioned pressure/velocity direction. Try a longer
                # and less damped correction, but keep the better prediction.
                larger,more=_scaledLeastSquaresDirection(J,free,scale,res,damping=1.e-4,maxiter=600)
                if more["directionalSlope"]<0. and more["predictedRelativeResidual"]<diagnostic["predictedRelativeResidual"]:
                    more["shortSolvePredictedRelativeResidual"]=diagnostic["predictedRelativeResidual"]
                    delta,diagnostic=larger,more
            step=1.;e=err;accepted=False
            for _ in range(16):
                if wallLimit and perf_counter()-start>=wallLimit:break
                if not np.isfinite(delta).all() or diagnostic["directionalSlope"]>=0.:break
                v=x+step*delta;v[fixed]=values
                B,g,fi,va,r=assemble(v);e=merit(r)
                if np.isfinite(e) and e<err*(1-1e-4*step):
                    if best is None or e<best[0]:
                        best=(e,step,0.,v,B,g,fi,va,r);accepted=True
                    break
                step*=.5
            trials.append(dict(direction="damped scaled least squares",trialMerit=e,step=step,accepted=accepted,**diagnostic))
        if best is None and incrementalDirections and cauchyCount<5:
            # If all shifted Newton directions fail, try a scaled gradient
            # direction. This is not a solved linear system and cannot qualify
            # a candidate; only the unchanged nonlinear merit can accept it.
            delta,gradientNorm=_scaledCauchyDirection(J,free,scale,res)
            step=1.;e=err;accepted=False
            for _ in range(24):
                if not np.isfinite(delta).all() or np.linalg.norm(delta)==0.:break
                v=x+step*delta;v[fixed]=values
                B,g,fi,va,r=assemble(v);e=merit(r)
                if np.isfinite(e) and e<err*(1-1e-4*step):
                    best=(e,step,0.,v,B,g,fi,va,r);accepted=True;cauchyCount+=1
                    break
                step*=.5
            trials.append(dict(direction="scaled Cauchy",gradientNorm=gradientNorm,trialMerit=e,step=step,accepted=accepted))
        elif best is not None:
            cauchyCount=0
        del J
        if best is None:
            history.append(dict(iteration=k+1,merit=err,accepted=False,directionTrials=trials))
            break
        e,step,lastShift,x,A,b,fixed,values,res=best
        history.append(dict(iteration=k+1,merit=err,trialMerit=e,step=step,
                            accepted=True,shift=lastShift,directionTrials=trials))
        if s.progress is not None:s.progress.emit('steady Newton','scaled FE residual',e,k+1,'Newton')
    u,p=unpack(x)
    if checkpoint:checkpoint(dict(velocity=u,pressure=p*s.liquid.density),len(history),merit(res))
    return replace(state,velocity=u,pressure=p*s.liquid.density),dict(newtonHistory=history,newtonScaledResidual=merit(res))


def steadyViscosityContinuation(s,state,*,maximumIterations=20,wallLimit=0.,
                                startFactor=8.,checkpoint=None,stepRatio=1.6,secantPredictor=False,
                                shiftedDirections=False,incrementalDirections=False):
    """Steady initialization by viscosity homotopy, never a physical result.

    Accept intermediate roots only at the exact Newton merit threshold.
    Restore the original liquid even if any trial fails. The caller must
    independently solve and check the original momentum/continuity equations
    and all physical gates; no thermal solve is made here.
    """
    from dataclasses import replace
    if not np.isfinite(startFactor) or startFactor<=1:
        raise ValueError("Viscosity continuation factor must exceed one")
    if not np.isfinite(stepRatio) or stepRatio<=1.005:
        raise ValueError("Viscosity continuation step ratio must exceed 1.005")
    original=s.liquid
    begin=perf_counter()
    accepted=state
    acceptedFactor=None
    previousAccepted=None
    previousFactor=None
    target=float(startFactor)
    history=[]
    try:
        for attempt in range(40):
            remaining=wallLimit-(perf_counter()-begin) if wallLimit else 0.
            if wallLimit and remaining<=0:break
            s.liquid=replace(original,viscosity=original.viscosity*target)
            # Do not reuse a factor across continuation stages.
            if s.linearReducer is not None:s.linearReducer.clear()
            scale=target/(acceptedFactor if acceptedFactor is not None else 1.)
            guess=replace(accepted,pressure=accepted.pressure*scale)
            predictor=False
            # Extrapolate two accepted roots in log(viscosity); pressure is
            # normalized by viscosity before prediction. Limit extrapolation
            # to avoid magnifying very short previous continuation steps.
            if secantPredictor and previousFactor is not None:
                t=np.log(target/acceptedFactor)/np.log(acceptedFactor/previousFactor)
                if 0<t<=1.5:
                    u=accepted.velocity+t*(accepted.velocity-previousAccepted.velocity)
                    pn=accepted.pressure/acceptedFactor
                    pp=previousAccepted.pressure/previousFactor
                    guess=replace(accepted,velocity=u,pressure=target*(pn+t*(pn-pp)))
                    predictor=True
            trial,diag=steadyNewton(s,guess,maximumIterations=maximumIterations,
                                   wallLimit=remaining,shiftedDirections=shiftedDirections,
                                   incrementalDirections=incrementalDirections)
            err=diag['newtonScaledResidual']
            ok=bool(np.isfinite(err) and err<1e-9)
            history.append(dict(viscosityFactor=target,scaledResidual=err,
                                accepted=ok,secantPredictor=predictor,newtonHistory=diag['newtonHistory']))
            print("STEADY_VISCOSITY_INITIALIZER",target,err,ok,flush=True)
            if ok:
                previousAccepted,previousFactor=accepted,acceptedFactor
                accepted=trial
                acceptedFactor=target
                if checkpoint:checkpoint(accepted,target,err)
                if target==1.:break
                target=max(1.,target/stepRatio)
            elif acceptedFactor is None:
                # First trial cannot provide a root. Try more viscous
                # Stokes-like initialization, bounded by the wall budget.
                if target>=32.:break
                target=min(32.,target*2.)
            else:
                # Restore the last accepted root and halve the log interval.
                nextTarget=float(np.sqrt(acceptedFactor*target))
                if acceptedFactor/nextTarget<1.005:break
                target=nextTarget
    finally:
        s.liquid=original
        if s.linearReducer is not None:s.linearReducer.clear()
    # Only a target-factor root has the original physical properties.
    # Otherwise return a scaled initializer, never a qualified field.
    if acceptedFactor is not None and acceptedFactor!=1.:
        accepted=replace(accepted,pressure=accepted.pressure/acceptedFactor)
    return accepted,dict(viscosityContinuation=history,
                         viscosityTargetRoot=bool(acceptedFactor==1.),
                         viscosityLastAcceptedFactor=acceptedFactor)
