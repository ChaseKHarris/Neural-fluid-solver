"""Conservative extremum-detecting nonlinear viscosity for a FE operator.

The original physical FE diffusion, advection and SUPG terms are retained.
At a nodal extremum the detector is one; the added symmetric edge viscosity
cancels all positive off-diagonal coefficients in that row. With uniform
Dirichlet datum, nonnegative FE source and zero free-row sums this is a
discrete minimum principle. The correction has exactly zero row and column
sums. Its strength scales with the assembled FE edge contributions and
is solution-dependent rather than a replacement graph equation. Consistency
and accuracy on the actual nonuniform meshes require independent refinement.
No temperature is clipped.
Nodal positivity does not guarantee quadratic quadrature positivity; the
independent physical acceptance check must still evaluate the latter.
"""
import numpy as np
from scipy.sparse import coo_matrix, triu, diags
from scipy.sparse.linalg import LinearOperator, gmres, splu
from .sparseSystems import ReuseSettings, ReusedLinearSystems



def _detectorJacobian(H, x, i, j, w, hij, hji, exponent, smoothing=0., assembled=False, blend=1.):
    """Matrix-free generalized derivative of the *unfloored* FE residual.

    The absolute values and maximum use a zero subgradient at zero and
    an average at positive ties. Positive smoothing is used only for
    a temporary continuation equation; zero is the exact detector.
    """
    n = len(x)
    def scatter(a):
        return (np.bincount(i, weights=a, minlength=n)
                - np.bincount(j, weights=a, minlength=n))
    def sum_edges(a):
        return (np.bincount(i, weights=a, minlength=n)
                + np.bincount(j, weights=a, minlength=n))
    dx = x[i] - x[j]
    jump = w * dx
    num = scatter(jump)
    mag = np.hypot(jump, w*smoothing) if smoothing else abs(jump)
    den = sum_edges(mag)
    ratio = np.divide(abs(num), den, out=np.ones(n), where=den > 0)
    alpha = (1.-blend)+blend*ratio**exponent
    left, right = alpha[i]*hij, alpha[j]*hji
    d = np.maximum(np.maximum(left, right), 0.)
    wl = ((left > right) & (left > 0)).astype(float)
    wr = ((right > left) & (right > 0)).astype(float)
    ties = (left == right) & (left > 0)
    wl[ties] = wr[ties] = .5
    if smoothing:
        # Smooth max of nonnegative edge coefficients (only on eligible edges).
        hij, hji = np.maximum(hij,0.), np.maximum(hji,0.)
        left, right = alpha[i]*hij, alpha[j]*hji
        width = smoothing*(hij+hji)  # smoothing in K, normalized by 1 K
        rad = np.hypot(left-right,width)
        d = .5*(left+right+rad)
        frac = np.divide(left-right,rad,out=np.zeros_like(rad),where=rad>0)
        wl,wr = .5*(1+frac),.5*(1-frac)
    signJump = np.divide(jump,mag,out=np.zeros_like(jump),where=mag>0)
    if assembled:
        # Edge incidence E: positive at i, negative at j; Q=abs(E).
        # Chain rule of precisely the matrix-free derivative below.
        m=len(i); ids=np.arange(m)
        E=coo_matrix((np.r_[np.ones(m),-np.ones(m)],(np.r_[i,j],np.r_[ids,ids])),shape=(n,m)).tocsr()
        Q=abs(E)
        scale=np.divide(blend*exponent*ratio**(exponent-1),den,out=np.zeros(n),where=den>0)
        Da=diags(scale)@(diags(np.sign(num))@E-diags(ratio)@Q@diags(signJump))@diags(w)@E.T
        L=coo_matrix((np.r_[wl*hij,wr*hji],(np.r_[ids,ids],np.r_[i,j])),shape=(m,n)).tocsr()
        J=(H+E@(diags(d)@E.T+diags(dx)@L@Da)).tocsr()
        J.sum_duplicates();J.eliminate_zeros()
        return J
    def matvec(v):
        # Keep nodal and edge vectors separate, including across sparse backends.
        vector = np.asarray(v, dtype=float).reshape(n)
        linear_product = np.asarray(H.dot(vector)).reshape(n)
        dv = vector[i]-vector[j]
        dj = w*dv
        dn = scatter(dj)
        dd = sum_edges(signJump*dj)
        dr = np.divide(np.sign(num)*dn-ratio*dd, den,
                       out=np.zeros(n), where=den>0)
        da = blend*exponent*ratio**(exponent-1)*dr
        ddiff = wl*hij*da[i]+wr*hji*da[j]
        edge_product = scatter(d*dv+ddiff*dx)
        return linear_product + edge_product
    return matvec


def _scalarCauchyDirection(J, residual):
    """Column-scaled steepest descent on the original residual norm."""
    g=J.T@residual
    norm2=np.asarray(J.power(2).sum(axis=0)).ravel()
    p=-np.divide(g,norm2,out=np.zeros_like(g),where=norm2>0)
    v=J@p;denom=float(v@v)
    return p*(max(0.,-float(residual@v)/denom) if denom>0 else 0.)

def _newtonDetectorCorrection(H, q, fixed, x, edges, corrected,
                              tolerance, linearTolerance, exponent,
                              maximumIterations=60, smoothing=0., directNewton=False, blend=1., globalize=False, checkpoint=None):
    """Residual-decreasing Newton-Krylov recovery, strictly on the final equation.

    The frozen corrected FE matrix preconditions the derivative; neither
    the original equation nor the independent final physical gates change.
    """
    n = len(x)
    free = np.ones(n, bool)
    free[fixed] = False
    scale = max(np.linalg.norm(q[free]), 1e-30)
    A, alpha, d = corrected(x)
    err = float(np.linalg.norm((A@x-q)[free])/scale)
    history = []
    diagnostics = []
    factor = None
    for k in range(maximumIterations):
        if err < tolerance:
            break
        residual = (A@x-q)[free]
        Jv = _detectorJacobian(H,x,*edges,exponent,smoothing,blend=blend)
        def product(z):
            v = np.zeros(n)
            v[free] = z
            return Jv(v)[free]
        J = LinearOperator((free.sum(),free.sum()),matvec=product,dtype=float)
        try:
            if not directNewton:
                if factor is None or k%4 == 0:
                    factor = splu(A[free][:,free].tocsc())
                M = LinearOperator(J.shape,matvec=factor.solve,dtype=float)
            # Inexact Newton direction only: a true relative linear defect
            # below eta gives a descent direction for the residual norm.
            # The nonlinear convergence check remains the exact unfloored
            # residual, and Picard FE solves retain their strict tolerance.
            eta = min(.2, max(1.e-3, np.sqrt(err)))
            if directNewton:
                from .outOfCore import EquilibratedPardiso
                sparseJ=_detectorJacobian(H,x,*edges,exponent,smoothing,assembled=True,blend=blend)[free][:,free]
                print("EXTREMUM_DIRECT_JACOBIAN",sparseJ.shape,sparseJ.nnz,"residual",err,flush=True)
                direct=EquilibratedPardiso(sparseJ,4)
                try:
                    delta=direct.solve(-residual)
                finally:
                    direct.close()
                if not globalize:del sparseJ
                info=0
            else:
                delta, info = gmres(J,-residual,M=M,rtol=.1*eta,
                                    atol=0.,restart=50,maxiter=10)
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            diagnostics.append(dict(iteration=k+1,residual=err,reason=str(exc)))
            break
        linearError = np.linalg.norm(J@delta+residual)/max(np.linalg.norm(residual),1e-30)
        directionOK=np.isfinite(delta).all() and np.isfinite(linearError) and linearError<=eta
        if not directionOK:
            diagnostics.append(dict(iteration=k+1,residual=err,reason="direction defect",
                linearResidual=float(linearError) if np.isfinite(linearError) else None,
                forcing=float(eta),gmresInfo=int(info)))
            if not (globalize and directNewton):break
        # Compare alternate descent directions from the same iterate when
        # the exact Newton direction is rejected or only accepts a tiny step.
        # A tiny accepted step must not suppress a much better globalization
        # direction. Every candidate uses the original stage residual.
        best=None
        def search(vector,record):
            step=1.
            for _ in range(24):
                if not np.isfinite(vector).all() or not np.any(vector):break
                candidate=x.copy()
                candidate[free]+=step*vector
                B,beta,b=corrected(candidate)
                e=float(np.linalg.norm((B@candidate-q)[free])/scale)
                if np.isfinite(e) and e<err*(1.-1.e-4*step):
                    return candidate,B,beta,b,e,dict(iteration=k+1,residual=err,
                        trialResidual=e,step=step,**record)
                step*=.5
            return None
        if directionOK:
            best=search(delta,dict(linearResidual=float(linearError),
                                  forcing=float(eta),gmresInfo=int(info)))
        if globalize and directNewton and (best is None or best[-1]['step']<.0625):
            from .steadyNewton import _scaledLeastSquaresDirection
            freeAll=np.ones(len(residual),dtype=bool)
            g,lsdiag=_scaledLeastSquaresDirection(sparseJ,freeAll,np.ones(len(residual)),residual)
            if lsdiag['predictedRelativeResidual']>.95:
                g,lsdiag=_scaledLeastSquaresDirection(sparseJ,freeAll,np.ones(len(residual)),
                                                    residual,damping=1.e-4,maxiter=600)
            for direction,vector,extra in (
                ("damped least squares",g,lsdiag),
                ("scaled Cauchy",_scalarCauchyDirection(sparseJ,residual),{})):
                trial=search(vector,dict(direction=direction,**extra))
                if trial is not None and (best is None or trial[4]<best[4]):
                    best=trial
        accepted=best is not None
        if accepted:
            x,A,alpha,d,err,record=best
            history.append(record)
            if directNewton:
                print('EXTREMUM_DIRECT_ACCEPT',k+1,'smoothing',smoothing,'residual',err,
                      'step',record['step'],'direction',record.get('direction','Newton'),
                      'linear defect',record.get('linearResidual'),flush=True)
        if globalize and directNewton:del sparseJ
        if accepted and checkpoint is not None:checkpoint(x,blend,smoothing,err)
        if not accepted:
            diagnostics.append(dict(iteration=k+1,residual=err,reason="line search",
                linearResidual=float(linearError),forcing=float(eta),gmresInfo=int(info)))
            break
    return x,A,alpha,d,err,history,diagnostics


def solveExtremumLimited(H, source, fixed, linearTolerance, *, maximumIterations=600,
                         tolerance=1e-8, exponent=2, smoothRecovery=True, directNewton=False, initialRise=None, detectorHomotopy=False, detectorSmoothingStart=1.e-6, detectorCheckpoint=None, globalize=False, detectorResume=None):
    H=H.tocsr()
    q=np.asarray(source)
    n=len(q); free=np.ones(n,bool);free[fixed]=False
    if np.min(q[free]) < -1e-12*max(np.max(np.abs(q)),1e-30):
        raise RuntimeError("Extremum limiter requires nonnegative free FE source")
    # All operator neighbors contribute to the detector; viscosity is added
    # only when an original off-diagonal coefficient is positive.
    G=(abs(H)+abs(H.T)).tocsr()
    G-=diags(G.diagonal());G.eliminate_zeros()
    edges=triu(G,k=1).tocoo()
    i,j,w=edges.row,edges.col,edges.data
    hij=np.asarray(H[i,j]).ravel();hji=np.asarray(H[j,i]).ravel()
    def corrected(v, floor=0., smoothing=0., blend=1.):
        jump=w*(v[i]-v[j])
        num=np.bincount(i,weights=jump,minlength=n)-np.bincount(j,weights=jump,minlength=n)
        mag=np.hypot(jump,w*smoothing) if smoothing else abs(jump)
        den=np.bincount(i,weights=mag,minlength=n)+np.bincount(j,weights=mag,minlength=n)
        # A constant patch has zero correction regardless of the detector.
        alpha=np.divide(abs(num),den,out=np.ones(n),where=den>0)**exponent
        alpha=np.maximum((1.-blend)+blend*alpha,floor)
        d=np.maximum(np.maximum(alpha[i]*hij,alpha[j]*hji),0.)
        if smoothing:
            posL,posR=np.maximum(hij,0.),np.maximum(hji,0.)
            left,right=alpha[i]*posL,alpha[j]*posR
            d=.5*(left+right+np.hypot(left-right,smoothing*(posL+posR)))
        K=coo_matrix((np.r_[-d,-d,d,d],(np.r_[i,j,i,j],np.r_[j,i,i,j])),shape=H.shape).tocsr()
        return H+K,alpha,d
    reducer=ReusedLinearSystems(ReuseSettings(method="lu",relativeTolerance=linearTolerance,
        absoluteTolerance=0.,restart=30,maxCycles=2,reuse=True,warmStart=True))
    def solve(A):
        return reducer.solve(A,q,fixed,np.zeros(len(fixed)),linearTolerance,field="scalar")
    scale=max(np.linalg.norm(q[free]),1e-30)
    if initialRise is None:
        x=solve(corrected(np.zeros(n),1.)[0]);lowPeak=float(x.max())
    else:
        x=np.asarray(initialRise,dtype=float).copy()
        if x.shape!=(n,) or not np.isfinite(x).all() or np.max(np.abs(x[fixed]),initial=0.)>1e-10:
            raise ValueError("Invalid scalar initialization")
        x[fixed]=0. # exact Dirichlet values only, no clipping of free values
        lowPeak=None
    # Continuation to the actual nonlinear detector. No floor is permitted
    # in the returned equation; evaluate residual with the unfrozen detector.
    iterations=0; accelerated=0
    # Exact replay can stall on a nonsmooth detector active set. Explore
    # frozen-operator Picard/Anderson maps before another Newton recovery.
    # Preserve the lowest exact FE residual even if a map is nonmonotone.
    replayPicard=initialRise is not None and globalize and not detectorHomotopy
    replayHistory=[]
    replayBest=x.copy() if replayPicard else None
    replayBestErr=float(np.linalg.norm((corrected(x)[0]@x-q)[free])/scale) if replayPicard else None
    for floor in ((0.,) if replayPicard else (() if initialRise is not None else (.5,.2,.05,0.))):
        A,alpha,d=corrected(x,floor)
        err=float(np.linalg.norm((A@x-q)[free])/scale)
        histX=[];histG=[]
        for k in range(min(maximumIterations,80) if replayPicard else maximumIterations):
            if err<tolerance:break
            try:
                y=solve(A)
            except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                if not replayPicard:raise
                replayHistory.append(dict(iteration=iterations+1,error=str(exc)))
                break
            delta=y-x
            histX.append(x.copy());histG.append(y.copy())
            if len(histX)>5:histX.pop(0);histG.pop(0)
            # Type-II Anderson candidate, accepted only against the actual
            # nonlinear residual. A rejected candidate leaves the Picard
            # map and its independent residual check intact.
            if len(histX)>1:
                F=np.stack([g-h for g,h in zip(histG,histX)],axis=1)
                DF=np.diff(F,axis=1);DG=np.diff(np.stack(histG,axis=1),axis=1)
                try:
                    gamma=np.linalg.lstsq(DF,F[:,-1],rcond=1e-10)[0]
                    candidate=y-DG@gamma
                    if np.isfinite(candidate).all():
                        B,beta,b=corrected(candidate,floor)
                        e=float(np.linalg.norm((B@candidate-q)[free])/scale)
                        if e<(1. if replayPicard else .8)*err:
                            x,A,alpha,d,err=candidate,B,beta,b,e
                            iterations+=1;accelerated+=1
                            if replayPicard:
                                replayHistory.append(dict(iteration=iterations,residual=err,direction="Anderson"))
                                if err<replayBestErr:
                                    replayBest,replayBestErr=x.copy(),err
                                    if detectorCheckpoint is not None:detectorCheckpoint(replayBest,1.,0.,replayBestErr)
                            continue
                except np.linalg.LinAlgError:
                    pass
            # Relaxation controls iteration only; not the bounds or residual.
            step=1.
            for trial in range(12):
                v=x+step*delta
                B,beta,b=corrected(v,floor)
                e=float(np.linalg.norm((B@v-q)[free])/scale)
                if e < err or trial==11:break
                step*=.5
            if not np.isfinite(e):raise RuntimeError("Nonfinite extremum-limited residual")
            x,A,alpha,d,err=v,B,beta,b,e
            iterations+=1
            if replayPicard:
                replayHistory.append(dict(iteration=iterations,residual=err,direction="Picard",step=step))
                if err<replayBestErr:
                    replayBest,replayBestErr=x.copy(),err
                    if detectorCheckpoint is not None:detectorCheckpoint(replayBest,1.,0.,replayBestErr)
        if err>=tolerance and floor!=0.:
            # Can still attempt the true detector after incomplete continuation.
            continue
    if replayPicard:
        x=replayBest
        print("EXTREMUM_EXACT_PICARD_REPLAY",iterations,replayBestErr,flush=True)
    A,alpha,d=corrected(x)
    err=float(np.linalg.norm((A@x-q)[free])/scale)
    newtonHistory=[];newtonDiagnostics=[];blendHistory=[];resumeDiagnostic=None
    if detectorHomotopy and err>=tolerance:
        # Start at the known monotone linear equation, then continuously
        # remove only artificial viscosity. Keep the best exact candidate
        # separate from the continuation state; no intermediate is accepted.
        from time import perf_counter
        timer=perf_counter()
        best=x.copy();bestErr=err
        eps=float(detectorSmoothingStart)
        requestedSmoothing=eps
        if not np.isfinite(eps) or eps<=0. or eps>1.:raise ValueError('Invalid homotopy smoothing start')
        resumeDiagnostic=None
        if detectorResume is None:
            trial=solve(corrected(np.zeros(n),smoothing=eps,blend=0.)[0])
            lam=0.;increment=.2
        else:
            # Restart only an independently recomputed stage root. Keep its
            # field separate from the best original-equation candidate.
            trial=np.asarray(detectorResume["rise"],dtype=float).copy()
            lam=float(detectorResume["blend"]);eps=float(detectorResume["smoothing"])
            recorded=float(detectorResume["stageResidual"])
            if (trial.shape!=(n,) or not np.isfinite(trial).all() or
                np.max(np.abs(trial[fixed]),initial=0.)>1e-10 or
                not 0.<=lam<=1. or not 0.<eps<=1. or
                not 0.<=recorded<tolerance):
                raise ValueError("Invalid detector continuation checkpoint")
            trial[fixed]=0.
            stageA,_,_=corrected(trial,smoothing=eps,blend=lam)
            check=float(np.linalg.norm((stageA@trial-q)[free])/scale)
            if not np.isfinite(check) or check>=tolerance:
                raise ValueError(f"Detector checkpoint failed original stage residual: {check:.6e}")
            resumeDiagnostic=dict(blend=lam,smoothing_K=eps,recordedResidual=recorded,recomputedResidual=check)
            print("EXTREMUM_BLEND_RESUME",resumeDiagnostic,flush=True)
            increment=.002
        reducer.clear()
        stageEdges=(i,j,w,hij,hji)
        # An accepted checkpoint can sit at a fold of the fixed-smoothing
        # blend path. Re-target smoothing at the same accepted blend first,
        # checking every new root; never reinterpret the old field as one.
        if detectorResume is not None and requestedSmoothing>eps:
            logStep=np.log(requestedSmoothing/eps)
            for attempt in range(12):
                target=min(requestedSmoothing,eps*np.exp(logStep))
                stage=lambda v:corrected(v,smoothing=target,blend=lam)
                nextX,_,_,_,stageErr,history,diag=_newtonDetectorCorrection(
                    H,q,fixed,trial,stageEdges,stage,tolerance,linearTolerance,exponent,
                    maximumIterations=25,smoothing=target,directNewton=directNewton,blend=lam,globalize=globalize)
                exactA,_,_=corrected(nextX)
                exactErr=float(np.linalg.norm((exactA@nextX-q)[free])/scale)
                accepted=bool(stageErr<tolerance)
                blendHistory.append(dict(blend=lam,smoothing_K=target,stageResidual=stageErr,
                    exactResidual=exactErr,accepted=accepted,history=history,diagnostics=diag,
                    smoothingRetarget=True))
                if np.isfinite(exactErr) and exactErr<bestErr:
                    best,bestErr=nextX.copy(),exactErr
                if accepted:
                    trial=nextX;eps=target;logStep=min(np.log(requestedSmoothing/eps),1.4*logStep)
                    if detectorCheckpoint is not None:detectorCheckpoint(trial,lam,eps,stageErr)
                else:logStep*=.5
                print("EXTREMUM_SMOOTH_RETARGET",lam,target,stageErr,exactErr,accepted,flush=True)
                if eps>=requestedSmoothing or logStep<1.e-3 or perf_counter()-timer>3600 or bestErr<tolerance:break
        for attempt in range(48 if lam<1. and bestErr>=tolerance else 0):
            target=min(1.,lam+increment)
            stage=lambda v:corrected(v,smoothing=eps,blend=target)
            nextX,_,_,_,stageErr,history,diag=_newtonDetectorCorrection(
                H,q,fixed,trial,stageEdges,stage,tolerance,linearTolerance,exponent,
                maximumIterations=25,smoothing=eps,directNewton=directNewton,blend=target,globalize=globalize)
            exactA,_,_=corrected(nextX)
            exactErr=float(np.linalg.norm((exactA@nextX-q)[free])/scale)
            accepted=bool(stageErr<tolerance)
            blendHistory.append(dict(blend=target,smoothing_K=eps,stageResidual=stageErr,
                exactResidual=exactErr,accepted=accepted,history=history,diagnostics=diag))
            if np.isfinite(exactErr) and exactErr<bestErr:
                best,bestErr=nextX.copy(),exactErr
            if accepted:
                trial=nextX;lam=target;increment=min(.3,1.4*increment)
                if detectorCheckpoint is not None:detectorCheckpoint(trial,lam,eps,stageErr)
            else:
                increment*=.5
            print("EXTREMUM_BLEND_STAGE",target,stageErr,exactErr,accepted,flush=True)
            if bestErr<tolerance or lam==1. or increment<1.e-5 or perf_counter()-timer>8400:
                break
        if lam==1. and bestErr>=tolerance:
            # Remove smoothing from independently converged stage roots.
            # A failed candidate may improve the exact residual but cannot
            # replace the accepted continuation state.
            logStep=np.log(10.)
            for attempt in range(64):
                if perf_counter()-timer>9600:break
                target=0. if eps<=1.e-11 else max(1.e-11,eps*np.exp(-logStep))
                stage=lambda v:corrected(v,smoothing=target)
                nextX,_,_,_,stageErr,history,diag=_newtonDetectorCorrection(
                    H,q,fixed,trial,stageEdges,stage,tolerance,linearTolerance,exponent,
                    maximumIterations=25,smoothing=target,directNewton=directNewton,globalize=globalize)
                exactA,_,_=corrected(nextX)
                exactErr=float(np.linalg.norm((exactA@nextX-q)[free])/scale)
                accepted=bool(stageErr<tolerance)
                blendHistory.append(dict(blend=1.,smoothing_K=target,stageResidual=stageErr,
                    exactResidual=exactErr,accepted=accepted,history=history,diagnostics=diag))
                if np.isfinite(exactErr) and exactErr<bestErr:
                    best,bestErr=nextX.copy(),exactErr
                if accepted:
                    trial=nextX;eps=target;logStep=min(np.log(10.),1.4*logStep)
                    if detectorCheckpoint is not None:detectorCheckpoint(trial,1.,eps,stageErr)
                else:logStep*=.5
                print("EXTREMUM_SMOOTH_STAGE",target,stageErr,exactErr,accepted,flush=True)
                if bestErr<tolerance or target==0. or logStep<1.e-3:break
        x=best;A,alpha,d=corrected(x)
        err=float(np.linalg.norm((A@x-q)[free])/scale)
    if err>=tolerance and not detectorHomotopy:
        reducer.clear()  # release Picard LU before allocating the Newton preconditioner
        x,A,alpha,d,err,newtonHistory,newtonDiagnostics=_newtonDetectorCorrection(
            H,q,fixed,x,(i,j,w,hij,hji),corrected,tolerance,linearTolerance,exponent,directNewton=directNewton,globalize=globalize,checkpoint=detectorCheckpoint)
        if detectorCheckpoint is not None:detectorCheckpoint(x,1.,0.,err)
    smoothHistory=[]
    if err>=tolerance and smoothRecovery and not detectorHomotopy:
        # Continuation on differentiable approximations is initialization only.
        # The exact nonlinear residual determines the best candidate and is
        # recomputed on the unfloored, unsmoothed equation before returning.
        best=x.copy();bestErr=err
        trial=x.copy()
        stageEdges=(i,j,w,hij,hji)
        for eps in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,0.):
            stage=lambda v:corrected(v,smoothing=eps)
            trial,_,_,_,stageErr,history,diag=_newtonDetectorCorrection(
                H,q,fixed,trial,stageEdges,stage,tolerance,linearTolerance,
                exponent,maximumIterations=40,smoothing=eps,directNewton=directNewton,globalize=globalize)
            exactA,_,_=corrected(trial)
            exactErr=float(np.linalg.norm((exactA@trial-q)[free])/scale)
            smoothHistory.append(dict(smoothing_K=eps,stageResidual=stageErr,
                exactResidual=exactErr,history=history,diagnostics=diag))
            if np.isfinite(exactErr) and exactErr<bestErr:
                best,bestErr=trial.copy(),exactErr
                if detectorCheckpoint is not None:detectorCheckpoint(best,1.,0.,bestErr)
            print("EXTREMUM_EXACT_RECOVERY_STAGE",eps,stageErr,exactErr,bestErr,flush=True)
            if bestErr<tolerance:
                break
        x=best
        A,alpha,d=corrected(x)
        err=float(np.linalg.norm((A@x-q)[free])/scale)
    if detectorCheckpoint is not None and not detectorHomotopy:
        detectorCheckpoint(x,1.,0.,err)
    return x,A,dict(extremumReplayPicardHistory=replayHistory,extremumResumeDiagnostic=resumeDiagnostic,extremumBlendHistory=blendHistory,extremumSmoothingHistory=smoothHistory,extremumNewtonHistory=newtonHistory,extremumNewtonDiagnostics=newtonDiagnostics,extremumIterations=iterations,extremumAndersonAccepted=accelerated,extremumLinearSolves=reducer.statistics.get("scalar",{}),extremumConverged=bool(err<tolerance),
        extremumResidual=err,extremumMinimumRise_K=float(x.min()),lowOrderPeakRise_K=lowPeak,
        extremumMaxViscosity=float(d.max(initial=0)),extremumMeanDetector=float(alpha[free].mean()))

