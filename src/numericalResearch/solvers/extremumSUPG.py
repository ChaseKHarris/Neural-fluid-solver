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
from scipy.sparse import coo_matrix, csr_matrix, triu, diags
from scipy.sparse.linalg import LinearOperator, gmres, splu
from .sparseSystems import ReuseSettings, ReusedLinearSystems



def _detectorJacobian(H, x, i, j, w, hij, hji, exponent):
    """Matrix-free generalized derivative of the *unfloored* FE residual.

    The absolute values and maximum use a zero subgradient at zero and
    an average at positive ties. No regularization of the residual is used.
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
    den = sum_edges(abs(jump))
    ratio = np.divide(abs(num), den, out=np.ones(n), where=den > 0)
    alpha = ratio**exponent
    left, right = alpha[i]*hij, alpha[j]*hji
    d = np.maximum(np.maximum(left, right), 0.)
    wl = ((left > right) & (left > 0)).astype(float)
    wr = ((right > left) & (right > 0)).astype(float)
    ties = (left == right) & (left > 0)
    wl[ties] = wr[ties] = .5
    def matvec(v):
        dv = v[i]-v[j]
        dj = w*dv
        dn = scatter(dj)
        dd = sum_edges(np.sign(jump)*dj)
        dr = np.divide(np.sign(num)*dn-ratio*dd, den,
                       out=np.zeros(n), where=den>0)
        da = exponent*ratio**(exponent-1)*dr
        ddiff = wl*hij*da[i]+wr*hji*da[j]
        return H@v + scatter(d*dv+ddiff*dx)
    return matvec


def _newtonDetectorCorrection(H, q, fixed, x, edges, corrected,
                              tolerance, linearTolerance, exponent,
                              maximumIterations=20):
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
    factor = None
    for k in range(maximumIterations):
        if err < tolerance:
            break
        residual = (A@x-q)[free]
        Jv = _detectorJacobian(H,x,*edges,exponent)
        def product(z):
            v = np.zeros(n)
            v[free] = z
            return Jv(v)[free]
        J = LinearOperator((free.sum(),free.sum()),matvec=product,dtype=float)
        try:
            if factor is None or k%4 == 0:
                factor = splu(A[free][:,free].tocsc())
            M = LinearOperator(J.shape,matvec=factor.solve,dtype=float)
            delta, info = gmres(J,-residual,M=M,rtol=.1*linearTolerance,
                                atol=0.,restart=50,maxiter=4)
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            break
        linearError = np.linalg.norm(J@delta+residual)/max(np.linalg.norm(residual),1e-30)
        if not np.isfinite(delta).all() or not np.isfinite(linearError) or linearError>linearTolerance:
            break
        step = 1.
        accepted = False
        for _ in range(14):
            candidate = x.copy()
            candidate[free] += step*delta
            B, beta, b = corrected(candidate)
            e = float(np.linalg.norm((B@candidate-q)[free])/scale)
            if np.isfinite(e) and e < err*(1.-1e-4*step):
                history.append(dict(iteration=k+1,residual=err,trialResidual=e,
                                    step=step,linearResidual=float(linearError)))
                x,A,alpha,d,err = candidate,B,beta,b,e
                accepted = True
                break
            step *= .5
        if not accepted:
            break
    return x,A,alpha,d,err,history


def solveExtremumLimited(H, source, fixed, linearTolerance, *, maximumIterations=600,
                         tolerance=1e-8, exponent=2, progress=None):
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
    # Edge incidence is fixed throughout nonlinear iteration. Precompute the
    # sorted CSR pattern and accumulate the diagonal by node at each trial.
    nodes = np.arange(n)
    rows = np.r_[i, j, nodes]
    columns = np.r_[j, i, nodes]
    order = np.lexsort((columns, rows))
    indices = columns[order]
    indptr = np.r_[0, np.cumsum(np.bincount(rows, minlength=n))]
    def corrected(v, floor=0.):
        jump=w*(v[i]-v[j])
        num=np.bincount(i,weights=jump,minlength=n)-np.bincount(j,weights=jump,minlength=n)
        den=np.bincount(i,weights=abs(jump),minlength=n)+np.bincount(j,weights=abs(jump),minlength=n)
        # A constant patch has zero correction regardless of the detector.
        alpha=np.divide(abs(num),den,out=np.ones(n),where=den>0)**exponent
        alpha=np.maximum(alpha,floor)
        d=np.maximum(np.maximum(alpha[i]*hij,alpha[j]*hji),0.)
        diagonal = np.bincount(i, weights=d, minlength=n) + np.bincount(j, weights=d, minlength=n)
        values = np.r_[-d, -d, diagonal][order]
        K = csr_matrix((values, indices, indptr), shape=H.shape)
        return H+K,alpha,d
    reducer=ReusedLinearSystems(ReuseSettings(method="lu",relativeTolerance=linearTolerance,
        absoluteTolerance=0.,restart=30,maxCycles=2,reuse=True,warmStart=True))
    def solve(A):
        return reducer.solve(A,q,fixed,np.zeros(len(fixed)),linearTolerance,field="scalar")
    scale=max(np.linalg.norm(q[free]),1e-30)
    x=solve(corrected(np.zeros(n),1.)[0]);lowPeak=float(x.max())
    # Continuation to the actual nonlinear detector. No floor is permitted
    # in the returned equation; evaluate residual with the unfrozen detector.
    iterations=0; accelerated=0
    for floor in (.5,.2,.05,0.):
        A,alpha,d=corrected(x,floor)
        err=float(np.linalg.norm((A@x-q)[free])/scale)
        histX=[];histG=[]
        bestError, bestState = err, x
        windowError = err
        for k in range(maximumIterations):
            if err<tolerance:break
            if floor == 0.:
                if err < bestError:
                    bestError, bestState = err, x
                if k and k % 50 == 0:
                    # Switch to the existing Newton correction when the actual
                    # nonlinear equation has stopped improving under Picard.
                    if bestError >= .99 * windowError:
                        if progress is not None:
                            progress.emit('extremum SUPG', 'stalled Picard residual', bestError)
                        break
                    windowError = bestError
            if progress is not None:
                progress.emit('extremum SUPG', 'relative nonlinear residual', err, iterations,
                              f'floor={floor:g}')
            y=solve(A);delta=y-x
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
                        if e<.8*err:
                            x,A,alpha,d,err=candidate,B,beta,b,e
                            iterations+=1;accelerated+=1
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
        if floor == 0. and bestError < err:
            x = bestState
    A,alpha,d=corrected(x)
    err=float(np.linalg.norm((A@x-q)[free])/scale)
    newtonHistory=[]
    if err>=tolerance:
        reducer.clear()  # release Picard LU before allocating the Newton preconditioner
        x,A,alpha,d,err,newtonHistory=_newtonDetectorCorrection(
            H,q,fixed,x,(i,j,w,hij,hji),corrected,tolerance,linearTolerance,exponent)
    return x,A,dict(extremumNewtonHistory=newtonHistory,extremumIterations=iterations,extremumAndersonAccepted=accelerated,extremumLinearSolves=reducer.statistics.get("scalar",{}),extremumConverged=bool(err<tolerance),
        extremumResidual=err,extremumMinimumRise_K=float(x.min()),lowOrderPeakRise_K=lowPeak,
        extremumMaxViscosity=float(d.max(initial=0)),extremumMeanDetector=float(alpha[free].mean()))

