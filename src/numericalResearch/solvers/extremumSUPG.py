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
from .sparseSystems import ReuseSettings, ReusedLinearSystems


def solveExtremumLimited(H, source, fixed, linearTolerance, *, maximumIterations=180,
                         tolerance=1e-8, exponent=2):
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
    def corrected(v, floor=0.):
        jump=w*(v[i]-v[j])
        num=np.bincount(i,weights=jump,minlength=n)-np.bincount(j,weights=jump,minlength=n)
        den=np.bincount(i,weights=abs(jump),minlength=n)+np.bincount(j,weights=abs(jump),minlength=n)
        # A constant patch has zero correction regardless of the detector.
        alpha=np.divide(abs(num),den,out=np.ones(n),where=den>0)**exponent
        alpha=np.maximum(alpha,floor)
        d=np.maximum(np.maximum(alpha[i]*hij,alpha[j]*hji),0.)
        K=coo_matrix((np.r_[-d,-d,d,d],(np.r_[i,j,i,j],np.r_[j,i,i,j])),shape=H.shape).tocsr()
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
        for k in range(maximumIterations):
            if err<tolerance:break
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
        if err>=tolerance and floor!=0.:
            # Can still attempt the true detector after incomplete continuation.
            continue
    A,alpha,d=corrected(x)
    err=float(np.linalg.norm((A@x-q)[free])/scale)
    return x,A,dict(extremumIterations=iterations,extremumAndersonAccepted=accelerated,extremumLinearSolves=reducer.statistics.get("scalar",{}),extremumConverged=bool(err<tolerance),
        extremumResidual=err,extremumMinimumRise_K=float(x.min()),lowOrderPeakRise_K=lowPeak,
        extremumMaxViscosity=float(d.max(initial=0)),extremumMeanDetector=float(alpha[free].mean()))
