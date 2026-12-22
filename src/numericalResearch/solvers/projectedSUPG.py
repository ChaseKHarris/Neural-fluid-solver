"""Mass-consistent skew Galerkin advection with physical FE SUPG diffusion.

For incompressible transport the skew and conservative forms are equivalent
in the continuum. A discrete antisymmetric correction enforces nodal mass
conservation without replacing FE diffusion by graph diffusion. Signed
physical boundary flux is retained, including outlet reverse flow; no
additional outlet temperature datum is introduced.
"""
import numpy as np
from scipy.sparse import coo_matrix,diags
from .flowElements import constrainedSolve


def projectSkewTransport(C, D, B):
    """Return mass-consistent FE advection, flux, and projection diagnostics."""
    F=(C-C.T).tocsr()
    flux=np.asarray(B.sum(axis=1)).ravel()
    scale=max(np.linalg.norm(flux),1e-30)
    total=float(flux.sum())
    if abs(total)>max(1e-16,1e-6*np.abs(flux).sum()):
        raise RuntimeError("Boundary mass imbalance too large for scalar projection")
    # A skew matrix has zero total row sum. Account for the tiny measured
    # net boundary flux without modifying the physical face quadrature.
    delta=np.zeros_like(flux);delta[np.argmax(np.abs(flux))]=total
    target=-flux+delta
    weight=(abs(F)+abs(D)).tocsr()
    weight-=diags(weight.diagonal())
    weight=.5*(weight+weight.T);weight.eliminate_zeros()
    lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    rhs=target-np.asarray(F.sum(axis=1)).ravel()
    potential=constrainedSolve(lap,rhs,np.array([0]),np.array([0.]),1e-9)
    w=weight.tocoo()
    correction=coo_matrix((w.data*(potential[w.row]-potential[w.col]),(w.row,w.col)),shape=F.shape).tocsr()
    F=(F+correction).tocsr()
    rowError=np.linalg.norm(np.asarray(F.sum(axis=1)).ravel()-target)/scale
    H=(.5*(F+B)+.5*diags(delta)).tocsr()
    columnError=np.linalg.norm(np.asarray(H.sum(axis=0)).ravel()-flux)/scale
    if max(rowError,columnError)>1e-8:
        raise RuntimeError("Projected FE transport failed mass identity")
    correctionRatio=float(np.linalg.norm(correction.data)/max(np.linalg.norm((C-C.T).data),1e-30))
    return H,flux,dict(projectedRowError=float(rowError),projectedColumnError=float(columnError),
                       projectionRelativeCorrection=correctionRatio)


def projectedSUPGTemperature(solver,u,diffusivity,source,fixed,values, *, streamline=False, crosswind=False, strong=False, extremum=False):
    if not len(values) or not np.allclose(values,values[0]):
        raise ValueError("Uniform inlet temperature required")
    f=solver.fe
    velocity=f.at(u)
    adv=np.einsum("eqad,eqd->eqa",f.G,velocity)
    C=f.bilinear(f.shape,adv)
    D=f.diffusion(diffusivity)
    conv=np.sum(np.abs(adv),axis=-1)
    if streamline:
        speed=np.linalg.norm(velocity,axis=-1)
        # Diffusion scale along the streamline, not the shortest transverse
        # mesh length. At stagnation retain the original diffusive scale.
        along=np.divide(conv,speed,out=np.zeros_like(conv),where=speed>1e-12)
        allDirections=np.sum(np.linalg.norm(f.G,axis=-1),axis=-1)
        diff=diffusivity*np.where(speed>1e-12,along,allDirections)**2
    else:
        diff=diffusivity*np.sum(np.linalg.norm(f.G,axis=-1),axis=-1)**2
    tau=solver.settings.stabilization/np.maximum(np.hypot(conv,diff),1e-30)
    op=adv-diffusivity[...,None]*f.ensureLaplacian() if strong else adv
    S=f.bilinear(tau[...,None]*adv,op)
    rows=[];cols=[];data=[];backflow=0.;outflow=0.
    for bc,_,rules in solver.bc.patches:
        if bc.wall: continue
        for ids,N,_,area in rules:
            vn=float((N@u[ids])@area)
            rows.extend(np.repeat(ids,len(ids)));cols.extend(np.tile(ids,len(ids)))
            data.extend((vn*np.outer(N,N)).ravel())
            if bc.pressure is not None:
                backflow+=max(-vn,0.);outflow+=max(vn,0.)
    B=coo_matrix((data,(rows,cols)),shape=(f.n,f.n)).tocsr()
    H,flux,diagnostics=projectSkewTransport(C,D,B)
    A=(H+D+S).tocsr()
    err=float(np.linalg.norm(np.asarray(A.sum(axis=0)).ravel()-flux)/max(np.linalg.norm(flux),1e-30))
    if err>1e-8:raise RuntimeError("Projected SUPG flux identity failed")
    if extremum:
        from .extremumSUPG import solveExtremumLimited
        x,A,limiterInfo=solveExtremumLimited(A,source,fixed,solver.settings.linearTolerance,directNewton=getattr(solver,'extremumDirectNewton',False),initialRise=getattr(solver,'extremumInitialRise',None),detectorHomotopy=getattr(solver,'extremumDetectorHomotopy',False),detectorSmoothingStart=getattr(solver,'extremumSmoothingStart',1.e-6),detectorCheckpoint=getattr(solver,'extremumCheckpoint',None),globalize=getattr(solver,'extremumGlobalize',False),detectorResume=getattr(solver,'extremumDetectorResume',None))
    else:
        x=constrainedSolve(A,source,fixed,np.zeros_like(values),solver.settings.linearTolerance)
        limiterInfo={}
    # Residual-based crosswind shock capturing: artificial diffusivity
    # scales with the local gradient-direction mesh length and the local
    # advective residual. It vanishes under mesh refinement and at zero flow.
    # No clipping, imposed bounds, or modification of physical wall flux.
    # A converged nonlinear map is checked, not merely its frozen matrix.
    shockInfo={}
    if crosswind:
        speed=np.linalg.norm(velocity,axis=-1)
        direction=np.divide(velocity,speed[...,None],out=np.zeros_like(velocity),where=speed[...,None]>1e-12)
        Gperp=f.G-np.einsum("eqad,eqd->eqa",f.G,direction)[...,None]*direction[:,:,None,:]
        def viscosity(v):
            grad=f.grad(v);mag=np.linalg.norm(grad,axis=-1)
            n=np.divide(grad,mag[...,None],out=np.zeros_like(grad),where=mag[...,None]>1e-12)
            invh=np.sum(np.abs(np.einsum("eqad,eqd->eqa",f.G,n)),axis=-1)
            h=np.divide(2.,invh,out=np.zeros_like(invh),where=invh>1e-12)
            jump=np.abs(np.einsum("eqd,eqd->eq",velocity,grad))
            return .5*h*np.divide(jump,mag,out=np.zeros_like(mag),where=mag>1e-12)
        def diffusion(v):
            return sum((f.bilinear(Gperp[...,j],v[...,None]*Gperp[...,j]) for j in range(f.dim)))
        free=np.ones(len(x),bool);free[fixed]=False
        nu=viscosity(x)
        converged=False
        for iteration in range(1,81):
            B=A+diffusion(nu)
            candidate=constrainedSolve(B,source,fixed,np.zeros_like(values),solver.settings.linearTolerance)
            update=np.linalg.norm(candidate-x)/max(np.linalg.norm(candidate),1e-30)
            x=.5*x+.5*candidate
            nu=.5*nu+.5*viscosity(x)
            if update<1e-7:
                converged=True
                break
        nu=viscosity(x);A=A+diffusion(nu)
        shockInfo=dict(crosswindIterations=iteration,crosswindConverged=bool(converged),
                       crosswindUpdate=float(update),maxArtificialDiffusivity=float(nu.max()),
                       volumeMeanArtificialDiffusivity=float(np.sum(nu*f.W)/np.sum(f.W)))
    err=float(np.linalg.norm(np.asarray(A.sum(axis=0)).ravel()-flux)/max(np.linalg.norm(flux),1e-30))
    if err>1e-8:raise RuntimeError("Final projected SUPG flux identity failed")
    residual=A@x-source
    free=np.ones(len(x),bool);free[fixed]=False
    solver.thermalDiagnostics=dict(**diagnostics,**shockInfo,**limiterInfo,conservativeColumnError=err,
        scalarResidualRelative=float(np.linalg.norm(residual[free])/max(np.linalg.norm(source),1e-30)),
        advectiveExcessTransport=float(flux@x),inletDirichletReaction=float(residual[fixed].sum()),
        outletBackflowFraction=float(backflow/max(outflow,1e-30)),streamlineMetric=bool(streamline),strongResidual=bool(strong))
    return x+values[0]


