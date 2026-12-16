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


def projectedSUPGTemperature(solver,u,diffusivity,source,fixed,values):
    if not len(values) or not np.allclose(values,values[0]):
        raise ValueError("Uniform inlet temperature required")
    f=solver.fe
    velocity=f.at(u)
    adv=np.einsum("eqad,eqd->eqa",f.G,velocity)
    C=f.bilinear(f.shape,adv)
    D=f.diffusion(diffusivity)
    conv=np.sum(np.abs(adv),axis=-1)
    diff=diffusivity*np.sum(np.linalg.norm(f.G,axis=-1),axis=-1)**2
    tau=solver.settings.stabilization/np.maximum(np.hypot(conv,diff),1e-30)
    S=f.bilinear(tau[...,None]*adv,adv)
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
    x=constrainedSolve(A,source,fixed,np.zeros_like(values),solver.settings.linearTolerance)
    residual=A@x-source
    free=np.ones(len(x),bool);free[fixed]=False
    solver.thermalDiagnostics=dict(**diagnostics,conservativeColumnError=err,
        scalarResidualRelative=float(np.linalg.norm(residual[free])/max(np.linalg.norm(source),1e-30)),
        advectiveExcessTransport=float(flux@x),inletDirichletReaction=float(residual[fixed].sum()),
        outletBackflowFraction=float(backflow/max(outflow,1e-30)))
    return x+values[0]
