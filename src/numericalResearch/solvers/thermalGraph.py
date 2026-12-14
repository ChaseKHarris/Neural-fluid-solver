"""Conservative bounded temperature transport on a linear-element mesh.

Project antisymmetric nodal edge fluxes onto discrete mass conservation, then
use upwind advection and a monotone diffusion matrix. The projection and
graph diffusion are explicitly reported; they are numerical corrections,
not a new physical turbulence model.
"""
import numpy as np
from scipy.sparse import diags,coo_matrix
from .flowElements import constrainedSolve


def conservativeTemperature(solver,u,diff,rate,old,source,fixed,values):
    f=solver.fe
    N,G=f.shape,f.G
    adv=np.einsum("eqad,eqd->eqa",G,f.at(u))
    C=f.bilinear(N,adv)
    F=(C-C.T).tocsr(); F.eliminate_zeros()
    D=f.matrix(np.einsum("eq,eq,eqad,eqbd->eab",f.W,diff,G,G))
    boundary=np.zeros(f.n)
    for bc,_,rules in solver.bc.patches:
        if bc.wall: continue
        for ids,n,_,A in rules:
            boundary[ids]+=n*((n@u[ids])@A)
    total=float(np.sum(np.abs(boundary)))
    mismatch=float(boundary.sum())
    if abs(mismatch)>max(1e-16,1e-6*total):
        raise RuntimeError("Thermal flux projection requires balanced global volume flux")
    if total:
        boundary[np.argmax(np.abs(boundary))]-=mismatch
    weight=(abs(F)+abs(D)).tocsr()
    weight=weight-diags(weight.diagonal())
    weight=(.5*(weight+weight.T)).tocsr(); weight.eliminate_zeros()
    lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    imbalance=np.asarray(F.sum(axis=1)).ravel()+boundary
    potential=constrainedSolve(lap,-imbalance,np.array([0]),np.array([0.]),
        solver.settings.linearTolerance,progress=solver.progress,stage="thermal mass projection")
    wc=weight.tocoo()
    correction=coo_matrix((wc.data*(potential[wc.row]-potential[wc.col]),(wc.row,wc.col)),shape=F.shape).tocsr()
    flux=(F+correction).tocsr()
    residual=np.asarray(flux.sum(axis=1)).ravel()+boundary
    scale=max(np.linalg.norm(boundary),1e-30)
    if np.linalg.norm(residual)>1e-6*scale+1e-16:
        raise RuntimeError("Conservative thermal graph flux projection failed")
    outward=np.asarray(flux.maximum(0.).sum(axis=1)).ravel()
    convection=flux.minimum(0.)+diags(outward+np.maximum(boundary,0.))
    off=D-diags(D.diagonal()); edge=off.maximum(off.T).maximum(0.); edge.eliminate_zeros()
    diffusion=D+diags(np.asarray(edge.sum(axis=1)).ravel())-edge
    mass=f.load(N,np.full(f.W.shape,rate))
    if len(values): reference=float(np.mean(values))
    else: reference=float(np.mean(old))
    thetaBoundary=np.zeros(f.n); thetaBoundary[fixed]=values-reference
    rhs=mass*(old-reference)+source-np.minimum(boundary,0.)*thetaBoundary
    A=convection+diffusion+diags(mass)
    theta=constrainedSolve(A,rhs,fixed,values-reference,solver.settings.linearTolerance,
        progress=solver.progress,stage="bounded conservative temperature")
    reaction=(A@theta-rhs)[fixed].sum()
    transported=float(np.dot(np.maximum(boundary,0.),theta)+np.dot(np.minimum(boundary,0.),thetaBoundary))
    stored=float(np.dot(mass,theta-(old-reference)))
    heat=float(source.sum())
    balance=float(transported+stored-heat-reaction)
    solver.thermalDiagnostics=dict(
        graphFluxCorrectionRelative=float(np.linalg.norm(correction.data)/max(np.linalg.norm(F.data),1e-30)),
        graphMassResidualRelative=float(np.linalg.norm(residual)/scale),
        graphAdvectiveHeatW=transported*solver.liquid.density*solver.liquid.specificHeat,
        graphDirichletReactionW=float(reaction*solver.liquid.density*solver.liquid.specificHeat),
        graphEnergyResidualW=balance*solver.liquid.density*solver.liquid.specificHeat,
        graphNumericalDiffusionRatio=float(np.linalg.norm(edge.data)/max(np.linalg.norm(D.data),1e-30)),
    )
    return theta+reference
