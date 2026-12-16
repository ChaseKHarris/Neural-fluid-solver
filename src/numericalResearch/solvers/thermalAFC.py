"""Steady conservative algebraic flux correction for nodal thermal transport.

Centered projected edge flux and physical FE diffusion define the high-order
operator. Symmetric artificial diffusion makes the low operator monotone;
limited antisymmetric antidiffusion is applied by defect correction. This is
an experimental discretization, not a validated thermal reference: refinement
and independent physical heat balance are required.
"""
import numpy as np
from scipy.sparse import coo_matrix,diags,triu
from scipy.sparse.linalg import splu
from .flowElements import constrainedSolve


def correctedTemperature(solver,u,diff,source,fixed,values,*,maxIterations=6000,tolerance=1e-8):
    f=solver.fe; N,G=f.shape,f.G
    adv=np.einsum('eqad,eqd->eqa',G,f.at(u))
    C=f.bilinear(N,adv); F=(C-C.T).tocsr(); D=f.diffusion(diff)
    boundary=np.zeros(f.n)
    for bc,_,rules in solver.bc.patches:
        if bc.wall: continue
        for ids,n,_,A in rules: boundary[ids]+=n*((n@u[ids])@A)
    if abs(boundary.sum())>max(1e-16,1e-6*np.abs(boundary).sum()):raise RuntimeError('Volume flux not balanced')
    boundary[np.argmax(np.abs(boundary))]-=boundary.sum()
    weight=(abs(F)+abs(D)).tocsr();weight-=diags(weight.diagonal());weight=.5*(weight+weight.T);weight.eliminate_zeros()
    lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    potential=constrainedSolve(lap,-np.asarray(F.sum(axis=1)).ravel()-boundary,np.array([0]),np.array([0.]),solver.settings.linearTolerance)
    w=weight.tocoo(); correction=coo_matrix((w.data*(potential[w.row]-potential[w.col]),(w.row,w.col)),shape=F.shape).tocsr()
    F=(F+correction).tocsr()
    if np.linalg.norm(np.asarray(F.sum(axis=1)).ravel()+boundary)>1e-6*np.linalg.norm(boundary)+1e-16:raise RuntimeError('Projected mass flux failed')
    H=(.5*F+D+diags(.5*np.abs(boundary))).tocsr()
    off=H-diags(H.diagonal());edge=off.maximum(off.T).maximum(0.).tocsr();edge.eliminate_zeros()
    A=(H+diags(np.asarray(edge.sum(axis=1)).ravel())-edge).tocsr()
    # Constant prescribed inlet temperature; thermal unknown is temperature rise.
    if not np.allclose(values,values[0]):raise ValueError('AFC currently requires uniform inlet temperature')
    fixed=np.asarray(fixed,int);free=np.ones(f.n,bool);free[fixed]=False
    reference=float(values[0]);q=np.asarray(source).copy();diag=A.diagonal()
    if np.any(diag[free]<=0):raise RuntimeError('Invalid low-order thermal diagonal')
    factor=splu(A[free][:,free].tocsc());x=np.zeros(f.n);x[free]=factor.solve(q[free]);low=x.copy()
    if x.min() < -1e-8:raise RuntimeError('Nonpositive low-order state; inspect consistent heat load')
    e=triu(edge,k=1).tocoo();i,j,w=e.row,e.col,e.data
    # Each limited correction is a pairwise conservative flux; never clip T.
    # Source-aware local bounds include positive heating in the upper budget.
    def flux(v):
        raw=w*(v[i]-v[j]);plus=np.zeros(f.n);minus=np.zeros(f.n)
        np.add.at(plus,i,np.maximum(raw,0));np.add.at(plus,j,np.maximum(-raw,0))
        np.add.at(minus,i,np.minimum(raw,0));np.add.at(minus,j,np.minimum(-raw,0))
        hi=v.copy();lo=v.copy();np.maximum.at(hi,i,v[j]);np.maximum.at(hi,j,v[i]);np.minimum.at(lo,i,v[j]);np.minimum.at(lo,j,v[i]);lo=np.maximum(lo,0)
        rp=np.ones(f.n);rm=np.ones(f.n)
        np.divide(np.minimum(diag*np.maximum(hi-v,0)+np.maximum(q,0),plus),plus,out=rp,where=plus>0)
        np.divide(np.maximum(diag*np.minimum(lo-v,0),minus),minus,out=rm,where=minus<0)
        rp=np.clip(rp,0,1);rm=np.clip(rm,0,1);rp[fixed]=1;rm[fixed]=1
        alpha=np.where(raw>=0,np.minimum(rp[i],rm[j]),np.minimum(rm[i],rp[j]))
        limited=alpha*raw;rhs=q.copy();np.add.at(rhs,i,limited);np.add.at(rhs,j,-limited)
        return rhs,alpha,raw
    for iteration in range(1,maxIterations+1):
        rhs,alpha,raw=flux(x);candidate=x.copy();candidate[free]=factor.solve(rhs[free]);err=np.linalg.norm(candidate-x,np.inf)/max(np.linalg.norm(candidate,np.inf),1e-12)
        if err<tolerance:break
        relax=.1
        x+=relax*(candidate-x)
    rhs,alpha,raw=flux(x);res=A@x-rhs
    transported=float(np.dot(np.maximum(boundary,0),x));reaction=float(res[fixed].sum());scale=solver.liquid.density*solver.liquid.specificHeat
    solver.thermalDiagnostics=dict(afcIterations=iteration,afcUpdate=float(err),afcConverged=bool(err<tolerance),afcResidualRelative=float(np.linalg.norm(res[free])/max(np.linalg.norm(q[free]),1e-30)),afcRemainingFluxFraction=float(np.linalg.norm((1-alpha)*raw)/max(np.linalg.norm(raw),1e-30)),afcLowOrderPeakRise_K=float(low.max()),afcEnergyResidualW=(transported-q.sum()-reaction)*scale,afcDirichletReactionW=reaction*scale)
    return x+reference
