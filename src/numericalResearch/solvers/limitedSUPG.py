"""Experimental flux-limited version of the metric-aware conservative FE operator.

A symmetric zero-column-sum edge diffusion makes the low-order operator's
off-diagonals nonpositive. Antisymmetric corrections restore the original FE
operator when unrestricted. The converged limited nonlinear equation is
checked explicitly; neither low-order diffusion nor residual is a reference.
"""
import numpy as np
from scipy.sparse import diags, triu
from scipy.sparse.linalg import splu
from .conservativeSUPG import assembleConservativeSUPG


def edgeDiffusion(A):
    off = A - diags(A.diagonal())
    edge = off.maximum(off.T).maximum(0.).tocsr()
    edge.eliminate_zeros()
    return edge, (diags(np.asarray(edge.sum(axis=1)).ravel()) - edge).tocsr()


def limitedSUPGTemperature(solver, u, diffusivity, source, fixed, values,
                           *, maxIterations=1200, tolerance=1e-8):
    if not len(values) or not np.allclose(values, values[0]):
        raise ValueError("Uniform prescribed temperature datum required")
    H, flux, defect = assembleConservativeSUPG(solver, u, diffusivity, directional=True)
    if defect > 1e-8:
        raise RuntimeError("Conservative FE flux identity failed")
    edge, diffusion = edgeDiffusion(H)
    A = (H + diffusion).tocsr()
    q = np.asarray(source)
    n = len(q); free = np.ones(n, bool); free[fixed] = False
    diag = A.diagonal()
    if np.any(diag[free] <= 0):
        raise RuntimeError("Invalid low-order thermal diagonal")
    factor = splu(A[free][:,free].tocsc())
    x = np.zeros(n); x[free] = factor.solve(q[free])
    if not np.isfinite(x).all() or x.min() < -1e-8:
        raise RuntimeError("Nonpositive low-order state, inspect discrete flux/source")
    lowPeak = float(x.max())
    e = triu(edge,k=1).tocoo(); i,j,w = e.row,e.col,e.data
    def correction(v):
        raw = w*(v[i]-v[j])
        plus = np.bincount(i,weights=np.maximum(raw,0),minlength=n)+np.bincount(j,weights=np.maximum(-raw,0),minlength=n)
        minus = np.bincount(i,weights=np.minimum(raw,0),minlength=n)+np.bincount(j,weights=np.minimum(-raw,0),minlength=n)
        hi = v.copy(); lo = v.copy()
        np.maximum.at(hi,i,v[j]); np.maximum.at(hi,j,v[i])
        np.minimum.at(lo,i,v[j]); np.minimum.at(lo,j,v[i])
        lo = np.maximum(lo,0)
        rp = np.ones(n); rm = np.ones(n)
        np.divide(diag*np.maximum(hi-v,0)+np.maximum(q,0),plus,out=rp,where=plus>0)
        np.divide(diag*np.minimum(lo-v,0),minus,out=rm,where=minus<0)
        rp = np.clip(rp,0,1); rm = np.clip(rm,0,1)
        rp[fixed]=1; rm[fixed]=1
        alpha = np.where(raw>=0,np.minimum(rp[i],rm[j]),np.minimum(rm[i],rp[j]))
        f = alpha*raw
        return q+np.bincount(i,weights=f,minlength=n)-np.bincount(j,weights=f,minlength=n), alpha, raw
    relaxation = .5
    previous = np.inf
    err = np.inf
    for iteration in range(1,maxIterations+1):
        rhs,alpha,raw = correction(x)
        candidate = x.copy(); candidate[free] = factor.solve(rhs[free])
        err = float(np.linalg.norm(candidate-x,np.inf)/max(np.linalg.norm(candidate,np.inf),1e-12))
        if err < tolerance: break
        if not np.isfinite(candidate).all(): raise RuntimeError("Nonfinite limited thermal iteration")
        if err > 1.2*previous: relaxation = max(.05,relaxation*.5)
        elif err < .9*previous: relaxation = min(.8,relaxation*1.1)
        # Keep the actual iteration nonnegative by damping, never clipping
        # an accepted field; the uncompromised map residual remains the gate.
        update = candidate-x
        negative = (update<0)&free
        step = relaxation
        if negative.any():
            step = min(step,float(np.min((x[negative]+1e-10)/(-update[negative]))))
        if step <= 1e-12: break
        x += step*update
        previous = err
    rhs,alpha,raw = correction(x)
    res = A@x-rhs
    relative = float(np.linalg.norm(res[free])/max(np.linalg.norm(q[free]),1e-30))
    solver.thermalDiagnostics=dict(
        scalarResidualRelative=relative, limiterIterations=iteration,
        limiterUpdate=err, limiterConverged=bool(err<tolerance and relative<1e-7),
        remainingAntidiffusionFraction=float(np.linalg.norm((1-alpha)*raw)/max(np.linalg.norm(raw),1e-30)),
        lowOrderPeakRise_K=lowPeak, conservativeColumnError=defect,
        advectiveExcessTransport=float(flux@x), inletDirichletReaction=float(res[fixed].sum()))
    return x+values[0]
